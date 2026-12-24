//! anno-wgs-validate: Abgleich der eigenen Folgen mit einer VEP-Annotation.
//!
//! Aufruf: anno-wgs-validate <vep|vcf> <gtf> <fasta> <datei.gz> <chrom> <rules 105|116> [unterschiede.tsv]
//!
//! `vep`: TSV mit den Spalten CHROM POS REF ALT CSQ, CSQ wie in gnomAD 4.1
//! (Positionen von gnomAD umgeschrieben, siehe `gnomad_pos`).
//! `vcf`: VCF-Ausgabe von VEP selbst (`--vcf`), CSQ im INFO-Feld, Positionen
//! unverändert. Feldfolge in beiden Fällen siehe `F_*`. Verglichen wird je
//! Variante und Transkript.

use anno_wgs::csq::{Ctx, Regeln, Var};
use anno_wgs::fasta::Fasta;
use anno_wgs::hgvs::hgvsg;
use anno_wgs::index::Index;
use anno_wgs::tx::{read_gtf, Tx};
use flate2::read::MultiGzDecoder;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

const F_CONS: usize = 1;
const F_FTYPE: usize = 5;
const F_FEATURE: usize = 6;
const F_EXON: usize = 8;
const F_INTRON: usize = 9;
const F_HGVSC: usize = 10;
const F_HGVSP: usize = 11;
const F_CDNA: usize = 12;
const F_CDS: usize = 13;
const F_PROT: usize = 14;
const F_AA: usize = 15;
const F_CODONS: usize = 16;
const F_ALLELE_NUM: usize = 17;
const F_DIST: usize = 18;

const FELDER: [&str; 11] = [
    "Consequence", "EXON", "INTRON", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons", "DISTANCE", "HGVSc", "HGVSp",
];

/// gnomAD 4.1 hat VEP als JSON gelesen und die CSQ-Zeichenkette danach selbst
/// gebaut: Ein Ende "?" fällt weg, ein Anfang "?" macht das Feld leer, "-" wird leer.
fn gnomad_pos(s: &str) -> String {
    if s == "-" || s.starts_with('?') {
        return String::new();
    }
    match s.split_once('-') {
        Some((a, "?")) => a.to_string(),
        _ => s.to_string(),
    }
}

/// VEP schreibt in VCF-Ausgaben einige Zeichen als %XX.
fn vcf_unescape(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    s.replace("%3D", "=").replace("%3B", ";").replace("%2C", ",").replace("%7C", "|").replace("%20", " ").replace("%25", "%")
}


/// ClinVar-Begriffe (MC) auf die SO-Begriffe von VEP abbilden; leere Liste = nicht prüfbar.
fn clinvar_terms(t: &str) -> Vec<&'static str> {
    match t {
        "nonsense" => vec!["stop_gained"],
        "initiator_codon_variant" => vec!["start_lost"],
        "inframe_indel" => vec!["inframe_deletion", "inframe_insertion", "protein_altering_variant"],
        "non-coding_transcript_variant" => vec!["non_coding_transcript_exon_variant", "non_coding_transcript_variant"],
        "genic_upstream_transcript_variant" => vec!["upstream_gene_variant"],
        "genic_downstream_transcript_variant" => vec!["downstream_gene_variant"],
        "missense_variant" => vec!["missense_variant"],
        "intron_variant" => vec!["intron_variant"],
        "synonymous_variant" => vec!["synonymous_variant"],
        "3_prime_UTR_variant" => vec!["3_prime_UTR_variant"],
        "5_prime_UTR_variant" => vec!["5_prime_UTR_variant"],
        "frameshift_variant" => vec!["frameshift_variant"],
        "splice_donor_variant" => vec!["splice_donor_variant"],
        "splice_acceptor_variant" => vec!["splice_acceptor_variant"],
        "inframe_deletion" => vec!["inframe_deletion"],
        "inframe_insertion" => vec!["inframe_insertion"],
        "stop_lost" => vec!["stop_lost"],
        _ => vec![],
    }
}

/// Abgleich mit ClinVar: HGVSg gegen CLNHGVS und Folgen gegen MC.
/// ClinVar rechnet auf RefSeq-Transkripten; ein MC-Begriff gilt als gefunden,
/// wenn ein GENCODE-Transkript desselben Gens (GENEINFO) ihn trägt.
fn run_clinvar(a: &[String]) {
    let rules = if a[6] == "105" { Regeln::V105 } else { Regeln::V116 };
    let chrom = a[5].clone();
    let short = chrom.strip_prefix("chr").unwrap_or(&chrom).to_string();
    let t0 = std::time::Instant::now();
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA");
    let seq = fa.chrom(&chrom).expect("Chromosom").to_vec();
    // Kennung nach dem Build, erkannt an der Chromosomenlänge (GRCh37: NC_000021.8 usw.)
    let build = anno_wgs::build::erkenne([(chrom.as_str(), seq.len() as u64)]).ok().flatten().unwrap_or(anno_wgs::build::Build::GRCh38);
    let acc = anno_wgs::hgvs::accession(build, &chrom).expect("Chromosom ohne RefSeq-Kennung");
    let namen = [chrom.clone(), format!("chr{short}")];
    let raws = read_gtf(Path::new(&a[2]), &namen).expect("GTF");
    let idx = Index::new(raws.into_iter().map(|r| r.build(&seq)).collect());
    let mut out: Box<dyn Write> = match a.get(7) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let rdr = BufReader::with_capacity(1 << 20, MultiGzDecoder::new(File::open(&a[4]).expect("ClinVar")));
    let (mut n, mut g_eq, mut g_ne, mut g_none, mut g_aeq) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut mc: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    let mut mc_nogene = 0u64;
    for line in rdr.lines() {
        let line = line.expect("Lesen");
        if line.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() < 8 || t[0] != short {
            continue;
        }
        let alt = t[4];
        if alt == "." || !alt.bytes().all(|c| b"ACGTN".contains(&c)) || !t[3].bytes().all(|c| b"ACGTN".contains(&c)) {
            continue;
        }
        n += 1;
        let pos: i64 = t[1].parse().unwrap();
        let mut v = Var::from_vcf(pos, t[3].as_bytes(), alt.as_bytes());
        v.minimise();
        let info = |k: &str| t[7].split(';').find_map(|x| x.strip_prefix(k)).map(|x| x.to_string());
        let ours = hgvsg(&seq, acc, &v);
        match (info("CLNHGVS="), &ours) {
            (Some(c), Some(o)) if &c == o => g_eq += 1,
            (Some(c), o) => {
                if o.is_none() {
                    g_none += 1;
                } else {
                    g_ne += 1;
                    // andere Schreibweise derselben Variante? Beide in die Referenz einsetzen.
                    let w = 400 + t[3].len() + alt.len();
                    let (lo, hi) = ((pos as usize).saturating_sub(w).max(1), (pos as usize + w).min(seq.len()));
                    if let (Some(x), Some(y)) = (hgvs_einsetzen(&seq, &c, lo, hi), hgvs_einsetzen(&seq, o.as_deref().unwrap_or(""), lo, hi)) {
                        if x == y {
                            g_aeq += 1;
                        }
                    }
                }
                let _ = writeln!(out, "HGVSg\t{}\t{}\t{}\t{}\t{}\t{}", chrom, pos, t[3], alt, c, o.clone().unwrap_or_default());
            }
            _ => {}
        }
        let genes: HashSet<String> = info("GENEINFO=")
            .map(|g| g.split('|').filter_map(|x| x.split(':').next()).map(|x| x.to_string()).collect())
            .unwrap_or_default();
        let terms: Vec<String> = info("MC=").map(|m| m.split(',').filter_map(|x| x.split('|').nth(1)).map(|x| x.to_string()).collect()).unwrap_or_default();
        if terms.is_empty() {
            continue;
        }
        let mut our: HashSet<&str> = HashSet::new();
        let mut any = false;
        for ti in idx.near(v.start, v.end) {
            let tx = &idx.txs[ti];
            if !genes.contains(&tx.gene_name) {
                continue;
            }
            any = true;
            let mut c = Ctx::new(tx, &v, rules);
            for k in c.consequences() {
                our.insert(k);
            }
        }
        if !any {
            mc_nogene += 1;
            continue;
        }
        for term in &terms {
            let want = clinvar_terms(term);
            if want.is_empty() {
                continue;
            }
            let e = mc.entry(term.clone()).or_default();
            if want.iter().any(|w| our.contains(w)) {
                e.0 += 1;
            } else {
                e.1 += 1;
                let mut o: Vec<&str> = our.iter().copied().collect();
                o.sort();
                let _ = writeln!(out, "MC\t{}\t{}\t{}\t{}\t{}\t{}", chrom, pos, t[3], alt, term, o.join("&"));
            }
        }
    }
    println!("ClinVar {chrom}: {n} Varianten");
    let tot = (g_eq + g_ne + g_none).max(1);
    println!("HGVSg gleich {g_eq}, ungleich {g_ne}, ohne Angabe {g_none} ({:.4} % gleich)", 100.0 * g_eq as f64 / tot as f64);
    println!("HGVSg ungleich, aber dieselbe Sequenz {g_aeq}");
    println!("MC: Varianten ohne GENCODE-Gen gleichen Namens {mc_nogene}");
    for (k, (y, no)) in mc {
        println!("  {:36} gefunden {:>7}  fehlt {:>5}  ({:.3} %)", k, y, no, 100.0 * y as f64 / (y + no).max(1) as f64);
    }
    eprintln!("Laufzeit {:.1} s", t0.elapsed().as_secs_f64());
}

fn strip_version(x: &str) -> &str {
    match x.split_once('.') {
        Some((a, v)) if v.bytes().all(|c| c.is_ascii_digit()) && a.starts_with("ENS") => a,
        _ => x,
    }
}

/// Zwei annotierte VCFs aus derselben Eingabe Zeile für Zeile vergleichen
/// (Ausgabe von `anno-wgs annotate` gegen VEP `--vcf`), Feld für Feld je
/// Allel und Transkript. Prüft die echte Ausgabe des Tools.
fn run_vergleich(a: &[String]) {
    const NAMEN: [&str; 22] = [
        "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature_type", "Feature", "BIOTYPE", "EXON", "INTRON", "HGVSc", "HGVSp",
        "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons", "ALLELE_NUM", "DISTANCE", "STRAND", "FLAGS", "VARIANT_CLASS",
    ];
    let open = |p: &str| -> Box<dyn BufRead> {
        let f = File::open(p).expect("Datei");
        if p.ends_with(".gz") {
            Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, f))
        }
    };
    let mut out: Box<dyn Write> = match a.get(4) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let ours = open(&a[2]).lines().map(|l| l.expect("Lesen")).filter(|l| !l.starts_with('#'));
    let theirs = open(&a[3]).lines().map(|l| l.expect("Lesen")).filter(|l| !l.starts_with('#'));
    let csq_of = |l: &str| -> (String, Vec<Vec<String>>) {
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        let key = format!("{}\t{}\t{}\t{}", t[0], t[1], t[3], t[4]);
        let c = t.get(7).and_then(|i| i.split(';').find_map(|x| x.strip_prefix("CSQ="))).unwrap_or("");
        let e = c.split(',').filter(|x| !x.is_empty()).map(|x| x.split('|').map(|y| y.to_string()).collect()).collect();
        (key, e)
    };
    let mut gleich = [0u64; 22];
    let mut ungleich = [0u64; 22];
    let (mut nur_wir, mut nur_vep, mut zeilen, mut paare) = (0u64, 0u64, 0u64, 0u64);
    let (mut ours, mut theirs) = (ours, theirs);
    loop {
        let (lo, lt) = match (ours.next(), theirs.next()) {
            (Some(a), Some(b)) => (a, b),
            (None, None) => break,
            (Some(a), None) => panic!("anno-wgs-Datei hat mehr Zeilen als die VEP-Datei, erste übrige: {}", a.split('\t').take(5).collect::<Vec<_>>().join(" ")),
            (None, Some(b)) => panic!("VEP-Datei hat mehr Zeilen als die anno-wgs-Datei, erste übrige: {}", b.split('\t').take(5).collect::<Vec<_>>().join(" ")),
        };
        zeilen += 1;
        let (ko, eo) = csq_of(&lo);
        let (kt, et) = csq_of(&lt);
        assert_eq!(ko, kt, "Zeilen laufen auseinander");
        let id = |e: &Vec<String>| format!("{}|{}|{}", e.get(17).map(|s| s.as_str()).unwrap_or(""), strip_version(e.get(6).map(|s| s.as_str()).unwrap_or("")), e.get(1).map(|s| if s == "intergenic_variant" { "ig" } else { "" }).unwrap_or(""));
        let mo: HashMap<String, &Vec<String>> = eo.iter().map(|e| (id(e), e)).collect();
        let mt: HashMap<String, &Vec<String>> = et.iter().map(|e| (id(e), e)).collect();
        for (k, e) in &mt {
            let o = match mo.get(k) {
                Some(o) => o,
                None => {
                    nur_vep += 1;
                    let _ = writeln!(out, "nur_vep\t{}\t{}", ko, e.join("|"));
                    continue;
                }
            };
            paare += 1;
            for f in 0..22 {
                let mut x = o.get(f).cloned().unwrap_or_default();
                let mut y = e.get(f).cloned().unwrap_or_default();
                if f == 1 {
                    let mut p: Vec<&str> = x.split('&').collect();
                    p.sort();
                    x = p.join("&");
                    let mut q: Vec<&str> = y.split('&').collect();
                    q.sort();
                    y = q.join("&");
                }
                if f == 4 || f == 6 {
                    x = strip_version(&x).to_string();
                    y = strip_version(&y).to_string();
                }
                if x == y {
                    gleich[f] += 1;
                } else {
                    ungleich[f] += 1;
                    let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}", NAMEN[f], ko, e.get(6).map(|s| s.as_str()).unwrap_or(""), y, x);
                }
            }
        }
        for (k, e) in &mo {
            if !mt.contains_key(k) {
                nur_wir += 1;
                let _ = writeln!(out, "nur_wir\t{}\t{}", ko, e.join("|"));
            }
        }
    }
    println!("Zeilen {zeilen}, Paare {paare}, nur VEP {nur_vep}, nur anno-wgs {nur_wir}");
    for f in 0..22 {
        let tot = gleich[f] + ungleich[f];
        println!("{:18} gleich {:>9}  ungleich {:>7}  ({:.4} %)", NAMEN[f], gleich[f], ungleich[f], 100.0 * gleich[f] as f64 / tot.max(1) as f64);
    }
}

/// HGVSg von VEP (`--hgvsg`) gegen ClinVar CLNHGVS zählen. Eingabe: VEP-VCF aus
/// einer ClinVar-Eingabe, die CLNHGVS im INFO-Feld mitführt (`skripte/vep116_hgvsg.sh`).
/// Verglichen wird der Teil nach dem Doppelpunkt (VEP nennt im GTF-Modus das
/// Chromosom statt der RefSeq-Kennung).
fn run_hgvsg_vep(a: &[String]) {
    let f = File::open(&a[2]).expect("VEP-Datei");
    let rdr: Box<dyn BufRead> = if a[2].ends_with(".gz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    };
    let mut out: Box<dyn Write> = match a.get(3) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let (mut n, mut gleich, mut ohne) = (0u64, 0u64, 0u64);
    for l in rdr.lines() {
        let l = l.expect("Lesen");
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.split('\t').collect();
        if t.len() < 8 {
            continue;
        }
        let info = |k: &str| t[7].split(';').find_map(|x| x.strip_prefix(k)).unwrap_or("");
        let cv = info("CLNHGVS=");
        let vep = info("CSQ=").split(',').next().and_then(|e| e.split('|').nth(2)).map(vcf_unescape).unwrap_or_default();
        if cv.is_empty() {
            ohne += 1;
            continue;
        }
        n += 1;
        let teil = |x: &str| x.split_once(':').map(|y| y.1.to_string()).unwrap_or_default();
        if teil(cv) == teil(&vep) {
            gleich += 1;
        } else {
            let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}", t[1], t[3], t[4], cv, vep);
        }
    }
    println!("VEP HGVSg gegen ClinVar: {gleich} von {n} gleich ({:.3} %), {} ungleich, {ohne} ohne CLNHGVS", 100.0 * gleich as f64 / n.max(1) as f64, n - gleich);
}

/// HGVSc/HGVSp auf MANE-Transkripten gegen die ClinVar-Namen (`variant_summary`,
/// Spalte Name, z. B. `NM_000059.4(BRCA2):c.68-7T>A (p.Xyz)`).
/// NM und ENST werden über die MANE-Tabelle verbunden, nur bei gleicher Version
/// des ENST im annotierten VCF (dann ist die Sequenz gleich). Verbunden wird über
/// die ClinVar-VariationID (ID-Spalte des ClinVar-VCF).
/// anno-wgs-validate namen <variant_summary.tsv.gz> <MANE.summary.txt.gz> <annotiert.vcf> [unterschiede.tsv]
fn run_namen(a: &[String]) {
    let gz = |p: &str| -> Box<dyn BufRead> {
        let f = File::open(p).expect(p);
        if p.ends_with(".gz") {
            Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::with_capacity(1 << 20, f))
        }
    };
    // MANE: NM.v -> ENST.v
    let mut nm2enst: HashMap<String, String> = HashMap::new();
    let mut kopf: Vec<String> = Vec::new();
    for l in gz(&a[3]).lines() {
        let l = l.expect("MANE");
        let t: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            kopf = t.iter().map(|x| x.trim_start_matches('#').to_string()).collect();
            continue;
        }
        let i = |n: &str| kopf.iter().position(|k| k == n).expect(n);
        nm2enst.insert(t[i("RefSeq_nuc")].to_string(), t[i("Ensembl_nuc")].to_string());
    }
    // ClinVar-Namen je VariationID: (NM, c., p.)
    let mut namen: HashMap<String, (String, String, String)> = HashMap::new();
    let mut kopf: Vec<String> = Vec::new();
    for l in gz(&a[2]).lines() {
        let l = l.expect("variant_summary");
        let t: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            kopf = t.iter().map(|x| x.trim_start_matches('#').to_string()).collect();
            continue;
        }
        let i = |n: &str| kopf.iter().position(|k| k == n).expect(n);
        if t[i("Assembly")] != "GRCh38" {
            continue;
        }
        let name = t[i("Name")];
        let Some((nm, rest)) = name.split_once('(') else { continue };
        if !nm.starts_with("NM_") {
            continue;
        }
        let Some((_, hg)) = rest.split_once("):") else { continue };
        let (c, p) = match hg.split_once(" (") {
            Some((c, p)) => (c.to_string(), p.trim_end_matches(')').to_string()),
            None => (hg.to_string(), String::new()),
        };
        if !c.starts_with("c.") {
            continue;
        }
        namen.insert(t[i("VariationID")].to_string(), (nm.to_string(), c, p));
    }
    let mut out: Box<dyn Write> = match a.get(5) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let (mut n, mut ohne_mane, mut ohne_tx, mut c_gleich, mut p_n, mut p_gleich) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut c_wdh, mut p_kurz) = (0u64, 0u64);
    let teil = |x: &str| x.split_once(':').map(|y| vcf_unescape(y.1)).unwrap_or_default();
    for l in gz(&a[4]).lines() {
        let l = l.expect("VCF");
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        if t.len() < 8 || t[4].contains(',') {
            continue;
        }
        let Some((nm, c, p)) = namen.get(t[2]) else { continue };
        n += 1;
        let Some(enst) = nm2enst.get(nm) else {
            ohne_mane += 1;
            continue;
        };
        let csq = t[7].split(';').find_map(|x| x.strip_prefix("CSQ=")).unwrap_or("");
        let e = csq.split(',').map(|e| e.split('|').collect::<Vec<_>>()).find(|f| f.get(6) == Some(&enst.as_str()));
        let Some(f) = e else {
            ohne_tx += 1;
            continue;
        };
        let wc = teil(f.get(10).copied().unwrap_or(""));
        let wp = teil(f.get(11).copied().unwrap_or(""));
        // ClinVar schreibt Wiederholungen als c.699ATC[1]; VEP und wir nach HGVS als
        // del/dup mit 3'-Verschiebung. Gleiche Bedeutung ist so nicht prüfbar: eigene Klasse.
        if &wc == c {
            c_gleich += 1;
        } else if c.contains('[') && !wc.contains('[') {
            c_wdh += 1;
        } else {
            let _ = writeln!(out, "HGVSc\t{}\t{}\t{}\t{}\t{}\t{}", t[1], t[3], t[4], nm, c, wc);
        }
        if !p.is_empty() {
            p_n += 1;
            if &wp == p {
                p_gleich += 1;
            } else if fs_kurz_gleich(p, &wp) {
                // ClinVar kürzt Leserasterverschiebungen (p.Ile179fs); Anfang gleich.
                p_kurz += 1;
            } else {
                let _ = writeln!(out, "HGVSp\t{}\t{}\t{}\t{}\t{}\t{}", t[1], t[3], t[4], nm, p, wp);
            }
        }
    }
    let m = n - ohne_mane - ohne_tx;
    let mc = m;
    println!("ClinVar-Namen {n}, ohne MANE-Paar {ohne_mane}, ENST-Version fehlt im VCF {ohne_tx}, verglichen {m}");
    println!("HGVSc: gleich {c_gleich} von {mc} ({:.3} %), ungleich {} (davon ClinVar mit Wiederholungsschreibweise, wir del/dup: {c_wdh})", 100.0 * c_gleich as f64 / mc.max(1) as f64, mc - c_gleich);
    println!(
        "HGVSp: gleich {} von {p_n} ({:.3} %; davon ClinVar-Kurzform fs {p_kurz}), ungleich {}",
        p_gleich + p_kurz,
        100.0 * (p_gleich + p_kurz) as f64 / p_n.max(1) as f64,
        p_n - p_gleich - p_kurz
    );
}

/// "p.Ile179fs" (ClinVar) passt zu "p.Ile179AsnfsTer5": gleicher Anfang, dann eine
/// Aminosäure im Dreibuchstabencode und "fs".
fn fs_kurz_gleich(cv: &str, wir: &str) -> bool {
    let Some(kopf) = cv.strip_suffix("fs") else { return false };
    let Some(rest) = wir.strip_prefix(kopf) else { return false };
    rest.len() > 5 && rest.is_char_boundary(3) && rest[..3].bytes().all(|b| b.is_ascii_alphabetic()) && rest[3..].starts_with("fs")
}

/// Standard-Code (NCBI-Tabelle 1), Reihenfolge TCAG; eigene Tabelle, unabhängig von src/seq.rs.
fn wahr_codon(c: &[u8]) -> u8 {
    const AA: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let i = |b: u8| match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    };
    match (i(c[0]), i(c[1]), i(c[2])) {
        (Some(a), Some(b), Some(d)) => AA[a * 16 + b * 4 + d],
        _ => b'X',
    }
}

fn kompl(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    }
}

fn lese(p: &str) -> Box<dyn BufRead> {
    let f = File::open(p).expect("Datei");
    if p.ends_with(".gz") || p.ends_with(".bgz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    }
}

/// Wahrheit für Codons mit mehreren SNVs auf einem Haplotyp: aus Referenz,
/// MANE-CDS (GTF, eigene Auswertung) und genetischem Code, ohne VEP und ohne
/// den Code von anno-wgs. Geprüft werden HCSQ von anno-wgs und die Einzelangaben
/// (Amino_acids) in CSQ, wie VEP sie schreibt.
/// Aufruf: haplotyp <proben.vcf.gz> <gtf> <fasta> <anno-wgs.vcf.gz> [vep.vcf] [faelle.tsv]
fn run_haplotyp(a: &[String]) {
    // 1. MANE-CDS: Genompositionen je Transkript in CDS-Reihenfolge.
    // Transkript -> (Chromosom, Strang, CDS-Abschnitte, Rahmen des 5'-ersten Abschnitts)
    type Cds = (String, i8, Vec<(i64, i64)>, i64);
    let mut cds: HashMap<String, Cds> = HashMap::new();
    for l in lese(&a[3]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = l.splitn(9, '\t').collect();
        if c.len() < 9 || c[2] != "CDS" || !c[8].contains("\"MANE_Select\"") {
            continue;
        }
        let tid = c[8].split("transcript_id \"").nth(1).and_then(|x| x.split('"').next()).unwrap_or("").to_string();
        let e = cds.entry(tid).or_insert((c[0].to_string(), if c[6] == "-" { -1 } else { 1 }, Vec::new(), 0));
        e.2.push((c[3].parse().unwrap(), c[4].parse().unwrap()));
        let fr: i64 = c[7].parse().unwrap_or(0);
        // Rahmen des 5'-ersten Abschnitts merken.
        let erst = if e.1 > 0 { e.2.iter().map(|x| x.0).min() } else { e.2.iter().map(|x| x.1).max() };
        if (e.1 > 0 && erst == Some(c[3].parse().unwrap())) || (e.1 < 0 && erst == Some(c[4].parse().unwrap())) {
            e.3 = fr;
        }
    }
    let mut ort: HashMap<(String, i64), (String, usize)> = HashMap::new();
    let mut pos_je_tx: HashMap<String, Vec<i64>> = HashMap::new();
    for (tid, (ch, st, ex, fr)) in &cds {
        if *fr != 0 {
            continue;
        }
        let mut ex = ex.clone();
        ex.sort_by_key(|x| if *st > 0 { x.0 } else { -x.0 });
        let mut v = Vec::new();
        for (s, e) in ex {
            if *st > 0 {
                v.extend(s..=e);
            } else {
                v.extend((s..=e).rev());
            }
        }
        for (i, p) in v.iter().enumerate() {
            ort.insert((ch.clone(), *p), (tid.clone(), i));
        }
        pos_je_tx.insert(tid.clone(), v);
    }
    eprintln!("MANE-Transkripte {}, CDS-Basen {}", pos_je_tx.len(), ort.len());
    // 2. SNVs der ersten Probe mit Haplotyp.
    struct S {
        ch: String,
        pos: i64,
        r: String,
        alt: u8,
        hap: [bool; 2],
        ps: Option<String>,
        probe: usize,
    }
    let mut gruppen: BTreeMap<(String, usize), Vec<S>> = BTreeMap::new();
    for l in lese(&a[2]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(11, '\t').collect();
        if t.len() < 10 || t[3].len() != 1 {
            continue;
        }
        let pos: i64 = t[1].parse().unwrap();
        let Some((tid, i)) = ort.get(&(t[0].to_string(), pos)) else { continue };
        let k: Vec<&str> = t[8].split(':').collect();
        for (probe, smp) in l.split('\t').skip(9).enumerate() {
        let w: Vec<&str> = smp.split(':').collect();
        let gt = k.iter().position(|x| *x == "GT").and_then(|i| w.get(i)).copied().unwrap_or(".");
        let ps = k.iter().position(|x| *x == "PS").and_then(|i| w.get(i)).filter(|x| **x != ".").map(|x| x.to_string());
        let al: Vec<Option<usize>> = gt.split(['/', '|']).map(|x| x.parse().ok()).collect();
        if al.len() != 2 || al.iter().any(|x| x.is_none()) {
            continue;
        }
        let phased = gt.contains('|') || ps.is_some();
        for (ai, alt) in t[4].split(',').enumerate() {
            if alt.len() != 1 {
                continue;
            }
            let hap = [al[0] == Some(ai + 1), al[1] == Some(ai + 1)];
            let hom = hap[0] && hap[1];
            if !(hap[0] || hap[1]) || (!hom && !phased) {
                continue;
            }
            let blk = if hom { None } else { Some(ps.clone().unwrap_or_else(|| "|".into())) };
            gruppen.entry((tid.clone(), i / 3)).or_default().push(S { ch: t[0].into(), pos, r: t[3].into(), alt: alt.as_bytes()[0], hap, ps: blk, probe });
        }
        }
    }
    // 3. Fälle mit Wahrheit.
    let mut fa = Fasta::open(Path::new(&a[4])).expect("FASTA");
    struct Fall {
        tid: String,
        probe: usize,
        h: usize,
        glieder: Vec<(String, i64, String, u8)>,
        nr: usize,
        aa: String,
    }
    let mut faelle: Vec<Fall> = Vec::new();
    let mut seq_ch = String::new();
    let mut widerspruch = 0u64;
    for ((tid, k), g) in &gruppen {
        if g.len() < 2 {
            continue;
        }
        let mut proben: Vec<usize> = g.iter().map(|v| v.probe).collect();
        proben.sort_unstable();
        proben.dedup();
        for (probe, h) in proben.into_iter().flat_map(|p| [(p, 0), (p, 1)]) {
            let auf: Vec<&S> = g.iter().filter(|v| v.probe == probe && v.hap[h]).collect();
            if auf.len() < 2 {
                continue;
            }
            if auf.iter().enumerate().any(|(i, v)| auf[..i].iter().any(|w| w.pos == v.pos)) {
                widerspruch += 1;
                continue;
            }
            let mut b = auf.iter().filter_map(|v| v.ps.as_ref());
            if let Some(b0) = b.next() {
                if b.any(|x| x != b0) {
                    continue;
                }
            }
            let (ch, st, _, _) = &cds[tid];
            if seq_ch != *ch {
                fa.keep_only(ch);
                seq_ch = ch.clone();
            }
            let seq = fa.chrom(ch).expect("Chromosom");
            let gp = &pos_je_tx[tid][k * 3..k * 3 + 3];
            let base = |p: i64| -> u8 {
                let x = seq[(p - 1) as usize].to_ascii_uppercase();
                if *st > 0 { x } else { kompl(x) }
            };
            let rc: Vec<u8> = gp.iter().map(|&p| base(p)).collect();
            let mut ac = rc.clone();
            for v in &auf {
                let j = gp.iter().position(|&p| p == v.pos).unwrap();
                if base(v.pos) != if *st > 0 { v.r.as_bytes()[0] } else { kompl(v.r.as_bytes()[0]) } {
                    eprintln!("REF passt nicht: {} {}", v.ch, v.pos);
                }
                ac[j] = if *st > 0 { v.alt } else { kompl(v.alt) };
            }
            let (ra, aa) = (wahr_codon(&rc), wahr_codon(&ac));
            let aas = if ra == aa { (ra as char).to_string() } else { format!("{}/{}", ra as char, aa as char) };
            faelle.push(Fall { tid: tid.clone(), probe, h, glieder: auf.iter().map(|v| (v.ch.clone(), v.pos, v.r.clone(), v.alt)).collect(), nr: k + 1, aa: aas });
        }
    }
    eprintln!("Fälle (Codon, Haplotyp) {}, ausgelassen wegen zwei ALT an einer Position auf einem Haplotyp {widerspruch}", faelle.len());
    // 4. Annotierte Dateien lesen: nur die Zeilen der Fälle.
    let gesucht: HashSet<(String, i64)> = faelle.iter().flat_map(|f| f.glieder.iter().map(|g| (g.0.clone(), g.1))).collect();
    // Schlüssel mit ALT: aufgeteilte mehrallelische Stellen haben mehrere Zeilen je Position.
    let einlesen = |p: &str| -> HashMap<(String, i64, String), (String, String)> {
        let mut m = HashMap::new();
        for l in lese(p).lines() {
            let l = l.unwrap();
            if l.starts_with('#') {
                continue;
            }
            let t: Vec<&str> = l.splitn(9, '\t').collect();
            if t.len() < 8 {
                continue;
            }
            let Ok(pos) = t[1].parse::<i64>() else { continue };
            if !gesucht.contains(&(t[0].to_string(), pos)) {
                continue;
            }
            let get = |k: &str| t[7].split(';').find_map(|x| x.strip_prefix(k)).unwrap_or("").to_string();
            for alt in t[4].split(',') {
                m.insert((t[0].to_string(), pos, alt.to_string()), (get("CSQ="), get("HCSQ=")));
            }
        }
        m
    };
    let wir = einlesen(&a[5]);
    let vep = a.get(6).filter(|x| *x != "-").map(|p| einlesen(p));
    let mut out: Box<dyn Write> = match a.get(7) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    // Einzelangabe richtig, wenn jede Zeile des Falls die wahre Aminosäureänderung nennt.
    let einzel = |m: &HashMap<(String, i64, String), (String, String)>, f: &Fall| -> Option<bool> {
        let mut ok = true;
        for g in &f.glieder {
            let (csq, _) = m.get(&(g.0.clone(), g.1, (g.3 as char).to_string()))?;
            let e = csq.split(',').map(|e| e.split('|').collect::<Vec<_>>()).find(|e| {
                e.get(F_FEATURE).map(|x| x.split('.').next() == f.tid.split('.').next()).unwrap_or(false) && e.first() == Some(&(g.3 as char).to_string().as_str())
            })?;
            let p = e.get(F_PROT).copied().unwrap_or("");
            if e.get(F_AA).copied().unwrap_or("") != f.aa || p != f.nr.to_string() {
                ok = false;
            }
        }
        Some(ok)
    };
    let (mut n, mut hc_ok, mut hc_fehlt, mut cs_ok, mut vep_ok, mut vep_n) = (0, 0, 0, 0, 0, 0);
    for f in &faelle {
        n += 1;
        let g0 = &f.glieder[0];
        let hc = wir.get(&(g0.0.clone(), g0.1, (g0.3 as char).to_string())).map(|x| x.1.clone()).unwrap_or_default();
        let treffer = hc.split(',').map(|e| e.split('|').collect::<Vec<_>>()).find(|e| {
            e.first().map(|x| x.split('.').next() == f.tid.split('.').next()).unwrap_or(false)
                && e.get(1) == Some(&(f.probe + 1).to_string().as_str())
                && e.get(2) == Some(&(f.h + 1).to_string().as_str())
        });
        let hok = match &treffer {
            Some(e) => e.get(5) == Some(&f.aa.as_str()),
            None => {
                hc_fehlt += 1;
                false
            }
        };
        if hok {
            hc_ok += 1;
        }
        let c = einzel(&wir, f).unwrap_or(false);
        if c {
            cs_ok += 1;
        }
        let v = vep.as_ref().and_then(|m| einzel(m, f));
        if let Some(v) = v {
            vep_n += 1;
            if v {
                vep_ok += 1;
            }
        }
        let pos: Vec<String> = f.glieder.iter().map(|g| format!("{}:{}{}>{}", g.0, g.1, g.2, g.3 as char)).collect();
        let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}\tHCSQ={}\tCSQ_einzeln={}\tVEP={}", f.tid, f.probe + 1, f.h + 1, pos.join("&"), f.nr, f.aa, hok, c, v.map(|x| x.to_string()).unwrap_or("-".into()));
    }
    println!("Fälle {n}");
    println!("anno-wgs HCSQ richtig {hc_ok}, falsch {}, davon fehlt {hc_fehlt}", n - hc_ok);
    println!("Einzelangaben CSQ (wie VEP) richtig {cs_ok}, falsch {}", n - cs_ok);
    if vep.is_some() {
        println!("VEP richtig {vep_ok} von {vep_n}, falsch {}", vep_n - vep_ok);
    }
}

/// Nur Datensätze an MANE-CDS-Positionen behalten (für große Mehrproben-Dateien,
/// z. B. HGDP+1KG phasiert). Eigene GTF-Auswertung wie `haplotyp`.
/// Aufruf: cds-filtern <ein.vcf.gz|ein.bcf> <gtf> <aus.vcf>
fn run_cds_filtern(a: &[String]) {
    let mut cds: HashMap<String, HashSet<i64>> = HashMap::new();
    for l in lese(&a[3]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = l.splitn(9, '\t').collect();
        if c.len() < 9 || c[2] != "CDS" || !c[8].contains("\"MANE_Select\"") {
            continue;
        }
        let (s, e): (i64, i64) = (c[3].parse().unwrap(), c[4].parse().unwrap());
        cds.entry(c[0].to_string()).or_default().extend(s..=e);
    }
    let mut r = gc_io::vcf::Reader::open(&a[2], 4).expect("Eingabe");
    let mut w = gc_io::vcf::Writer::create(&a[4], r.header.clone(), gc_io::vcf::OutFmt::Z, 4).expect("Ausgabe");
    let (mut n, mut k) = (0u64, 0u64);
    let mut b = Vec::new();
    while r.read_line(&mut b).expect("Lesen") {
        n += 1;
        let mut t = b.splitn(3, |&c| c == b'\t');
        let ch = std::str::from_utf8(t.next().unwrap_or(b"")).unwrap_or("");
        let pos: i64 = std::str::from_utf8(t.next().unwrap_or(b"")).ok().and_then(|x| x.parse().ok()).unwrap_or(0);
        if cds.get(ch).is_some_and(|m| m.contains(&pos)) {
            w.write_line(&b).expect("Schreiben");
            k += 1;
        }
    }
    w.finish().expect("Abschluss");
    println!("Datensätze {n}, an MANE-CDS {k}");
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() >= 5 && a[1] == "cds-filtern" {
        run_cds_filtern(&a);
        return;
    }
    if a.len() >= 5 && a[1] == "bericht" {
        run_bericht(&a);
        return;
    }
    if a.len() >= 6 && a[1] == "haplotyp" {
        run_haplotyp(&a);
        return;
    }
    if a.len() >= 5 && a[1] == "namen" {
        run_namen(&a);
        return;
    }
    if a.len() >= 3 && a[1] == "hgvsg-vep" {
        run_hgvsg_vep(&a);
        return;
    }
    if a.len() >= 4 && a[1] == "vergleich" {
        run_vergleich(&a);
        return;
    }
    if a.len() >= 6 && a[1] == "liftover" {
        run_liftover(&a);
        return;
    }
    if a.len() >= 6 && a[1] == "builds" {
        run_builds(&a);
        return;
    }
    if a.len() >= 7 && a[1] == "clinvar" {
        run_clinvar(&a);
        return;
    }
    if a.len() < 7 || (a[1] != "vep" && a[1] != "vcf") {
        eprintln!("Aufruf: anno-wgs-validate <vep|vcf> <gtf> <fasta> <datei.gz> <chrom> <105|116> [unterschiede.tsv]");
        std::process::exit(2);
    }
    let vcf = a[1] == "vcf";
    let pos_norm = |x: &str| if vcf { x.to_string() } else { gnomad_pos(x) };
    // "85": gnomAD 2.1.1 (GRCh37) lief mit VEP 85; gerechnet wird nach Regeln 105, und
    // Schreibweisen, die VEP seit 85 geändert hat, werden vor dem Vergleich angeglichen.
    let rules = if a[6] == "105" || a[6] == "85" { Regeln::V105 } else { Regeln::V116 };
    let vep85 = a[6] == "85";
    let chrom = a[5].clone();
    let t0 = std::time::Instant::now();
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA");
    let seq = fa.chrom(&chrom).expect("Chromosom").to_vec();
    // GRCh37: b37 heißt "21", GENCODE v19 "chr21"
    let namen = [chrom.clone(), format!("chr{chrom}")];
    let raws = read_gtf(Path::new(&a[2]), &namen).expect("GTF");
    let txs: Vec<Tx> = raws.into_iter().map(|r| r.build(&seq)).collect();
    eprintln!("{} Transkripte geladen in {:.1} s", txs.len(), t0.elapsed().as_secs_f64());
    let idx = Index::new(txs);
    let by_id: HashMap<String, usize> = idx.txs.iter().enumerate().map(|(i, t)| (t.id.clone(), i)).collect();

    let mut out: Box<dyn Write> = match a.get(7) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let f = File::open(&a[4]).expect("VEP-Datei");
    let rdr: Box<dyn BufRead> = if a[4].ends_with(".gz") || a[4].ends_with(".bgz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    };
    let mut gleich = [0u64; 11];
    let mut ungleich = [0u64; 11];
    let mut nur_vep = 0u64;
    let mut nur_wir = 0u64;
    let mut paare = 0u64;
    let mut varianten = 0u64;
    let mut andere_chrom = 0u64;
    let mut art: BTreeMap<String, u64> = BTreeMap::new();
    // Feldnummern aus dem Kopf: gnomAD 2.1.1 hat vor ALLELE_NUM noch Existing_variation
    let (mut f_allele_num, mut f_dist) = (F_ALLELE_NUM, F_DIST);
    for line in rdr.lines() {
        let line = line.expect("Lesen");
        if line.starts_with('#') {
            if let Some(fmt) = line.strip_prefix("##INFO=<ID=").filter(|x| x.starts_with("CSQ,") || x.starts_with("vep,")).and_then(|x| x.split_once("Format: ")).map(|x| x.1) {
                let n: Vec<&str> = fmt.trim_end_matches(['"', '>']).split('|').collect();
                f_allele_num = n.iter().position(|x| *x == "ALLELE_NUM").unwrap_or(F_ALLELE_NUM);
                f_dist = n.iter().position(|x| *x == "DISTANCE").unwrap_or(F_DIST);
            }
            continue;
        }
        let t0: Vec<&str> = line.split('\t').collect();
        // Nur das gewählte Chromosom; Referenz und Transkripte sind nur dafür geladen.
        if t0.first() != Some(&chrom.as_str()) {
            andere_chrom += 1;
            continue;
        }
        // Je Allel ein Datensatz; im VCF mehrere ALT, CSQ-Einträge nach ALLELE_NUM.
        let mut recs: Vec<[String; 5]> = Vec::new();
        if vcf {
            if t0.len() < 8 {
                continue;
            }
            // gnomAD 4.1 schreibt CSQ=, gnomAD 2.1.1 (GRCh37) vep=
            let csq = t0[7].split(';').find_map(|x| x.strip_prefix("CSQ=").or_else(|| x.strip_prefix("vep="))).unwrap_or("");
            let alts: Vec<&str> = t0[4].split(',').collect();
            for (i, alt) in alts.iter().enumerate() {
                let e: Vec<&str> = csq
                    .split(',')
                    .filter(|x| {
                        let n = x.split('|').nth(f_allele_num).and_then(|y| y.parse::<usize>().ok());
                        n.map(|n| n == i + 1).unwrap_or(alts.len() == 1)
                    })
                    .collect();
                recs.push([t0[0].into(), t0[1].into(), t0[3].into(), alt.to_string(), e.join(",")]);
            }
        } else {
            if t0.len() < 5 {
                continue;
            }
            recs.push([t0[0].into(), t0[1].into(), t0[2].into(), t0[3].into(), t0[4].into()]);
        }
        for r in &recs {
        let t: Vec<&str> = r.iter().map(|x| x.as_str()).collect();
        let pos: i64 = t[1].parse().unwrap();
        let mut v = Var::from_vcf(pos, t[2].as_bytes(), t[3].as_bytes());
        // gnomAD 4.1 lief mit `--minimal`.
        v.minimise();
        varianten += 1;
        let mut seen: HashSet<usize> = HashSet::new();
        for entry in t[4].split(',') {
            let f: Vec<&str> = entry.split('|').collect();
            if f.len() < 20 || f[F_FTYPE] != "Transcript" {
                continue;
            }
            // VEP mit --gtf schreibt die Version an die ID (ENST...N.4).
            let fid = match f[F_FEATURE].split_once('.') {
                Some((x, v)) if v.bytes().all(|c| c.is_ascii_digit()) => x,
                _ => f[F_FEATURE],
            };
            let ti = match by_id.get(fid) {
                Some(&i) => i,
                None => {
                    nur_vep += 1;
                    *art.entry("Transkript fehlt im GTF".into()).or_default() += 1;
                    continue;
                }
            };
            seen.insert(ti);
            paare += 1;
            let tx = &idx.txs[ti];
            let mut c = Ctx::new(tx, &v, rules);
            let o = c.output(Some(&seq));
            let mut ours_cons: Vec<&str> = o.consequences.clone();
            ours_cons.sort();
            let mut vep_cons: Vec<&str> = f[F_CONS].split('&').collect();
            vep_cons.sort();
            let s = |x: &Option<String>| x.clone().unwrap_or_default();
            let mut wir = [
                ours_cons.join("&"),
                s(&o.exon),
                s(&o.intron),
                pos_norm(&s(&o.cdna_pos)),
                pos_norm(&s(&o.cds_pos)),
                pos_norm(&s(&o.prot_pos)),
                s(&o.amino_acids),
                s(&o.codons),
                o.distance.map(|d| d.to_string()).unwrap_or_default(),
                s(&o.hgvsc),
                s(&o.hgvsp),
            ];
            // VEP schreibt im VCF ein "-" als leeren Wert.
            if vcf {
                wir.iter_mut().filter(|w| *w == "-").for_each(|w| w.clear());
            }
            let vep = [
                vep_cons.join("&"),
                f[F_EXON].to_string(),
                f[F_INTRON].to_string(),
                f[F_CDNA].to_string(),
                f[F_CDS].to_string(),
                f[F_PROT].to_string(),
                f[F_AA].to_string(),
                f[F_CODONS].to_string(),
                f[f_dist].to_string(),
                vcf_unescape(f[F_HGVSC]),
                vcf_unescape(f[F_HGVSP]),
            ];
            let mut vep = vep;
            if vep85 {
                angleichen85(&mut wir, &mut vep);
            }
            for k in 0..11 {
                if wir[k] == vep[k] {
                    gleich[k] += 1;
                } else {
                    ungleich[k] += 1;
                    let _ = writeln!(
                        out,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        FELDER[k], chrom, pos, t[2], t[3], tx.id, tx.biotype, tx.strand, vep[k], wir[k]
                    );
                }
            }
        }
        for ti in idx.near(v.start, v.end) {
            if !seen.contains(&ti) {
                let tx = &idx.txs[ti];
                let mut c = Ctx::new(tx, &v, rules);
                let o = c.output(None);
                if o.consequences != ["intergenic_variant"] {
                    nur_wir += 1;
                    let _ = writeln!(
                        out,
                        "nur_wir\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t-\t{}",
                        chrom, pos, t[2], t[3], tx.id, tx.biotype, tx.strand, o.consequences.join("&")
                    );
                }
            }
        }
        }
    }
    println!("Varianten {varianten}, Paare Variante x Transkript {paare}, nur VEP {nur_vep}, nur anno-wgs {nur_wir}");
    if andere_chrom > 0 {
        println!("  Zeilen anderer Chromosomen übersprungen: {andere_chrom}");
    }
    for (k, n) in art {
        println!("  {k}: {n}");
    }
    for k in 0..11 {
        let tot = gleich[k] + ungleich[k];
        println!(
            "{:18} gleich {:>9}  ungleich {:>7}  ({:.4} %)",
            FELDER[k],
            gleich[k],
            ungleich[k],
            100.0 * gleich[k] as f64 / tot.max(1) as f64
        );
    }
    eprintln!("Laufzeit {:.1} s", t0.elapsed().as_secs_f64());
}

/// Liftover GRCh37 → GRCh38 gegen ClinVar: ClinVar führt jede Variante mit
/// derselben VariationID in beiden Builds (eigene Abbildung von NCBI, nicht über
/// die Kette). Für jede Variante der GRCh37-VCF, deren ID auch in der GRCh38-VCF
/// steht (je ein ALT), wird der Schlüssel aus `liftover::Kette::variante` mit
/// dem GRCh38-Eintrag verglichen.
/// Schreibweisen von VEP 85 und VEP 105 angleichen (Feldreihenfolge wie FELDER):
/// - Folgen, die es in VEP 85 noch nicht gab, fallen bei uns weg
///   (splice_polypyrimidine_tract_variant; splice_donor_region_variant und
///   splice_donor_5th_base_variant hießen damals splice_region_variant);
/// - VEP 85 schreibt zu non_coding_transcript_exon_variant noch non_coding_transcript_variant;
/// - HGVSc del/dup mit den Basen dahinter (c.5delA), VEP 105 ohne (c.5del);
/// - stille Varianten: VEP 85 HGVSp "c.16A>C(p.=)", VEP 105 "p.Arg6=".
fn angleichen85(wir: &mut [String; 11], vep: &mut [String; 11]) {
    let mut w: Vec<&str> = wir[0].split('&').filter(|x| !x.is_empty()).collect();
    let neu_region = w.iter().any(|x| *x == "splice_donor_region_variant" || *x == "splice_donor_5th_base_variant");
    w.retain(|x| !matches!(*x, "splice_polypyrimidine_tract_variant" | "splice_donor_region_variant" | "splice_donor_5th_base_variant"));
    if neu_region && !w.iter().any(|x| matches!(*x, "splice_region_variant" | "splice_donor_variant" | "splice_acceptor_variant")) {
        w.push("splice_region_variant");
    }
    w.sort();
    wir[0] = w.join("&");
    let mut v: Vec<&str> = vep[0].split('&').collect();
    if v.contains(&"non_coding_transcript_exon_variant") {
        v.retain(|x| *x != "non_coding_transcript_variant");
    }
    vep[0] = v.join("&");
    let h = vep[9].clone();
    for op in ["del", "dup"] {
        if let Some(i) = h.rfind(op) {
            let rest = &h[i + 3..];
            if !rest.is_empty() && rest.bytes().all(|c| b"ACGTN".contains(&c)) {
                vep[9] = h[..i + 3].to_string();
                break;
            }
        }
    }
    if vep[10].ends_with("(p.=)") && wir[10].ends_with('=') {
        vep[10] = wir[10].clone();
    }
}

/// Aufruf: liftover <kette.chain.gz> <grch37.fasta> <clinvar_grch37.vcf.gz> <clinvar_grch38.vcf.gz> [abweichungen.tsv]
fn run_liftover(a: &[String]) {
    use anno_wgs::liftover::{Kette, Lift};
    let kette = Kette::lesen(&a[2]).expect("Kettendatei");
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA GRCh37");
    let lesen = |p: &str| BufReader::new(MultiGzDecoder::new(File::open(p).expect("VCF")));
    let mut g38: HashMap<String, (String, u32, Vec<u8>, Vec<u8>)> = HashMap::new();
    for l in lesen(&a[5]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(6, '\t').collect();
        if t[4] == "." || t[4].contains(',') {
            continue;
        }
        let (p, r, x) = anno_wgs::paket::minimal(t[1].parse().unwrap(), t[3].as_bytes(), t[4].as_bytes());
        let c = if t[0] == "MT" { "chrM".to_string() } else { format!("chr{}", t[0]) };
        g38.insert(t[2].to_string(), (c, p, r, x));
    }
    eprintln!("GRCh38: {} Varianten", g38.len());
    let mut out = a.get(6).map(|p| BufWriter::new(File::create(p).unwrap()));
    let (mut gleich, mut anders, mut fehlt, mut grenze, mut alt, mut ohne) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let mut cur = String::new();
    let mut seq: Vec<u8> = Vec::new();
    for l in lesen(&a[4]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(6, '\t').collect();
        if t[4] == "." || t[4].contains(',') || !t[3].bytes().chain(t[4].bytes()).all(|b| b"ACGTN".contains(&b)) {
            continue;
        }
        let Some(soll) = g38.get(t[2]) else {
            ohne += 1;
            continue;
        };
        if t[0] != cur {
            cur = t[0].to_string();
            seq = if fa.has(&cur) { fa.chrom(&cur).unwrap().to_ascii_uppercase() } else { Vec::new() };
        }
        match kette.variante(t[0], t[1].parse().unwrap(), t[3].as_bytes(), t[4].as_bytes(), &seq) {
            Lift::Ja(c, p, r, x) => {
                if (&c, p, &r, &x) == (&soll.0, soll.1, &soll.2, &soll.3) {
                    gleich += 1;
                } else {
                    anders += 1;
                    if let Some(o) = out.as_mut() {
                        writeln!(o, "{}\t{}:{} {}>{}\tanno-wgs {}:{} {}>{}\tClinVar {}:{} {}>{}", t[2], t[0], t[1], t[3], t[4], c, p, String::from_utf8_lossy(&r), String::from_utf8_lossy(&x), soll.0, soll.1, String::from_utf8_lossy(&soll.2), String::from_utf8_lossy(&soll.3)).unwrap();
                    }
                }
            }
            Lift::Fehlt => fehlt += 1,
            Lift::Grenze => grenze += 1,
            Lift::Alt => alt += 1,
        }
    }
    let n = gleich + anders + fehlt + grenze + alt;
    println!("liftover\tgleich\t{gleich}\tanders\t{anders}\tohne_kette\t{fehlt}\tblockgrenze\t{grenze}\tnur_alt\t{alt}\tgesamt\t{n}\tid_nur_grch37\t{ohne}");
}

/// Werte eines Allels aus den Paketen (gnomAD_*, ClinVar_*, dbSNP) als Text, Felder sortiert.
fn paketwerte(info: &str, i: usize) -> String {
    let mut v: Vec<String> = info
        .split(';')
        .filter(|x| x.starts_with("gnomAD_") || x.starts_with("ClinVar_") || x.starts_with("dbSNP="))
        .filter_map(|x| {
            let (k, w) = x.split_once('=')?;
            let w = w.split(',').nth(i)?;
            (w != ".").then(|| format!("{k}={w}"))
        })
        .collect();
    v.sort();
    v.join(";")
}

/// Aufruf: builds <kette.chain.gz> <grch37.fasta> <anno37.vcf.gz> <anno38.vcf.gz> [abw.tsv]
/// Dieselbe Probe auf GRCh37 und GRCh38 annotiert: jedes GRCh37-Allel wird übertragen und,
/// wenn die GRCh38-Datei dasselbe Allel hat, die gnomAD-, ClinVar- und rsID-Werte verglichen.
fn run_builds(a: &[String]) {
    use anno_wgs::liftover::{Kette, Lift};
    let kette = Kette::lesen(&a[2]).expect("Kettendatei");
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA GRCh37");
    let lesen = |p: &str| BufReader::with_capacity(1 << 20, MultiGzDecoder::new(File::open(p).expect("VCF")));
    let mut g38: HashMap<(String, u32, Vec<u8>, Vec<u8>), String> = HashMap::new();
    for l in lesen(&a[5]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        for (i, alt) in t[4].split(',').enumerate() {
            let (p, r, x) = anno_wgs::paket::minimal(t[1].parse().unwrap(), t[3].as_bytes(), alt.as_bytes());
            g38.insert((t[0].to_string(), p, r, x), paketwerte(t[7], i));
        }
    }
    eprintln!("GRCh38: {} Allele", g38.len());
    let mut out = a.get(6).map(|p| BufWriter::new(File::create(p).unwrap()));
    let (mut gleich, mut anders, mut nur37, mut nicht, mut beide_leer) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut feld_anders: BTreeMap<String, u64> = BTreeMap::new();
    let mut cur = String::new();
    let mut seq: Vec<u8> = Vec::new();
    for l in lesen(&a[4]).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        if t[0] != cur {
            cur = t[0].to_string();
            seq = if fa.has(&cur) { fa.chrom(&cur).unwrap().to_vec() } else { Vec::new() };
        }
        for (i, alt) in t[4].split(',').enumerate() {
            let w37 = paketwerte(t[7], i);
            let Lift::Ja(c, p, r, x) = kette.variante(t[0], t[1].parse().unwrap(), t[3].as_bytes(), alt.as_bytes(), &seq) else {
                nicht += 1;
                continue;
            };
            let Some(w38) = g38.get(&(c.clone(), p, r, x)) else {
                nur37 += 1;
                continue;
            };
            if w37 == *w38 {
                gleich += 1;
                if w37.is_empty() {
                    beide_leer += 1;
                }
            } else {
                anders += 1;
                let m37: HashMap<&str, &str> = w37.split(';').filter_map(|x| x.split_once('=')).collect();
                let m38: HashMap<&str, &str> = w38.split(';').filter_map(|x| x.split_once('=')).collect();
                let mut ks: Vec<&str> = m37.keys().chain(m38.keys()).copied().collect();
                ks.sort();
                ks.dedup();
                for k in ks {
                    if m37.get(k) != m38.get(k) {
                        *feld_anders.entry(k.to_string()).or_default() += 1;
                    }
                }
                if let Some(o) = out.as_mut() {
                    let _ = writeln!(o, "{}\t{}\t{}\t{}\t{}:{}\t{}\t{}", t[0], t[1], t[3], alt, c, p, w37, w38);
                }
            }
        }
    }
    println!("builds\tgleich\t{gleich}\tdavon_ohne_werte\t{beide_leer}\tanders\t{anders}\tnur_grch37\t{nur37}\tnicht_uebertragen\t{nicht}");
    for (k, n) in feld_anders {
        println!("  anders {k}: {n}");
    }
}

/// Genomisches HGVS (g. oder m.) in die Referenz einsetzen und den Bereich [lo, hi]
/// (1-basiert) als Sequenz zurückgeben. Versteht >, del, dup, ins, delins, inv und
/// Wiederholungen `X[n]`, auch die alten Schreibweisen mit Basen oder Längen hinter
/// del/dup (ClinVar 2018). None: nicht lesbar.
fn hgvs_einsetzen(seq: &[u8], h: &str, lo: usize, hi: usize) -> Option<Vec<u8>> {
    let x = h.split_once(":g.").or_else(|| h.split_once(":m."))?.1.to_ascii_uppercase();
    let ziffern = |s: &str| s.bytes().take_while(|b| b.is_ascii_digit()).count();
    let n1 = ziffern(&x);
    let a: usize = x[..n1].parse().ok()?;
    let mut rest = &x[n1..];
    let mut e = a;
    if let Some(r) = rest.strip_prefix('_') {
        let n2 = ziffern(r);
        e = r[..n2].parse().ok()?;
        rest = &r[n2..];
    }
    let basen = |s: &str| s.bytes().all(|b| b"ACGTN".contains(&b));
    if a < lo || e > hi || a == 0 || e < a {
        return None;
    }
    let mid = &seq[a - 1..e];
    let (mut von, mut bis) = (a, e);
    let neu: Vec<u8> = if let Some((r, x)) = rest.split_once('>') {
        if !basen(r) || !basen(x) {
            return None;
        }
        x.as_bytes().to_vec()
    } else if let Some(i) = rest.find("INS").filter(|_| rest.starts_with("DEL")) {
        let x = &rest[i + 3..];
        if !basen(x) {
            return None;
        }
        x.as_bytes().to_vec()
    } else if let Some(r) = rest.strip_prefix("DEL") {
        if !(basen(r) || r.bytes().all(|b| b.is_ascii_digit())) {
            return None;
        }
        Vec::new()
    } else if let Some(r) = rest.strip_prefix("DUP") {
        if !(basen(r) || r.bytes().all(|b| b.is_ascii_digit())) {
            return None;
        }
        [mid, mid].concat()
    } else if let Some(r) = rest.strip_prefix("INS") {
        if !basen(r) || r.is_empty() || e != a + 1 {
            return None;
        }
        [&mid[..1], r.as_bytes(), &mid[1..]].concat()
    } else if let Some(r) = rest.strip_prefix("INV") {
        if !basen(r) {
            return None;
        }
        mid.iter().rev().map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => *x,
        }).collect()
    } else if let Some((u, n)) = rest.strip_suffix(']').and_then(|r| r.split_once('[')) {
        // Wiederholung ab a: vorhandene Einheiten zählen und durch n ersetzen
        let n: usize = n.parse().ok()?;
        let u = if u.is_empty() { mid.to_vec() } else if basen(u) { u.as_bytes().to_vec() } else { return None };
        if u.is_empty() {
            return None;
        }
        let mut k = 0;
        while seq.get(a - 1 + k * u.len()..a - 1 + (k + 1) * u.len()) == Some(&u[..]) {
            k += 1;
        }
        bis = a - 1 + k * u.len();
        von = a;
        if bis + 1 > hi {
            return None;
        }
        u.repeat(n)
    } else {
        return None;
    };
    Some([&seq[lo - 1..von - 1], &neu[..], &seq[bis..hi]].concat())
}

/// Allel ohne gemeinsames Ende und gemeinsamen Anfang (eine Base bleibt), eigener Code.
fn kuerzen(pos: u64, r: &str, a: &str) -> (u64, String, String) {
    let ende = r.bytes().rev().zip(a.bytes().rev()).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count().min(r.len().min(a.len()) - 1);
    let (r, a) = (&r[..r.len() - ende], &a[..a.len() - ende]);
    let anfang = r.bytes().zip(a.bytes()).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count().min(r.len().min(a.len()) - 1);
    (pos + anfang as u64, r[anfang..].to_ascii_uppercase(), a[anfang..].to_ascii_uppercase())
}

/// `bericht <PREFIX.variants.tsv> <probe.vcf.gz> <clinvar.vcf.gz> [abw.tsv]`: P/LP-Funde
/// des Berichts gegen die direkte Verknüpfung der Eingabe-VCF mit der ClinVar-VCF:
/// fehlende und überzählige Funde, Sterne, Gen gegen GENEINFO.
fn run_bericht(a: &[String]) {
    type Ort = (String, u64, String, String);
    let chrom = |c: &str| match c.strip_prefix("chr").unwrap_or(c) {
        "MT" => "M".to_string(),
        c => c.to_string(),
    };
    // Probe: getragene Allele
    let mut probe: HashSet<Ort> = HashSet::new();
    let mut r = gc_io::vcf::Reader::open(&a[3], 3).expect("Proben-VCF");
    let mut b = Vec::new();
    while r.read_line(&mut b).expect("Proben-VCF") {
        let l = String::from_utf8_lossy(&b);
        let t: Vec<&str> = l.split('\t').collect();
        let gt = t.get(9).and_then(|x| x.split(':').next()).unwrap_or("");
        for (i, alt) in t[4].split(',').enumerate() {
            if gt.split(['/', '|']).any(|g| g == (i + 1).to_string()) {
                let (p, x, y) = kuerzen(t[1].parse().unwrap(), t[3], alt);
                probe.insert((chrom(t[0]), p, x, y));
            }
        }
    }
    // Wahrheit: P/LP-Zeilen von ClinVar an diesen Allelen: Sterne und Gene
    let mut soll: BTreeMap<Ort, (u8, Vec<String>)> = BTreeMap::new();
    let mut r = gc_io::vcf::Reader::open(&a[4], 3).expect("ClinVar");
    while r.read_line(&mut b).expect("ClinVar") {
        let l = String::from_utf8_lossy(&b);
        let t: Vec<&str> = l.split('\t').collect();
        if t[4] == "." {
            continue;
        }
        let feld = |k: &str| t[7].split(';').find_map(|x| x.strip_prefix(k)).unwrap_or("");
        let sig = feld("CLNSIG=");
        if sig.contains("Conflicting") || !sig.to_lowercase().contains("pathogenic") {
            continue;
        }
        let (p, x, y) = kuerzen(t[1].parse().unwrap(), t[3], t[4]);
        let ort = (chrom(t[0]), p, x, y);
        if !probe.contains(&ort) {
            continue;
        }
        let rev = feld("CLNREVSTAT=");
        let sterne = if rev == "practice_guideline" { 4 } else if rev.contains("expert_panel") { 3 } else if rev.contains("multiple_submitters") { 2 } else if rev.starts_with("criteria_provided") { 1 } else { 0 };
        let gene: Vec<String> = feld("GENEINFO=").split('|').filter_map(|g| g.split(':').next()).filter(|g| !g.is_empty()).map(String::from).collect();
        let e = soll.entry(ort).or_insert((0, vec![]));
        e.0 = e.0.max(sterne);
        e.1.extend(gene);
    }
    let text = std::fs::read_to_string(&a[2]).expect("variants.tsv");
    let mut abw: Vec<String> = vec![];
    let (mut gefunden, mut zuviel, mut stern_falsch, mut gen_gleich, mut gen_anders, mut ohne_gen) = (HashSet::new(), 0, 0, 0, 0, 0);
    for l in text.lines().skip(1).filter(|l| l.starts_with("clinvar_plp")) {
        let t: Vec<&str> = l.split('\t').collect();
        let (p, x, y) = kuerzen(t[2].parse().unwrap(), t[3], t[4]);
        let ort = (chrom(t[1]), p, x, y);
        match soll.get(&ort) {
            None => {
                zuviel += 1;
                abw.push(format!("überzählig\t{l}"));
            }
            Some((s, gene)) => {
                if t[25] != s.to_string() {
                    stern_falsch += 1;
                    abw.push(format!("Sterne {s}\t{l}"));
                }
                if gene.is_empty() {
                    ohne_gen += 1;
                } else if gene.iter().any(|g| g == t[6]) {
                    gen_gleich += 1;
                } else {
                    gen_anders += 1;
                    abw.push(format!("Gen {}\t{l}", gene.join("|")));
                }
                gefunden.insert(ort);
            }
        }
    }
    for o in soll.keys().filter(|o| !gefunden.contains(*o)) {
        abw.push(format!("fehlt\t{}\t{}\t{}\t{}", o.0, o.1, o.2, o.3));
    }
    println!("ClinVar P/LP an getragenen Allelen: {}, im Bericht {}, fehlend {}, überzählig {zuviel}", soll.len(), gefunden.len(), soll.len() - gefunden.len());
    println!("Sterne verschieden: {stern_falsch}");
    println!("Gen wie GENEINFO: {gen_gleich}, anders {gen_anders}, ClinVar ohne Gen {ohne_gen}");
    if let Some(p) = a.get(5) {
        std::fs::write(p, abw.join("\n") + "\n").expect("Abweichungen");
    }
}
