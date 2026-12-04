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
use anno_wgs::hgvs::{grch38_accession, hgvsg};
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
    let acc = grch38_accession(&chrom).expect("Chromosom ohne RefSeq-Kennung");
    let t0 = std::time::Instant::now();
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA");
    let seq = fa.chrom(&chrom).expect("Chromosom").to_vec();
    let raws = read_gtf(Path::new(&a[2]), std::slice::from_ref(&chrom)).expect("GTF");
    let idx = Index::new(raws.into_iter().map(|r| r.build(&seq)).collect());
    let mut out: Box<dyn Write> = match a.get(7) {
        Some(p) => Box::new(BufWriter::new(File::create(p).expect("Ausgabe"))),
        None => Box::new(std::io::sink()),
    };
    let rdr = BufReader::with_capacity(1 << 20, MultiGzDecoder::new(File::open(&a[4]).expect("ClinVar")));
    let (mut n, mut g_eq, mut g_ne, mut g_none) = (0u64, 0u64, 0u64, 0u64);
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

fn main() {
    let a: Vec<String> = std::env::args().collect();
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
    let rules = if a[6] == "105" { Regeln::V105 } else { Regeln::V116 };
    let chrom = a[5].clone();
    let t0 = std::time::Instant::now();
    let mut fa = Fasta::open(Path::new(&a[3])).expect("FASTA");
    let seq = fa.chrom(&chrom).expect("Chromosom").to_vec();
    let raws = read_gtf(Path::new(&a[2]), std::slice::from_ref(&chrom)).expect("GTF");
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
    for line in rdr.lines() {
        let line = line.expect("Lesen");
        if line.starts_with('#') {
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
            let csq = t0[7].split(';').find_map(|x| x.strip_prefix("CSQ=")).unwrap_or("");
            let alts: Vec<&str> = t0[4].split(',').collect();
            for (i, alt) in alts.iter().enumerate() {
                let e: Vec<&str> = csq
                    .split(',')
                    .filter(|x| {
                        let n = x.split('|').nth(F_ALLELE_NUM).and_then(|y| y.parse::<usize>().ok());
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
                f[F_DIST].to_string(),
                vcf_unescape(f[F_HGVSC]),
                vcf_unescape(f[F_HGVSP]),
            ];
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
