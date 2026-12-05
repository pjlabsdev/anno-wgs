//! VCF annotieren: Folgen je Transkript als INFO/CSQ im Format von VEP.
//!
//! Die ersten 22 CSQ-Felder entsprechen `--fields` aus validation/ (gleiche
//! Reihenfolge wie die gnomAD-4.1-Annotation), damit die Ausgabe direkt mit
//! VEP verglichen werden kann.

use crate::csq::{rank, Ctx, Regeln, Var};
use crate::fasta::Fasta;
use crate::hgvs::{grch38_accession, hgvsg};
use crate::index::Index;
use crate::tx::{read_gtf, RawTxPub};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub const CSQ_FIELDS: &str = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|ALLELE_NUM|DISTANCE|STRAND|FLAGS|VARIANT_CLASS|HGVSg|CANONICAL|MANE_SELECT|MANE_PLUS_CLINICAL|ENSP";

pub struct Optionen {
    pub gtf: String,
    pub fasta: String,
    pub input: String,
    pub output: String,
    pub regeln: Regeln,
    pub threads: usize,
    /// Datenpaket gnomAD (AWGPAK1), optional.
    pub gnomad: Option<String>,
    /// ClinVar-Tabelle (AWGTAB1 aus `anno-wgs-paket clinvar`), optional.
    pub clinvar: Option<String>,
    /// rsID-Tabelle (AWGTAB1 aus `anno-wgs-paket dbsnp`), optional.
    pub rsid: Option<String>,
}

#[derive(Default, Debug)]
pub struct Zaehler {
    pub zeilen: u64,
    pub allele: u64,
    pub uebersprungen: u64,
    pub eintraege: u64,
    /// Allele mit Treffer im gnomAD-Paket.
    pub gnomad_treffer: u64,
    /// Allele mit Treffer in der ClinVar-Tabelle.
    pub clinvar_treffer: u64,
    /// Allele mit rsID.
    pub rsid_treffer: u64,
    /// HCSQ-Angaben (Codon mit mehreren Varianten auf einem Haplotyp).
    pub hcsq: u64,
}

/// Wirkung je Folge (VEP Constants, IMPACT).
pub fn impact(term: &str) -> &'static str {
    match term {
        "transcript_ablation" | "splice_acceptor_variant" | "splice_donor_variant" | "stop_gained" | "frameshift_variant" | "stop_lost" | "start_lost"
        | "transcript_amplification" | "feature_elongation" | "feature_truncation" => "HIGH",
        "inframe_insertion" | "inframe_deletion" | "missense_variant" | "protein_altering_variant" => "MODERATE",
        "splice_donor_5th_base_variant" | "splice_region_variant" | "splice_donor_region_variant" | "splice_polypyrimidine_tract_variant"
        | "incomplete_terminal_codon_variant" | "start_retained_variant" | "stop_retained_variant" | "synonymous_variant" => "LOW",
        _ => "MODIFIER",
    }
}

/// Zeichen, die VEP in VCF-Werten maskiert (`;` `=` `,` `|` Leerzeichen).
fn esc(s: &str) -> String {
    if !s.bytes().any(|c| matches!(c, b';' | b'=' | b',' | b'|' | b' ' | b'%')) {
        return s.to_string();
    }
    let mut o = String::with_capacity(s.len() + 6);
    for c in s.chars() {
        match c {
            '%' => o.push_str("%25"),
            ';' => o.push_str("%3B"),
            '=' => o.push_str("%3D"),
            ',' => o.push_str("%2C"),
            '|' => o.push_str("%7C"),
            ' ' => o.push_str("%20"),
            _ => o.push(c),
        }
    }
    o
}

struct Chrom {
    name: String,
    seq: Vec<u8>,
    idx: Index,
}

/// CSQ-Einträge für ein Allel.
fn annotate_allele(ch: &Chrom, v: &Var, allele_num: usize, regeln: Regeln, out: &mut Vec<String>) {
    let allele = if v.a.is_empty() { "-".to_string() } else { String::from_utf8_lossy(&v.a).to_string() };
    let class = v.class();
    let g = grch38_accession(&ch.name).and_then(|acc| hgvsg(&ch.seq, acc, v)).unwrap_or_default();
    let mut any = false;
    for ti in ch.idx.near(v.start, v.end) {
        let tx = &ch.idx.txs[ti];
        let mut c = Ctx::new(tx, v, regeln);
        let o = c.output(Some(&ch.seq));
        if o.consequences == ["intergenic_variant"] {
            continue;
        }
        any = true;
        let worst = o.consequences.iter().min_by_key(|t| rank(t)).copied().unwrap_or("");
        let mut flags = Vec::new();
        if tx.cds_start_nf {
            flags.push("cds_start_NF");
        }
        if tx.cds_end_nf {
            flags.push("cds_end_NF");
        }
        let s = |x: &Option<String>| esc(x.as_deref().unwrap_or(""));
        let f: [String; 27] = [
            allele.clone(),
            o.consequences.join("&"),
            impact(worst).to_string(),
            tx.gene_name.clone(),
            tx.gene_id.clone(),
            "Transcript".to_string(),
            tx.id_v(),
            tx.biotype.clone(),
            s(&o.exon),
            s(&o.intron),
            s(&o.hgvsc),
            s(&o.hgvsp),
            s(&o.cdna_pos),
            s(&o.cds_pos),
            s(&o.prot_pos),
            s(&o.amino_acids),
            s(&o.codons),
            allele_num.to_string(),
            o.distance.map(|d| d.to_string()).unwrap_or_default(),
            tx.strand.to_string(),
            flags.join("&"),
            class.to_string(),
            esc(&g),
            if tx.canonical { "YES".into() } else { String::new() },
            if tx.mane_select { tx.id_v() } else { String::new() },
            if tx.mane_plus_clinical { tx.id_v() } else { String::new() },
            tx.protein_id.clone(),
        ];
        // Wie der VCF-Schreiber von VEP: ein Wert "-" bleibt leer (außer Allele).
        let f: Vec<&str> = f.iter().enumerate().map(|(k, x)| if k > 0 && x == "-" { "" } else { x.as_str() }).collect();
        out.push(f.join("|"));
    }
    if !any {
        let mut f = vec![String::new(); 27];
        f[0] = allele;
        f[1] = "intergenic_variant".into();
        f[2] = "MODIFIER".into();
        f[17] = allele_num.to_string();
        f[21] = class.to_string();
        f[22] = esc(&g);
        out.push(f.join("|"));
    }
}

/// Entfernt ein altes INFO/CSQ aus einer Zeile, die keine neue Annotation bekommt
/// (sonst passte es nicht mehr zum neuen CSQ-Kopf). Mit `ANNO_CSQ_ERSETZEN=0` unverändert.
fn ohne_csq(line: &str) -> String {
    if !schalter_csq_ersetzen() || !line.contains("CSQ=") {
        return line.to_string();
    }
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return line.to_string();
    }
    let rest: Vec<&str> = t[7].split(';').filter(|x| !x.starts_with("CSQ=")).collect();
    let info = if rest.is_empty() { ".".to_string() } else { rest.join(";") };
    let mut o: Vec<&str> = t.clone();
    o[7] = &info;
    o.join("\t")
}

/// Eine VCF-Datenzeile annotieren; liefert die Zeile mit CSQ im INFO-Feld.
fn annotate_line(ch: &Chrom, line: &str, regeln: Regeln, z: &mut Zaehler) -> String {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return line.to_string();
    }
    let pos: i64 = match t[1].parse() {
        Ok(p) => p,
        Err(_) => return ohne_csq(line),
    };
    let r = t[3].to_ascii_uppercase();
    let mut csq = Vec::new();
    for (i, alt) in t[4].split(',').enumerate() {
        let a = alt.to_ascii_uppercase();
        if !r.bytes().all(|c| b"ACGTN".contains(&c)) || !a.bytes().all(|c| b"ACGTN".contains(&c)) || a.is_empty() {
            // Symbolische Allele (<DEL>, *, .) sind (noch) nicht Teil der Annotation.
            z.uebersprungen += 1;
            continue;
        }
        z.allele += 1;
        let mut v = Var::from_vcf(pos, r.as_bytes(), a.as_bytes());
        v.minimise();
        annotate_allele(ch, &v, i + 1, regeln, &mut csq);
    }
    z.eintraege += csq.len() as u64;
    if csq.is_empty() {
        return ohne_csq(line);
    }
    // Eine vorhandene CSQ-Angabe wird ersetzt, nicht verdoppelt.
    let info = if !schalter_csq_ersetzen() {
        if t[7] == "." || t[7].is_empty() { format!("CSQ={}", csq.join(",")) } else { format!("{};CSQ={}", t[7], csq.join(",")) }
    } else {
        let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("CSQ=")).collect();
        if alt_info.is_empty() { format!("CSQ={}", csq.join(",")) } else { format!("{};CSQ={}", alt_info.join(";"), csq.join(",")) }
    };
    let mut o = String::with_capacity(line.len() + info.len());
    for (k, x) in t.iter().enumerate() {
        if k > 0 {
            o.push('\t');
        }
        o.push_str(if k == 7 { &info } else { x });
    }
    o
}

/// INFO-Felder aus dem gnomAD-Paket (Number=A, "." ohne Treffer).
const GNOMAD_FELDER: [(&str, &str, &str); 15] = [
    ("gnomAD_AC", "Integer", "Alternate allele count, gnomAD joint v4.1 (exomes + genomes)"),
    ("gnomAD_AN", "Integer", "Total number of alleles, gnomAD joint v4.1"),
    ("gnomAD_AF", "Float", "Alternate allele frequency AC/AN, gnomAD joint v4.1"),
    ("gnomAD_nhomalt", "Integer", "Number of homozygous individuals, gnomAD joint v4.1"),
    ("gnomAD_FAF95", "Float", "Filtering allele frequency (95% CI), fafmax_faf95_max_joint, gnomAD joint v4.1"),
    ("gnomAD_grpmax", "String", "Genetic ancestry group with the highest AF, gnomAD joint v4.1"),
    ("gnomAD_FILTER", "String", "FILTER of gnomAD joint v4.1 (PASS, EXOMES_FILTERED, GENOMES_FILTERED, BOTH_FILTERED)"),
    ("gnomAD_AF_afr", "Float", "AF African/African American, gnomAD joint v4.1"),
    ("gnomAD_AF_amr", "Float", "AF Admixed American, gnomAD joint v4.1"),
    ("gnomAD_AF_asj", "Float", "AF Ashkenazi Jewish, gnomAD joint v4.1"),
    ("gnomAD_AF_eas", "Float", "AF East Asian, gnomAD joint v4.1"),
    ("gnomAD_AF_fin", "Float", "AF Finnish, gnomAD joint v4.1"),
    ("gnomAD_AF_mid", "Float", "AF Middle Eastern, gnomAD joint v4.1"),
    ("gnomAD_AF_nfe", "Float", "AF Non-Finnish European, gnomAD joint v4.1"),
    ("gnomAD_AF_sas", "Float", "AF South Asian, gnomAD joint v4.1"),
];

fn gnomad_header() -> Vec<String> {
    GNOMAD_FELDER
        .iter()
        .map(|(id, t, d)| format!("INFO=<ID={id},Number=A,Type={t},Description=\"{d}. Missing (.) if not in gnomAD with AC>0.\">"))
        .collect()
}

/// AF wie gnomAD mit sechs gültigen Stellen; 0 bei AC 0.
fn af_text(ac: u64, an: u64) -> String {
    if ac == 0 {
        "0".into()
    } else if an == 0 {
        ".".into()
    } else {
        crate::paket::fmt6(ac as f64 / an as f64)
    }
}

/// Werte der gnomAD-Felder für einen Eintrag, Reihenfolge wie GNOMAD_FELDER.
fn gnomad_werte(e: &crate::paket::Eintrag) -> [String; 15] {
    let mut v: [String; 15] = Default::default();
    v[0] = e.ac.to_string();
    v[1] = e.an.to_string();
    v[2] = af_text(e.ac, e.an);
    v[3] = e.nhomalt.to_string();
    v[4] = e.faf_text();
    v[5] = e.grpmax_text().to_string();
    v[6] = e.filter.split('|').next().unwrap_or(".").to_string();
    for g in 0..8 {
        v[7 + g] = af_text(e.gac[g], e.gan[g]);
    }
    v
}

/// ClinVar-Felder: Ausgabename, Schlüssel in ClinVar-INFO ("" = Spalte ID).
const CLINVAR_FELDER: [(&str, &str, &str); 9] = [
    ("ClinVar_ID", "", "ClinVar Variation ID"),
    ("ClinVar_CLNSIG", "CLNSIG", "ClinVar germline classification (CLNSIG)"),
    ("ClinVar_CLNREVSTAT", "CLNREVSTAT", "ClinVar review status (CLNREVSTAT)"),
    ("ClinVar_CLNDN", "CLNDN", "ClinVar disease name (CLNDN)"),
    ("ClinVar_CLNSIGCONF", "CLNSIGCONF", "ClinVar conflicting classifications (CLNSIGCONF)"),
    ("ClinVar_ONC", "ONC", "ClinVar oncogenicity classification (ONC)"),
    ("ClinVar_ONCREVSTAT", "ONCREVSTAT", "ClinVar oncogenicity review status (ONCREVSTAT)"),
    ("ClinVar_SCI", "SCI", "ClinVar somatic clinical impact (SCI)"),
    ("ClinVar_SCIREVSTAT", "SCIREVSTAT", "ClinVar somatic clinical impact review status (SCIREVSTAT)"),
];

fn clinvar_header() -> Vec<String> {
    CLINVAR_FELDER
        .iter()
        .map(|(id, _, d)| format!("INFO=<ID={id},Number=A,Type=String,Description=\"{d}, value as in the ClinVar VCF with ',' written as %2C; several ClinVar records for one allele joined by '&'. Missing (.) if not in ClinVar.\">"))
        .collect()
}

/// Hängt die ClinVar-Felder an eine Zeile; alte ClinVar_-Felder fallen weg.
fn clinvar_anhaengen(tb: &mut impl crate::tabelle::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let alts: Vec<&str> = t[4].split(',').collect();
    let mut spalten: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); CLINVAR_FELDER.len()];
    let mut treffer = false;
    for alt in &alts {
        let a = alt.to_ascii_uppercase();
        let zs = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            tb.suche(t[0], p, &rr, &aa)?
        } else {
            Vec::new()
        };
        if zs.is_empty() {
            spalten.iter_mut().for_each(|s| s.push(".".into()));
            continue;
        }
        treffer = true;
        z.clinvar_treffer += 1;
        for (k, (_, key, _)) in CLINVAR_FELDER.iter().enumerate() {
            let werte: Vec<String> = zs
                .iter()
                .map(|zl| {
                    let v: &[u8] = if key.is_empty() {
                        &zl.felder[0]
                    } else {
                        zl.felder[1].split(|&c| c == b';').find_map(|kv| kv.strip_prefix(key.as_bytes()).and_then(|x| x.strip_prefix(b"="))).unwrap_or(b".")
                    };
                    String::from_utf8_lossy(v).replace(',', "%2C")
                })
                .collect();
            spalten[k].push(if werte.iter().all(|w| w == ".") { ".".into() } else { werte.join("&") });
        }
    }
    let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("ClinVar_")).collect();
    let mut info = alt_info.join(";");
    if treffer {
        for (k, (id, _, _)) in CLINVAR_FELDER.iter().enumerate() {
            if spalten[k].iter().all(|w| w == ".") {
                continue;
            }
            if !info.is_empty() {
                info.push(';');
            }
            info.push_str(id);
            info.push('=');
            info.push_str(&spalten[k].join(","));
        }
    }
    if info.is_empty() {
        info.push('.');
    }
    let mut o: Vec<&str> = t.clone();
    o[7] = &info;
    Ok(o.join("\t"))
}

const RSID_HEADER: &str = "INFO=<ID=dbSNP,Number=A,Type=String,Description=\"dbSNP rsID of the allele (REF/ALT trimmed as in gnomAD); several joined by '&'. Missing (.) if not in dbSNP. An empty ID column is filled with these rsIDs.\">";

/// Schreibt INFO/dbSNP je ALT und füllt eine leere ID-Spalte; altes dbSNP= fällt weg.
fn rsid_anhaengen(tb: &mut impl crate::tabelle::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let mut je: Vec<String> = Vec::new();
    let mut alle: Vec<String> = Vec::new();
    for alt in t[4].split(',') {
        let a = alt.to_ascii_uppercase();
        let zs = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            tb.suche(t[0], p, &rr, &aa)?
        } else {
            Vec::new()
        };
        let mut ids: Vec<String> = Vec::new();
        for zl in &zs {
            for x in zl.felder[0].split(|&c| c == b';') {
                let id = format!("rs{}", String::from_utf8_lossy(x));
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        if !ids.is_empty() {
            z.rsid_treffer += 1;
        }
        for id in &ids {
            if !alle.contains(id) {
                alle.push(id.clone());
            }
        }
        je.push(if ids.is_empty() { ".".into() } else { ids.join("&") });
    }
    let mut info: Vec<String> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("dbSNP=")).map(|x| x.to_string()).collect();
    if !alle.is_empty() {
        info.push(format!("dbSNP={}", je.join(",")));
    }
    let info = if info.is_empty() { ".".to_string() } else { info.join(";") };
    let id = if t[2] == "." && !alle.is_empty() { alle.join(";") } else { t[2].to_string() };
    let mut o: Vec<&str> = t.clone();
    o[2] = &id;
    o[7] = &info;
    Ok(o.join("\t"))
}

/// Hängt die gnomAD-Felder an eine (schon annotierte) Zeile; alte gnomAD_-Felder fallen weg.
fn gnomad_anhaengen(pk: &mut impl crate::paket::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let alts: Vec<&str> = t[4].split(',').collect();
    let mut spalten: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); GNOMAD_FELDER.len()];
    let mut treffer = false;
    for alt in &alts {
        let a = alt.to_ascii_uppercase();
        let gefunden = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            pk.suche(t[0], p, &rr, &aa)?
        } else {
            None
        };
        match gefunden {
            Some(e) => {
                treffer = true;
                z.gnomad_treffer += 1;
                for (k, w) in gnomad_werte(&e).into_iter().enumerate() {
                    spalten[k].push(w);
                }
            }
            None => spalten.iter_mut().for_each(|s| s.push(".".into())),
        }
    }
    let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("gnomAD_")).collect();
    let mut info = alt_info.join(";");
    if treffer {
        for (k, (id, _, _)) in GNOMAD_FELDER.iter().enumerate() {
            if !info.is_empty() {
                info.push(';');
            }
            info.push_str(id);
            info.push('=');
            info.push_str(&spalten[k].join(","));
        }
    }
    if info.is_empty() {
        info.push('.');
    }
    if info == t[7] {
        return Ok(line);
    }
    let mut o = String::with_capacity(line.len() + info.len());
    for (k, x) in t.iter().enumerate() {
        if k > 0 {
            o.push('\t');
        }
        o.push_str(if k == 7 { &info } else { x });
    }
    Ok(o)
}

fn pos_von(l: &str) -> i64 {
    l.split('\t').nth(1).and_then(|x| x.parse().ok()).unwrap_or(0)
}

fn open_reader(p: &str) -> std::io::Result<Box<dyn BufRead>> {
    let f = File::open(p)?;
    Ok(if p.ends_with(".gz") || p.ends_with(".bgz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// Zeilen eines Blocks parallel annotieren, Reihenfolge bleibt erhalten.
fn run_block(ch: &Chrom, lines: &[String], regeln: Regeln, threads: usize, z: &mut Zaehler) -> Vec<String> {
    let n = threads.max(1);
    if n == 1 || lines.len() < 64 {
        return lines.iter().map(|l| annotate_line(ch, l, regeln, z)).collect();
    }
    let chunk = lines.len().div_ceil(n);
    let parts: Vec<(Vec<String>, Zaehler)> = std::thread::scope(|s| {
        let hs: Vec<_> = lines
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    let mut zz = Zaehler::default();
                    let v: Vec<String> = c.iter().map(|l| annotate_line(ch, l, regeln, &mut zz)).collect();
                    (v, zz)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("Thread")).collect()
    });
    let mut out = Vec::with_capacity(lines.len());
    for (v, zz) in parts {
        z.allele += zz.allele;
        z.uebersprungen += zz.uebersprungen;
        z.eintraege += zz.eintraege;
        out.extend(v);
    }
    out
}

/// Schalter `ANNO_CSQ_ERSETZEN=0`: vorhandenes INFO/CSQ bleibt stehen (doppelter Schlüssel wie bis 0.1.0).
fn schalter_csq_ersetzen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_CSQ_ERSETZEN").map(|v| v != "0").unwrap_or(true))
}

/// Schalter `ANNO_GCIO=0`: Ein- und Ausgabe nur als VCF-Text/gzip wie bis 0.1.0.
fn schalter_gcio() -> bool {
    std::env::var("ANNO_GCIO").map(|v| v != "0").unwrap_or(true)
}

fn csq_header(o: &Optionen) -> String {
    format!(
        "INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from anno-wgs {} (rules VEP {}). Format: {}\">",
        env!("CARGO_PKG_VERSION"),
        if o.regeln == Regeln::V105 { "105" } else { "116" },
        CSQ_FIELDS
    )
}

/// Ausgabeformat nach Dateiendung: .bcf, .vcf.gz/.bgz, sonst VCF-Text.
fn out_fmt(p: &str) -> gc_io::vcf::OutFmt {
    use gc_io::vcf::OutFmt;
    if p.ends_with(".bcf") {
        OutFmt::B
    } else if p.ends_with(".gz") || p.ends_with(".bgz") {
        OutFmt::Z
    } else {
        OutFmt::V
    }
}

pub fn run(o: &Optionen) -> std::io::Result<Zaehler> {
    if !schalter_gcio() {
        return run_text(o);
    }
    let mut fa = Fasta::open(Path::new(&o.fasta))?;
    let mut raw: HashMap<String, Vec<RawTxPub>> = HashMap::new();
    for r in read_gtf(Path::new(&o.gtf), &[])? {
        raw.entry(r.chrom().to_string()).or_default().push(r);
    }
    // VCF, VCF.gz und BCF; Datensätze kommen als VCF-Textzeilen.
    let mut rdr = gc_io::vcf::Reader::open(&o.input, o.threads.clamp(1, 4))?;
    let mut header = rdr.header.clone();
    if schalter_csq_ersetzen() {
        header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("CSQ")));
    }
    header.push_meta(&csq_header(o))?;
    let haplo = crate::haplo::schalter() && !header.samples.is_empty();
    if haplo {
        header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("HCSQ")));
        header.push_meta(&format!(
            "INFO=<ID=HCSQ,Number=.,Type=String,Description=\"Combined effect of SNVs in the same codon on the same haplotype (per sample; homozygous or same phase). Format: {}\">",
            crate::haplo::HCSQ_FIELDS
        ))?;
    }
    let mut pk = match &o.gnomad {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id().is_some_and(|i| i.starts_with("gnomAD_"))));
            for h in gnomad_header() {
                header.push_meta(&h)?;
            }
            Some(crate::paket::Paket::open(p)?)
        }
        None => None,
    };
    let mut tb = match &o.clinvar {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id().is_some_and(|i| i.starts_with("ClinVar_"))));
            for h in clinvar_header() {
                header.push_meta(&h)?;
            }
            Some(crate::tabelle::Tabelle::open(p)?)
        }
        None => None,
    };
    let mut rs = match &o.rsid {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("dbSNP")));
            header.push_meta(RSID_HEADER)?;
            Some(crate::tabelle::Tabelle::open(p)?)
        }
        None => None,
    };
    let mut w = if o.output == "-" {
        gc_io::vcf::Writer::new(Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout())), header, gc_io::vcf::OutFmt::V, 1, 6)?
    } else {
        gc_io::vcf::Writer::create(&o.output, header, out_fmt(&o.output), o.threads.clamp(1, 4))?
    };
    if schalter_pipeline() {
        return pipeline(o, rdr, w, fa, raw, haplo, pk.as_ref(), tb.as_ref(), rs.as_ref());
    }
    let mut z = Zaehler::default();
    let mut cur: Option<Chrom> = None;
    let mut block: Vec<String> = Vec::new();
    const BLOCK: usize = 20_000;
    let mut flush = |cur: &Option<Chrom>, block: &mut Vec<String>, w: &mut gc_io::vcf::Writer, z: &mut Zaehler| -> std::io::Result<()> {
        if block.is_empty() {
            return Ok(());
        }
        let zeilen = match cur {
            Some(ch) => {
                let mut v = run_block(ch, block, o.regeln, o.threads, z);
                if haplo {
                    z.hcsq += crate::haplo::anhaengen(&ch.idx, &mut v);
                }
                v
            }
            None => block.iter().map(|l| ohne_csq(l)).collect(),
        };
        // In Stücken: die gleichzeitig entpackten gnomAD-Blöcke brauchen viel
        // Speicher (rund 10 MB je Block), 2.000 Zeilen berühren meist wenige.
        let mut zeilen = zeilen.into_iter().peekable();
        while zeilen.peek().is_some() {
            let stueck: Vec<String> = zeilen.by_ref().take(2000).collect();
            if crate::paket::vorladen_an() && (pk.is_some() || tb.is_some() || rs.is_some()) {
                let mut st: Vec<(&str, u32)> = Vec::new();
                for l in &stueck {
                    let t: Vec<&str> = l.splitn(6, '\t').collect();
                    let (Some(c), Some(Ok(pos)), Some(r), Some(alts)) = (t.first(), t.get(1).map(|p| p.parse::<u32>()), t.get(3), t.get(4)) else { continue };
                    for a in alts.split(',') {
                        st.push((c, crate::paket::minimal(pos, r.as_bytes(), a.as_bytes()).0));
                    }
                }
                if let Some(pk) = pk.as_mut() {
                    pk.vorladen(&st, o.threads)?;
                }
                if let Some(tb) = tb.as_mut() {
                    tb.vorladen(&st, o.threads)?;
                }
                if let Some(rs) = rs.as_mut() {
                    rs.vorladen(&st, o.threads)?;
                }
            }
            for l in stueck {
                let l = match pk.as_mut() {
                    Some(pk) => gnomad_anhaengen(pk, l, z)?,
                    None => l,
                };
                let l = match tb.as_mut() {
                    Some(tb) => clinvar_anhaengen(tb, l, z)?,
                    None => l,
                };
                let l = match rs.as_mut() {
                    Some(rs) => rsid_anhaengen(rs, l, z)?,
                    None => l,
                };
                w.write_line(l.as_bytes())?;
            }
        }
        block.clear();
        Ok(())
    };
    let mut buf = Vec::new();
    while rdr.read_line(&mut buf)? {
        let line = String::from_utf8_lossy(&buf).into_owned();
        z.zeilen += 1;
        let c = line.split('\t').next().unwrap_or("").to_string();
        if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
            flush(&cur, &mut block, &mut w, &mut z)?;
            cur = None;
            if fa.has(&c) {
                fa.keep_only(&c);
                let seq = fa.chrom(&c)?.to_vec();
                let txs = raw.get(&c).cloned().unwrap_or_default().into_iter().map(|r| r.build(&seq)).collect();
                cur = Some(Chrom { name: c, seq, idx: Index::new(txs) });
            }
        }
        // Ein Block endet nicht innerhalb eines Codons (HCSQ braucht beide Partner):
        // geleert wird erst vor einer Zeile, die mehr als 2 Basen hinter der letzten liegt.
        if block.len() >= BLOCK && (!haplo || pos_von(&line) > block.last().map(|l| pos_von(l)).unwrap_or(0) + 2) {
            flush(&cur, &mut block, &mut w, &mut z)?;
        }
        block.push(line);
    }
    flush(&cur, &mut block, &mut w, &mut z)?;
    w.finish()?;
    Ok(z)
}

/// Schalter `ANNO_PIPELINE=0`: Blöcke nacheinander wie bisher (CSQ auf allen
/// Threads, dann Pakete). Sonst arbeiten die Threads an ganzen Blöcken
/// gleichzeitig (CSQ, HCSQ und Pakete), während das Hauptprogramm liest und
/// ein eigener Thread in Eingabereihenfolge schreibt. Die Ausgabe ist gleich.
fn schalter_pipeline() -> bool {
    std::env::var("ANNO_PIPELINE").map(|v| v != "0").unwrap_or(true)
}

impl Zaehler {
    fn dazu(&mut self, o: &Zaehler) {
        self.zeilen += o.zeilen;
        self.allele += o.allele;
        self.uebersprungen += o.uebersprungen;
        self.eintraege += o.eintraege;
        self.gnomad_treffer += o.gnomad_treffer;
        self.clinvar_treffer += o.clinvar_treffer;
        self.rsid_treffer += o.rsid_treffer;
        self.hcsq += o.hcsq;
    }
}

/// Ein Block vollständig: CSQ, HCSQ, dann gnomAD, ClinVar, rsIDs je Zeile.
#[allow(clippy::too_many_arguments)]
fn block_fertig(
    ch: Option<&Chrom>,
    block: &[String],
    o: &Optionen,
    haplo: bool,
    pk: Option<&crate::paket::Paket>,
    tb: Option<&crate::tabelle::Tabelle>,
    rs: Option<&crate::tabelle::Tabelle>,
) -> std::io::Result<(Vec<String>, Zaehler)> {
    let mut z = Zaehler::default();
    let zeilen = match ch {
        Some(ch) => {
            let mut v = run_block(ch, block, o.regeln, 1, &mut z);
            if haplo {
                z.hcsq += crate::haplo::anhaengen(&ch.idx, &mut v);
            }
            v
        }
        None => block.iter().map(|l| ohne_csq(l)).collect(),
    };
    if pk.is_none() && tb.is_none() && rs.is_none() {
        return Ok((zeilen, z));
    }
    let (mut gs, mut cs, mut rss) = {
        let mut st: Vec<(&str, u32)> = Vec::new();
        for l in &zeilen {
            let t: Vec<&str> = l.splitn(6, '\t').collect();
            let (Some(c), Some(Ok(pos)), Some(r), Some(alts)) = (t.first(), t.get(1).map(|p| p.parse::<u32>()), t.get(3), t.get(4)) else { continue };
            for a in alts.split(',') {
                st.push((c, crate::paket::minimal(pos, r.as_bytes(), a.as_bytes()).0));
            }
        }
        (pk.map(|p| p.sicht(&st)).transpose()?, tb.map(|t| t.sicht(&st)).transpose()?, rs.map(|t| t.sicht(&st)).transpose()?)
    };
    let mut out = Vec::with_capacity(zeilen.len());
    for l in zeilen {
        let l = match gs.as_mut() {
            Some(g) => gnomad_anhaengen(g, l, &mut z)?,
            None => l,
        };
        let l = match cs.as_mut() {
            Some(c) => clinvar_anhaengen(c, l, &mut z)?,
            None => l,
        };
        let l = match rss.as_mut() {
            Some(r) => rsid_anhaengen(r, l, &mut z)?,
            None => l,
        };
        out.push(l);
    }
    Ok((out, z))
}

type Auftrag = (u64, Option<std::sync::Arc<Chrom>>, Vec<String>);
type Ergebnis = (u64, std::io::Result<(Vec<String>, Zaehler)>);

#[allow(clippy::too_many_arguments)]
fn pipeline(
    o: &Optionen,
    mut rdr: gc_io::vcf::Reader,
    mut w: gc_io::vcf::Writer,
    mut fa: Fasta,
    raw: HashMap<String, Vec<RawTxPub>>,
    haplo: bool,
    pk: Option<&crate::paket::Paket>,
    tb: Option<&crate::tabelle::Tabelle>,
    rs: Option<&crate::tabelle::Tabelle>,
) -> std::io::Result<Zaehler> {
    use std::sync::{mpsc, Arc, Mutex};
    const BLOCK: usize = 20_000;
    let n = o.threads.max(1);
    let (tx_in, rx_in) = mpsc::sync_channel::<Auftrag>(n * 2);
    let rx_in = Arc::new(Mutex::new(rx_in));
    let (tx_out, rx_out) = mpsc::sync_channel::<Ergebnis>(n * 2);
    std::thread::scope(|sc| -> std::io::Result<Zaehler> {
        for _ in 0..n {
            let (rx_in, tx_out) = (Arc::clone(&rx_in), tx_out.clone());
            sc.spawn(move || loop {
                let auftrag = rx_in.lock().unwrap().recv();
                let Ok((k, ch, block)) = auftrag else { break };
                if tx_out.send((k, block_fertig(ch.as_deref(), &block, o, haplo, pk, tb, rs))).is_err() {
                    break;
                }
            });
        }
        drop(tx_out);
        drop(rx_in);
        let schreiber = sc.spawn(move || -> std::io::Result<Zaehler> {
            let mut warte: std::collections::BTreeMap<u64, std::io::Result<(Vec<String>, Zaehler)>> = Default::default();
            let (mut naechster, mut z) = (0u64, Zaehler::default());
            for (k, r) in rx_out {
                warte.insert(k, r);
                while let Some(r) = warte.remove(&naechster) {
                    let (v, zz) = r?;
                    for l in v {
                        w.write_line(l.as_bytes())?;
                    }
                    z.dazu(&zz);
                    naechster += 1;
                }
            }
            w.finish()?;
            Ok(z)
        });
        let mut z = Zaehler::default();
        let mut cur: Option<Arc<Chrom>> = None;
        let mut block: Vec<String> = Vec::new();
        let mut k = 0u64;
        let mut buf = Vec::new();
        let mut gesendet = true;
        let mut senden = |cur: &Option<Arc<Chrom>>, block: &mut Vec<String>| {
            if !block.is_empty() {
                gesendet &= tx_in.send((k, cur.clone(), std::mem::take(block))).is_ok();
                k += 1;
            }
        };
        while rdr.read_line(&mut buf)? {
            let line = String::from_utf8_lossy(&buf).into_owned();
            z.zeilen += 1;
            let c = line.split('\t').next().unwrap_or("").to_string();
            if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
                senden(&cur, &mut block);
                cur = None;
                if fa.has(&c) {
                    fa.keep_only(&c);
                    let seq = fa.chrom(&c)?.to_vec();
                    let txs = raw.get(&c).cloned().unwrap_or_default().into_iter().map(|r| r.build(&seq)).collect();
                    cur = Some(Arc::new(Chrom { name: c, seq, idx: Index::new(txs) }));
                }
            }
            // Blockgrenzen wie ohne Pipeline (HCSQ braucht beide Partner im Block).
            if block.len() >= BLOCK && (!haplo || pos_von(&line) > block.last().map(|l| pos_von(l)).unwrap_or(0) + 2) {
                senden(&cur, &mut block);
            }
            block.push(line);
        }
        senden(&cur, &mut block);
        drop(senden);
        drop(tx_in);
        let zz = schreiber.join().unwrap()?;
        if !gesendet {
            return Err(std::io::Error::other("Pipeline abgebrochen"));
        }
        z.dazu(&zz);
        Ok(z)
    })
}

fn run_text(o: &Optionen) -> std::io::Result<Zaehler> {
    if o.gnomad.is_some() || o.clinvar.is_some() || o.rsid.is_some() {
        return Err(std::io::Error::other("--gnomad, --clinvar und --rsid brauchen die Ein- und Ausgabe über gc-io (ANNO_GCIO=0 ist gesetzt)"));
    }
    let mut fa = Fasta::open(Path::new(&o.fasta))?;
    // Alle Transkripte einmal lesen, je Chromosom erst bei Bedarf bauen.
    let mut raw: HashMap<String, Vec<RawTxPub>> = HashMap::new();
    for r in read_gtf(Path::new(&o.gtf), &[])? {
        raw.entry(r.chrom().to_string()).or_default().push(r);
    }
    let rdr = open_reader(&o.input)?;
    let mut w: Box<dyn Write> = if o.output == "-" {
        Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout()))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, File::create(&o.output)?))
    };
    let mut z = Zaehler::default();
    let mut cur: Option<Chrom> = None;
    let mut block: Vec<String> = Vec::new();
    const BLOCK: usize = 20_000;
    let flush = |cur: &Option<Chrom>, block: &mut Vec<String>, w: &mut Box<dyn Write>, z: &mut Zaehler| -> std::io::Result<()> {
        if block.is_empty() {
            return Ok(());
        }
        match cur {
            Some(ch) => {
                for l in run_block(ch, block, o.regeln, o.threads, z) {
                    w.write_all(l.as_bytes())?;
                    w.write_all(b"\n")?;
                }
            }
            None => {
                for l in block.iter() {
                    w.write_all(ohne_csq(l).as_bytes())?;
                    w.write_all(b"\n")?;
                }
            }
        }
        block.clear();
        Ok(())
    };
    for line in rdr.lines() {
        let line = line?;
        if line.starts_with("##") {
            if schalter_csq_ersetzen() && line.starts_with("##INFO=<ID=CSQ,") {
                continue;
            }
            writeln!(w, "{line}")?;
            continue;
        }
        if line.starts_with('#') {
            writeln!(
                w,
                "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from anno-wgs {} (rules VEP {}). Format: {}\">",
                env!("CARGO_PKG_VERSION"),
                if o.regeln == Regeln::V105 { "105" } else { "116" },
                CSQ_FIELDS
            )?;
            writeln!(w, "{line}")?;
            continue;
        }
        z.zeilen += 1;
        let c = line.split('\t').next().unwrap_or("").to_string();
        if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
            flush(&cur, &mut block, &mut w, &mut z)?;
            cur = None;
            if fa.has(&c) {
                fa.keep_only(&c);
                let seq = fa.chrom(&c)?.to_vec();
                let txs = raw.get(&c).cloned().unwrap_or_default().into_iter().map(|r| r.build(&seq)).collect();
                cur = Some(Chrom { name: c, seq, idx: Index::new(txs) });
            }
        }
        block.push(line);
        if block.len() >= BLOCK {
            flush(&cur, &mut block, &mut w, &mut z)?;
        }
    }
    flush(&cur, &mut block, &mut w, &mut z)?;
    w.flush()?;
    Ok(z)
}

#[cfg(test)]
mod tests {
    use super::ohne_csq;

    #[test]
    fn altes_csq_faellt_weg() {
        assert_eq!(ohne_csq("chr1\t5\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;CSQ=x|y"), "chr1\t5\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL");
        assert_eq!(ohne_csq("chr1\t5\t.\tA\t*\t.\tPASS\tCSQ=x|y\tGT\t0/1"), "chr1\t5\t.\tA\t*\t.\tPASS\t.\tGT\t0/1");
        assert_eq!(ohne_csq("chr1\t5\t.\tA\tC\t.\tPASS\tDP=3"), "chr1\t5\t.\tA\tC\t.\tPASS\tDP=3");
    }
}
