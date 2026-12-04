//! Regression gegen echte VEP-105-Ausgaben (gnomAD 4.1) auf einem freien
//! Ausschnitt von chr21 (tests/data, erzeugt mit validation/skripte/testdaten.py).

use anno_wgs::csq::{Ctx, Regeln, Var};
use anno_wgs::tx::read_gtf;
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

const CHR21_LEN: usize = 46_709_983;

fn chr21() -> Vec<u8> {
    let mut s = String::new();
    MultiGzDecoder::new(File::open("tests/data/chr21_44.2-44.5M.fa.gz").unwrap()).read_to_string(&mut s).unwrap();
    let mut lines = s.lines();
    let head = lines.next().unwrap();
    let start: usize = head.split(':').nth(1).unwrap().split('-').next().unwrap().parse().unwrap();
    let mut seq = vec![b'N'; CHR21_LEN];
    let mut p = start - 1;
    for l in lines {
        for b in l.bytes() {
            seq[p] = b.to_ascii_uppercase();
            p += 1;
        }
    }
    seq
}

/// gnomAD hat die Positionsfelder umgeschrieben (siehe anno-wgs-validate).
fn gnomad_pos(s: &str) -> String {
    if s == "-" || s.starts_with('?') {
        return String::new();
    }
    match s.split_once('-') {
        Some((a, "?")) => a.to_string(),
        _ => s.to_string(),
    }
}

#[test]
fn vep105_gnomad_ausschnitt() {
    let seq = chr21();
    let txs: Vec<_> = read_gtf(Path::new("tests/data/gencode39_ausschnitt.gtf.gz"), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    let by_id: HashMap<&str, usize> = txs.iter().enumerate().map(|(i, t)| (t.id.as_str(), i)).collect();
    let rdr = BufReader::new(MultiGzDecoder::new(File::open("tests/data/gnomad41_vep105_erwartet.tsv.gz").unwrap()));
    let (mut n, mut fehler) = (0, Vec::new());
    for l in rdr.lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.split('\t').collect();
        let f: Vec<&str> = t[4].split('|').collect();
        let tx = &txs[by_id[f[6]]];
        let mut v = Var::from_vcf(t[1].parse().unwrap(), t[2].as_bytes(), t[3].as_bytes());
        v.minimise();
        let mut c = Ctx::new(tx, &v, Regeln::V105);
        let o = c.output(Some(&seq));
        let s = |x: &Option<String>| x.clone().unwrap_or_default();
        let mut wir_cons: Vec<&str> = o.consequences.clone();
        wir_cons.sort();
        let mut vep_cons: Vec<&str> = f[1].split('&').collect();
        vep_cons.sort();
        let paare = [
            ("Consequence", wir_cons.join("&"), vep_cons.join("&")),
            ("EXON", s(&o.exon), f[8].to_string()),
            ("INTRON", s(&o.intron), f[9].to_string()),
            ("HGVSc", s(&o.hgvsc), f[10].to_string()),
            ("HGVSp", s(&o.hgvsp), f[11].to_string()),
            ("cDNA_position", gnomad_pos(&s(&o.cdna_pos)), f[12].to_string()),
            ("CDS_position", gnomad_pos(&s(&o.cds_pos)), f[13].to_string()),
            ("Protein_position", gnomad_pos(&s(&o.prot_pos)), f[14].to_string()),
            ("Amino_acids", s(&o.amino_acids), f[15].to_string()),
            ("Codons", s(&o.codons), f[16].to_string()),
            ("DISTANCE", o.distance.map(|d| d.to_string()).unwrap_or_default(), f[18].to_string()),
        ];
        for (name, wir, vep) in paare {
            if wir != vep {
                fehler.push(format!("{} {} {}>{} {}: VEP {:?}, anno-wgs {:?}", name, t[1], t[2], t[3], f[6], vep, wir));
            }
        }
        n += 1;
    }
    assert!(n > 800, "zu wenige Testpaare: {n}");
    assert!(fehler.is_empty(), "{} Abweichungen:\n{}", fehler.len(), fehler.join("\n"));
}

/// HGVSg gegen ClinVar (CLNHGVS), darunter Wiederholungen, dup, del, delins.
#[test]
fn hgvsg_clinvar_ausschnitt() {
    let seq = chr21();
    let rdr = BufReader::new(File::open("tests/data/clinvar_hgvsg.tsv").unwrap());
    let (mut n, mut fehler) = (0, Vec::new());
    for l in rdr.lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.split('\t').collect();
        let mut v = Var::from_vcf(t[1].parse().unwrap(), t[2].as_bytes(), t[3].as_bytes());
        v.minimise();
        let g = anno_wgs::hgvs::hgvsg(&seq, "NC_000021.9", &v).unwrap_or_default();
        if g != t[4] {
            fehler.push(format!("{} {}>{}: ClinVar {}, anno-wgs {}", t[1], t[2], t[3], t[4], g));
        }
        n += 1;
    }
    assert!(n >= 50, "zu wenige Testfälle: {n}");
    assert!(fehler.is_empty(), "{} Abweichungen:\n{}", fehler.len(), fehler.join("\n"));
}
