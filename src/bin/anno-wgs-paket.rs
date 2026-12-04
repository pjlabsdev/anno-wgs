//! Bausteine für das Datenpaket. Vorerst: gnomAD joint v4.1 auf die Felder
//! des Pakets kürzen (TSV), gelesen als VCF/VCF.gz/BCF über gc-io.
//!
//! anno-wgs-paket gnomad <joint.vcf.bgz|-> <aus.tsv>

use std::io::{BufWriter, Write};

/// Felder je Variante, Reihenfolge der Ausgabespalten nach CHROM POS REF ALT FILTER.
const FELDER: [&str; 23] = [
    "AC_joint", "AN_joint", "nhomalt_joint", "fafmax_faf95_max_joint", "grpmax_joint",
    "AC_joint_afr", "AN_joint_afr", "AC_joint_amr", "AN_joint_amr", "AC_joint_asj", "AN_joint_asj",
    "AC_joint_eas", "AN_joint_eas", "AC_joint_fin", "AN_joint_fin", "AC_joint_mid", "AN_joint_mid",
    "AC_joint_nfe", "AN_joint_nfe", "AC_joint_sas", "AN_joint_sas", "exomes_filters", "genomes_filters",
];

fn gnomad(inp: &str, out: &str) -> std::io::Result<u64> {
    let mut r = if inp == "-" {
        gc_io::vcf::Reader::new(std::io::stdin(), 3)?
    } else {
        gc_io::vcf::Reader::open(inp, 3)?
    };
    let mut w = BufWriter::with_capacity(1 << 22, std::fs::File::create(out)?);
    let mut line = Vec::new();
    let mut n = 0u64;
    while r.read_line(&mut line)? {
        let mut t = line.splitn(9, |&c| c == b'\t');
        let c: Vec<&[u8]> = (0..8).map(|_| t.next().unwrap_or(b".")).collect();
        let mut werte: [&[u8]; 23] = [b"."; 23];
        for kv in c[7].split(|&b| b == b';') {
            let (k, v) = match memchr(b'=', kv) {
                Some(i) => (&kv[..i], &kv[i + 1..]),
                None => (kv, &b"1"[..]),
            };
            if let Some(i) = FELDER.iter().position(|f| f.as_bytes() == k) {
                werte[i] = v;
            }
        }
        for (i, x) in [c[0], c[1], c[3], c[4], c[6]].iter().enumerate() {
            if i > 0 {
                w.write_all(b"\t")?;
            }
            w.write_all(x)?;
        }
        for x in &werte {
            w.write_all(b"\t")?;
            w.write_all(x)?;
        }
        w.write_all(b"\n")?;
        n += 1;
    }
    w.flush()?;
    Ok(n)
}

fn memchr(c: u8, s: &[u8]) -> Option<usize> {
    s.iter().position(|&b| b == c)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("gnomad") if a.len() == 4 => match gnomad(&a[2], &a[3]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} Varianten"),
            Err(e) => {
                eprintln!("anno-wgs-paket: Fehler: {e}");
                std::process::exit(1);
            }
        },
        _ => {
            eprintln!("Aufruf: anno-wgs-paket gnomad <joint.vcf.bgz|-> <aus.tsv>");
            std::process::exit(2);
        }
    }
}
