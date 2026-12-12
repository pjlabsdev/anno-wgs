//! `anno-wgs annotate` schreibt VCF, VCF.gz und BCF mit denselben Datensätzen
//! (gelesen über gc-io), Eingabe aus dem freien chr21-Ausschnitt.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use flate2::read::MultiGzDecoder;
use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};

const CHR21_LEN: usize = 46_709_983;

fn vorbereiten(dir: &std::path::Path) -> (String, String) {
    // Referenz: chr21 mit N außerhalb des Ausschnitts, eine Zeile, mit .fai.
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
    let fa = dir.join("ref.fa");
    let mut f = File::create(&fa).unwrap();
    f.write_all(b">chr21\n").unwrap();
    f.write_all(&seq).unwrap();
    f.write_all(b"\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), format!("chr21\t{CHR21_LEN}\t7\t{CHR21_LEN}\t{}\n", CHR21_LEN + 1)).unwrap();
    // Eingabe: alle Varianten des Sollwert-Ausschnitts, sortiert, ohne Doppelte.
    let mut v = BTreeSet::new();
    for l in BufReader::new(MultiGzDecoder::new(File::open("tests/data/gnomad41_vep105_erwartet.tsv.gz").unwrap())).lines() {
        let l = l.unwrap();
        if l.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = l.split('\t').collect();
        v.insert((t[1].parse::<u64>().unwrap(), t[2].to_string(), t[3].to_string()));
    }
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    for (p, r, a) in &v {
        writeln!(f, "chr21\t{p}\t.\t{r}\t{a}\t.\tPASS\t.").unwrap();
    }
    (fa.to_string_lossy().into_owned(), vcf.to_string_lossy().into_owned())
}

fn lesen(p: &str) -> Vec<Vec<u8>> {
    let mut r = gc_io::vcf::Reader::open(p, 1).unwrap();
    let mut out = Vec::new();
    let mut b = Vec::new();
    while r.read_line(&mut b).unwrap() {
        out.push(b.clone());
    }
    out
}

#[test]
fn vcf_vcfgz_bcf_gleich() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-fmt-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (fa, vcf) = vorbereiten(&dir);
    let mut ergebnisse = Vec::new();
    for name in ["aus.vcf", "aus.vcf.gz", "aus.bcf"] {
        let out = dir.join(name).to_string_lossy().into_owned();
        let o = Optionen { gtf: "tests/data/gencode39_ausschnitt.gtf.gz".into(), fasta: fa.clone(), input: vcf.clone(), output: out.clone(), regeln: Regeln::V116, threads: 2, gnomad: None, clinvar: None, rsid: None, kette: None };
        let z = run(&o).unwrap();
        assert!(z.allele > 300, "zu wenige Allele: {}", z.allele);
        ergebnisse.push(lesen(&out));
    }
    assert!(ergebnisse[0].iter().all(|l| l.windows(4).any(|w| w == b"CSQ=")));
    assert_eq!(ergebnisse[0], ergebnisse[1], "VCF.gz anders als VCF");
    assert_eq!(ergebnisse[0], ergebnisse[2], "BCF anders als VCF");
    // Nochmal annotieren: CSQ wird ersetzt, nicht verdoppelt.
    let zweimal = dir.join("zweimal.vcf").to_string_lossy().into_owned();
    let o = Optionen { gtf: "tests/data/gencode39_ausschnitt.gtf.gz".into(), fasta: fa.clone(), input: dir.join("aus.vcf").to_string_lossy().into_owned(), output: zweimal.clone(), regeln: Regeln::V116, threads: 2, gnomad: None, clinvar: None, rsid: None, kette: None };
    run(&o).unwrap();
    assert_eq!(std::fs::read(dir.join("aus.vcf")).unwrap(), std::fs::read(&zweimal).unwrap(), "zweites Annotieren ändert die Datei");
    let _ = std::fs::remove_dir_all(&dir);
}
