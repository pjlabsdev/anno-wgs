//! rsID-Tabelle: annotate --rsid füllt INFO/dbSNP je ALT und eine leere ID-Spalte.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::tabelle::{Schreiber, Tabelle, Zeile};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{Read, Write};

const CHR21_LEN: usize = 46_709_983;

fn referenz(dir: &std::path::Path) -> (String, Vec<u8>) {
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
    (fa.to_string_lossy().into_owned(), seq)
}

#[test]
fn rsid_annotieren() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-rsid-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (fa, seq) = referenz(&dir);
    let p = 44_300_100u32;
    let b = |q: u32| seq[q as usize - 1];
    let andere = |x: u8| *b"ACGT".iter().find(|&&y| y != x).unwrap();
    let (r1, r2) = (b(p), b(p + 10));
    let (a1, a2) = (andere(r1), andere(r2));
    let a1b = *b"ACGT".iter().find(|&&y| y != r1 && y != a1).unwrap();
    // Tabelle: p REF>a1 rs11, p REF>a1b rs12;rs13 (zwei IDs), p+10 Deletion rs20.
    let tab = dir.join("r.awt");
    let mut s = Schreiber::new(File::create(&tab).unwrap(), &["RS"]).unwrap();
    s.add("chr21", Zeile { pos: p, r#ref: vec![r1], alt: vec![a1], felder: vec![b"11".to_vec()] }).unwrap();
    s.add("chr21", Zeile { pos: p, r#ref: vec![r1], alt: vec![a1b], felder: vec![b"12;13".to_vec()] }).unwrap();
    s.add("chr21", Zeile { pos: p + 10, r#ref: vec![r2, b(p + 11)], alt: vec![r2], felder: vec![b"20".to_vec()] }).unwrap();
    s.finish().unwrap();
    assert_eq!(Tabelle::open(tab.to_str().unwrap()).unwrap().felder, ["RS"]);
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    let c = |x: u8| x as char;
    writeln!(f, "chr21\t{p}\t.\t{}\t{},{}\t.\tPASS\tdbSNP=alt", c(r1), c(a1), c(a1b)).unwrap();
    writeln!(f, "chr21\t{p}\teigen\t{}\t{}\t.\tPASS\t.", c(r1), c(a1b)).unwrap();
    // Deletion mit nicht gekürzter Darstellung (gemeinsame letzte Base).
    writeln!(f, "chr21\t{}\t.\t{}{}{}\t{}{}\t.\tPASS\t.", p + 10, c(r2), c(b(p + 11)), c(b(p + 12)), c(r2), c(b(p + 12))).unwrap();
    writeln!(f, "chr21\t{}\t.\t{}\t{}\t.\tPASS\t.", p + 10, c(r2), c(a2)).unwrap();
    drop(f);
    let out = dir.join("aus.vcf").to_string_lossy().into_owned();
    let o = Optionen {
        gtf: "tests/data/gencode39_ausschnitt.gtf.gz".into(),
        fasta: fa,
        input: vcf.to_string_lossy().into_owned(),
        output: out.clone(),
        regeln: Regeln::V116,
        threads: 2,
        gnomad: None,
        clinvar: None,
        rsid: Some(tab.to_string_lossy().into_owned()),
        kette: None,
    };
    let z = run(&o).unwrap();
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("##INFO=<ID=dbSNP,Number=A,Type=String"));
    let zeilen: Vec<Vec<String>> = text.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').map(|x| x.to_string()).collect()).collect();
    let info = |z: &Vec<String>| z[7].split(';').find_map(|kv| kv.strip_prefix("dbSNP=")).map(|x| x.to_string());
    assert_eq!(zeilen[0][2], "rs11;rs12;rs13");
    assert_eq!(info(&zeilen[0]).unwrap(), "rs11,rs12&rs13");
    assert_eq!(zeilen[1][2], "eigen");
    assert_eq!(info(&zeilen[1]).unwrap(), "rs12&rs13");
    assert_eq!(zeilen[2][2], "rs20");
    assert_eq!(zeilen[3][2], ".");
    assert_eq!(info(&zeilen[3]), None);
    assert!(!zeilen[3][7].contains("dbSNP"));
    assert_eq!(z.rsid_treffer, 4);
    let _ = std::fs::remove_dir_all(&dir);
}
