//! HCSQ: zwei SNVs im selben Codon auf demselben Haplotyp ergeben eine
//! gemeinsame Aminosäure; verschiedene Haplotypen oder unphasiert nicht.

use anno_wgs::haplo::anhaengen;
use anno_wgs::index::Index;
use anno_wgs::seq::{comp, CodonTable};
use anno_wgs::tx::{read_gtf, Seg, Tx};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::Read;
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

/// Genomposition der CDS-Base i (0-basiert, Phase 0).
fn genom(tx: &Tx, i: i64) -> i64 {
    (tx.start..=tx.end).find(|&g| matches!(tx.genomic2cds(g, g).as_slice(), [Seg::Coord(c, _)] if *c == i + 1)).unwrap()
}

fn zeile(pos: i64, r: u8, a: u8, gt: &str) -> String {
    format!("chr21\t{pos}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{gt}", r as char, a as char)
}

fn andere(b: u8) -> u8 {
    *b"ACGT".iter().find(|&&x| x != b).unwrap()
}

#[test]
fn codon_auf_einem_haplotyp() {
    let seq = chr21();
    let txs: Vec<Tx> = read_gtf(Path::new("tests/data/gencode39_ausschnitt.gtf.gz"), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    let tx = txs.iter().find(|t| t.translateable.len() > 90 && t.start_phase <= 0 && !t.translateable[57..60].contains(&b'N')).expect("kodierendes Transkript im Ausschnitt").clone();
    let idx = Index::new(vec![tx.clone()]);
    // Codon 20: erste und dritte Base ändern.
    let (g0, g2) = (genom(&tx, 57), genom(&tx, 59));
    let (lo, hi) = if g0 < g2 { (g0, g2) } else { (g2, g0) };
    let rb = |g: i64| seq[(g - 1) as usize];
    let (a_lo, a_hi) = (andere(rb(lo)), andere(rb(hi)));
    // Erwartet: Codon mit beiden Änderungen.
    let mut c = tx.translateable[57..60].to_vec();
    let base = |b: u8| if tx.strand < 0 { comp(b) } else { b };
    c[0] = base(if g0 == lo { a_lo } else { a_hi });
    c[2] = base(if g2 == lo { a_lo } else { a_hi });
    let tab = CodonTable(tx.table);
    let (ra, aa) = (tab.codon(&tx.translateable[57..60]), tab.codon(&c));
    let soll = if ra == aa { (ra as char).to_string() } else { format!("{}/{}", ra as char, aa as char) };

    // Homozygot: beide Haplotypen.
    let mut z = vec![zeile(lo, rb(lo), a_lo, "1/1"), zeile(hi, rb(hi), a_hi, "1/1")];
    assert_eq!(anhaengen(&idx, &mut z), 2);
    for l in &z {
        let h = l.split('\t').nth(7).unwrap().strip_prefix("HCSQ=").unwrap();
        let e: Vec<&str> = h.split(',').next().unwrap().split('|').collect();
        assert_eq!(e[0], tx.id_v());
        assert_eq!(e[1], "1");
        assert_eq!(e[3], format!("{lo}&{hi}"));
        assert_eq!(e[5], soll);
    }
    // Phasiert auf demselben Haplotyp (zweiter): eine Angabe.
    let mut z = vec![zeile(lo, rb(lo), a_lo, "0|1"), zeile(hi, rb(hi), a_hi, "0|1")];
    assert_eq!(anhaengen(&idx, &mut z), 1);
    assert!(z[0].contains(&format!("{}|1|2|", tx.id_v())));
    // Verschiedene Haplotypen, unphasiert heterozygot: keine Angabe, altes HCSQ fällt weg.
    let mut z = vec![zeile(lo, rb(lo), a_lo, "0|1"), zeile(hi, rb(hi), a_hi, "1|0")];
    assert_eq!(anhaengen(&idx, &mut z), 0);
    let mut z = vec![zeile(lo, rb(lo), a_lo, "0/1"), zeile(hi, rb(hi), a_hi, "0/1").replace("\t.\tGT", "\tHCSQ=alt\tGT")];
    assert_eq!(anhaengen(&idx, &mut z), 0);
    assert!(!z[1].contains("HCSQ"));
    // Verschiedene Phasenblöcke (PS): keine Angabe.
    let mut z = vec![
        zeile(lo, rb(lo), a_lo, "0/1").replace("GT\t0/1", "GT:PS\t0/1:5"),
        zeile(hi, rb(hi), a_hi, "0/1").replace("GT\t0/1", "GT:PS\t0/1:9"),
    ];
    assert_eq!(anhaengen(&idx, &mut z), 0);
    // Zwei ALT an derselben Position auf einem Haplotyp: widersprüchlich, keine Angabe.
    let mut z = vec![zeile(lo, rb(lo), a_lo, "1/1"), zeile(lo, rb(lo), andere(a_lo), "1/1")];
    assert_eq!(anhaengen(&idx, &mut z), 0);
    // Zwei Proben: nur die zweite hat beide Varianten auf einem Haplotyp.
    let mut z = vec![zeile(lo, rb(lo), a_lo, "0|1").replace("\t0|1", "\t0|1\t1|0"), zeile(hi, rb(hi), a_hi, "1|0").replace("\t1|0", "\t1|0\t1|1")];
    assert_eq!(anhaengen(&idx, &mut z), 1);
    assert!(z[0].contains(&format!("{}|2|1|", tx.id_v())), "{}", z[0]);
}

