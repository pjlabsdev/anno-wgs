//! HCSQ: zwei SNVs im selben Codon auf demselben Haplotyp ergeben eine
//! gemeinsame Aminosäure; verschiedene Haplotypen oder unphasiert nicht.

use anno_wgs::csq::Regeln;
use anno_wgs::haplo::{anhaengen, anhaengen_mit, block_ende, RASTER_WEITE};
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


/// Indel oder MNV mit einem zweiten Partner im selben Codon: ein gemeinsames Allel.
#[test]
fn indels_und_mnvs_im_selben_codon() {
    let seq = chr21();
    let txs: Vec<Tx> = read_gtf(Path::new("tests/data/gencode39_ausschnitt.gtf.gz"), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    // Ein Transkript je Strang, Codons 20 und 21 in einem Exon.
    for strang in [1, -1] {
        let tx = txs
            .iter()
            .find(|t| t.strand == strang && t.translateable.len() > 90 && t.start_phase <= 0 && !t.translateable[57..63].contains(&b'N') && (genom(t, 57) - genom(t, 62)).abs() == 5)
            .expect("Transkript")
            .clone();
        let idx = Index::new(vec![tx.clone()]);
        let lauf = |z: &mut Vec<String>| anhaengen_mit(&idx, Some((&seq, Regeln::V116)), z);
        let text = |g: i64, n: i64| String::from_utf8(seq[(g - 1) as usize..(g - 1 + n) as usize].to_vec()).unwrap();
        let zeile = |pos: i64, r: &str, a: &str, gt: &str| format!("chr21\t{pos}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{gt}");
        let feld = |l: &str, k: usize| l.split('\t').nth(7).unwrap().strip_prefix("HCSQ=").unwrap().split(',').next().unwrap().split('|').nth(k).unwrap().to_string();
        // Codon 20 genomisch: lo, lo+1, lo+2.
        let lo = genom(&tx, 57).min(genom(&tx, 59));
        let tab = CodonTable(tx.table);
        let codon = |g: [u8; 3]| if tx.strand < 0 { tab.codon(&[comp(g[2]), comp(g[1]), comp(g[0])]) } else { tab.codon(&g) };
        let r = &seq[(lo - 1) as usize..(lo + 2) as usize];
        // Löschung der ersten und Einfügung nach der dritten Base heben die Verschiebung auf.
        let neu = [r[1], r[2], andere(r[2])];
        let del = zeile(lo - 1, &text(lo - 1, 2), &text(lo - 1, 1), "0|1");
        let ins = zeile(lo + 1, &text(lo + 1, 2), &format!("{}{}{}", r[1] as char, r[2] as char, neu[2] as char), "0|1");
        // Die Einfügung liegt an der Codongrenze und berührt kein Codon, stellt aber das
        // Leseraster wieder her.
        assert_eq!(lauf(&mut vec![del.clone(), ins]), 1);
        let ins = zeile(lo + 1, &text(lo + 1, 1), &format!("{}{}", r[1] as char, neu[2] as char), "0|1");
        let mut z = vec![del.clone(), ins.clone()];
        assert_eq!(lauf(&mut z), 1);
        let (ra, aa) = (codon([r[0], r[1], r[2]]), codon([r[1], neu[2], r[2]]));
        assert_eq!(feld(&z[0], 5), if ra == aa { (ra as char).to_string() } else { format!("{}/{}", ra as char, aa as char) });
        assert!(!feld(&z[0], 6).contains("frameshift"), "{}", z[0]);
        assert_eq!(z[0].split('\t').nth(7), z[1].split('\t').nth(7));
        // Verschiedene Haplotypen: nichts. Ohne Sequenz (nur SNVs): nichts.
        assert_eq!(lauf(&mut vec![del.clone(), ins.replace("0|1", "1|0")]), 0);
        assert_eq!(anhaengen(&idx, &mut [del, ins]), 0);
        // MNV über zwei Basen und SNV an der dritten: Codon aus allen drei.
        let n = [andere(r[0]), andere(r[1]), andere(r[2])];
        let mnv = zeile(lo, &text(lo, 2), &format!("{}{}", n[0] as char, n[1] as char), "1|1");
        let mut z = vec![mnv.clone(), zeile(lo + 2, &text(lo + 2, 1), &(n[2] as char).to_string(), "1|1")];
        assert_eq!(lauf(&mut z), 2);
        assert_eq!(feld(&z[1], 5), if ra == codon(n) { (ra as char).to_string() } else { format!("{}/{}", ra as char, codon(n) as char) });
        assert_eq!(feld(&z[1], 3), format!("{lo}&{}", lo + 2));
        // Überlappende Allele widersprechen sich: keine Angabe, auch nicht aus den SNVs allein.
        let mut z = vec![mnv, zeile(lo + 1, &text(lo + 1, 1), &(n[1] as char).to_string(), "1|1"), zeile(lo + 2, &text(lo + 2, 1), &(n[2] as char).to_string(), "1|1")];
        assert_eq!(lauf(&mut z), 0);
        // Löschung und Einfügung derselben Base ergeben wieder die Referenz.
        let x = zeile(lo, &text(lo, 2), &text(lo, 1), "1|1");
        let y = zeile(lo + 1, &text(lo + 1, 1), &format!("{}{}", r[1] as char, r[1] as char), "1|1");
        let mut z = vec![x, y];
        assert_eq!(lauf(&mut z), 2);
        assert_eq!(feld(&z[0], 6), "no_sequence_alteration");
    }
    // Ein Block endet nicht innerhalb des REF-Allels einer langen Löschung.
    let b = vec![format!("chr21\t100\t.\tA{}\tA", "C".repeat(20)), "chr21\t101\t.\tC\tG".to_string()];
    assert!(!block_ende(&b, 110));
    // 20 Basen verschieben das Leseraster: der Partner kann noch kommen.
    assert!(!block_ende(&b, 120 + RASTER_WEITE));
    assert!(block_ende(&b, 120 + RASTER_WEITE + 3));
    let b = vec![format!("chr21\t100\t.\tA{}\tA", "C".repeat(21))];
    assert!(!block_ende(&b, 123));
    assert!(block_ende(&b, 124));
}

/// Zwei Rasterverschiebungen in verschiedenen Codons, die einander aufheben, gelten mit
/// allem dazwischen als ein Allel; bleibt das Raster verschoben, gibt es keine Angabe.
#[test]
fn raster_wird_wieder_hergestellt() {
    let seq = chr21();
    let txs: Vec<Tx> = read_gtf(Path::new("tests/data/gencode39_ausschnitt.gtf.gz"), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    for strang in [1, -1] {
        let tx = txs
            .iter()
            .find(|t| t.strand == strang && t.translateable.len() > 200 && t.start_phase <= 0 && !t.translateable[57..120].contains(&b'N') && (genom(t, 57) - genom(t, 119)).abs() == 62)
            .expect("Transkript")
            .clone();
        let idx = Index::new(vec![tx.clone()]);
        let lauf = |z: &mut Vec<String>| anhaengen_mit(&idx, Some((&seq, Regeln::V116)), z);
        let text = |g: i64, n: i64| String::from_utf8(seq[(g - 1) as usize..(g - 1 + n) as usize].to_vec()).unwrap();
        let del = |g: i64, n: i64, gt: &str| format!("chr21\t{g}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{gt}", text(g, n + 1), text(g, 1));
        let ein = |g: i64, was: &str, gt: &str| format!("chr21\t{g}\t.\t{}\t{}{was}\t.\tPASS\t.\tGT\t{gt}", text(g, 1), text(g, 1));
        let folge = |l: &str| l.split('\t').nth(7).unwrap().strip_prefix("HCSQ=").map(|x| x.split(',').next().unwrap().split('|').map(String::from).collect::<Vec<_>>());
        let lo = genom(&tx, 60).min(genom(&tx, 116));
        // Eine Base weniger, 30 Basen weiter eine mehr; ein SNV dazwischen, eines dahinter.
        let snv = |g: i64| format!("chr21\t{g}\t.\t{}\t{}\t.\tPASS\t.\tGT\t0|1", text(g, 1), andere(seq[(g - 1) as usize]) as char);
        let (a, b) = (lo + 2, lo + 32);
        let mut z = vec![del(a, 1, "0|1"), snv(lo + 15), ein(b, "A", "0|1"), snv(lo + 45)];
        assert_eq!(lauf(&mut z), 1);
        let f = folge(&z[0]).expect("Angabe");
        assert_eq!(f[3], format!("{a}&{}&{b}", lo + 15));
        assert!(!f[6].contains("frameshift") && f[7].contains(":p."), "{f:?}");
        // Betroffen sind die Codons von der ersten bis zur zweiten Verschiebung.
        assert!((10..=12).contains(&f[5].split('/').next().unwrap().len()), "{f:?}");
        assert_eq!(folge(&z[1]), Some(f.clone()));
        assert_eq!(folge(&z[2]), Some(f));
        assert_eq!(folge(&z[3]), None);
        // Drei gleiche Verschiebungen heben sich erst zusammen auf.
        let mut z = vec![del(a, 1, "1|1"), del(a + 12, 1, "1|1"), del(a + 24, 1, "1|1")];
        assert_eq!(lauf(&mut z), 2);
        assert_eq!(folge(&z[0]).unwrap()[3].split('&').count(), 3);
        // Raster bleibt verschoben, anderer Haplotyp, anderer Phasenblock, ohne Phase: nichts.
        let mit_ps = |l: String, ps: &str| l.replace("GT\t0|1", &format!("GT:PS\t0|1:{ps}"));
        for mut z in [
            vec![del(a, 1, "0|1"), ein(b, "AC", "0|1")],
            vec![del(a, 1, "0|1"), ein(b, "A", "1|0")],
            vec![mit_ps(del(a, 1, "0|1"), "5"), mit_ps(ein(b, "A", "0|1"), "9")],
            vec![del(a, 1, "0/1"), ein(b, "A", "0/1")],
        ] {
            assert_eq!(lauf(&mut z), 0, "{z:?}");
        }
    }
}
