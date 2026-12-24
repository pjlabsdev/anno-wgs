//! GRCh37: Build-Erkennung, HGVSg mit GRCh37-Kennung und gnomAD-Suche über die Kette.
//! Die GRCh37-Referenz ist künstlich: der GRCh38-Ausschnitt chr21:44,2-44,5 Mb steht 1.000
//! Basen weiter hinten auf "21" (Länge wie GRCh37), die Kette bildet das ab.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::paket::{tsv_eintrag, Eintrag, Schreiber};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};

const CHR21_38: usize = 46_709_983;
const CHR21_37: usize = 48_129_895;
const VERSATZ: usize = 1_000;

fn gnomad() -> Vec<Eintrag> {
    BufReader::new(MultiGzDecoder::new(File::open("tests/data/gnomad41_joint_chr21_44300000-44302999.tsv.gz").unwrap()))
        .lines()
        .filter_map(|l| tsv_eintrag(&l.unwrap()).unwrap().map(|x| x.1))
        .collect()
}

#[test]
fn grch37_ueber_kette() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-grch37-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // GRCh38-Ausschnitt lesen und auf "21" (GRCh37-Länge) um VERSATZ verschoben ablegen
    let mut s = String::new();
    MultiGzDecoder::new(File::open("tests/data/chr21_44.2-44.5M.fa.gz").unwrap()).read_to_string(&mut s).unwrap();
    let mut lines = s.lines();
    let start: usize = lines.next().unwrap().split(':').nth(1).unwrap().split('-').next().unwrap().parse().unwrap();
    let stueck: Vec<u8> = lines.flat_map(|l| l.bytes()).map(|b| b.to_ascii_uppercase()).collect();
    let mut seq = vec![b'N'; CHR21_37];
    seq[start - 1 + VERSATZ..start - 1 + VERSATZ + stueck.len()].copy_from_slice(&stueck);
    let fa = dir.join("b37.fa");
    let mut f = File::create(&fa).unwrap();
    f.write_all(b">21\n").unwrap();
    f.write_all(&seq).unwrap();
    f.write_all(b"\n").unwrap();
    std::fs::write(dir.join("b37.fa.fai"), format!("21\t{CHR21_37}\t4\t{CHR21_37}\t{}\n", CHR21_37 + 1)).unwrap();
    // Kette: GRCh37 "21" [start-1+V, +len) -> GRCh38 chr21 [start-1, +len)
    let q0 = start - 1 + VERSATZ;
    let t0 = start - 1;
    let n = stueck.len();
    let kette = dir.join("k.chain");
    std::fs::write(&kette, format!("chain 1 21 {CHR21_37} + {q0} {} chr21 {CHR21_38} + {t0} {} 1\n{n}\n\n", q0 + n, t0 + n)).unwrap();
    // gnomAD-Paket (GRCh38)
    let es = gnomad();
    let pak = dir.join("g.agp");
    let mut w = Schreiber::new(File::create(&pak).unwrap()).unwrap();
    for e in &es {
        w.add("chr21", e.clone()).unwrap();
    }
    w.finish().unwrap();
    // VCF auf GRCh37: die ersten 50 Einträge an GRCh37-Positionen
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=21,length={CHR21_37}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    let mut gesehen = std::collections::HashSet::new();
    let auswahl: Vec<&Eintrag> = es.iter().filter(|e| e.r#ref.len() == 1 && e.alt.len() == 1 && gesehen.insert(e.pos)).take(50).collect();
    for e in &auswahl {
        writeln!(f, "21\t{}\t.\t{}\t{}\t.\tPASS\t.", e.pos as usize + VERSATZ, e.r#ref[0] as char, e.alt[0] as char).unwrap();
    }
    drop(f);
    let out = dir.join("aus.vcf").to_string_lossy().into_owned();
    let mut o = Optionen {
        gtf: "tests/data/gencode39_ausschnitt.gtf.gz".into(),
        fasta: fa.to_string_lossy().into_owned(),
        input: vcf.to_string_lossy().into_owned(),
        output: out.clone(),
        regeln: Regeln::V116,
        threads: 2,
        gnomad: Some(pak.to_string_lossy().into_owned()),
        clinvar: None,
        rsid: None,
        kette: None,
    };
    // ohne Kette: klarer Fehler statt falscher Werte
    let e = run(&o).unwrap_err();
    assert!(e.to_string().contains("grch37_to_grch38"), "{e}");
    o.kette = Some(kette.to_string_lossy().into_owned());
    let z = run(&o).unwrap();
    assert_eq!(z.gnomad_treffer as usize, auswahl.len());
    assert_eq!(z.lift[0] as usize, auswahl.len());
    let text = std::fs::read_to_string(&out).unwrap();
    let daten: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(daten.len(), auswahl.len());
    for (l, e) in daten.iter().zip(&auswahl) {
        let t: Vec<&str> = l.split('\t').collect();
        // Koordinaten bleiben GRCh37, Werte kommen vom GRCh38-Eintrag
        assert_eq!(t[1], (e.pos as usize + VERSATZ).to_string());
        assert!(t[7].contains(&format!("gnomAD_AC={}", e.ac)), "{l}");
        // HGVSg mit GRCh37-Kennung und GRCh37-Position
        assert!(t[7].contains(&format!("NC_000021.8:g.{}", e.pos as usize + VERSATZ)), "{l}");
        assert!(!t[7].contains("NC_000021.9"), "{l}");
    }
    // VCF auf GRCh38 mit GRCh37-Referenz: Abbruch mit NW-E016
    let vcf38 = dir.join("ein38.vcf");
    std::fs::write(&vcf38, format!("##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_38}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")).unwrap();
    o.input = vcf38.to_string_lossy().into_owned();
    let e = run(&o).unwrap_err();
    assert_eq!(anno_wgs::fehler::code_fuer(&e), "NW-E016", "{e}");
    std::fs::remove_dir_all(&dir).ok();
}
