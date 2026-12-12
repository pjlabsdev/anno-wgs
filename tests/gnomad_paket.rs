//! gnomAD-Paket: Ausschnitt gnomAD joint v4.1 (chr21:44.300.000-44.302.999, CC0)
//! packen, zurücklesen und beim Annotieren abfragen, auch mehrallelig und mit
//! nicht minimaler Schreibweise.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::paket::{block_dekodieren, block_kodieren, tsv_eintrag, tsv_zeile, Eintrag, Paket, Schreiber};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};

const CHR21_LEN: usize = 46_709_983;

fn eintraege() -> (Vec<String>, Vec<Eintrag>) {
    let mut zeilen = Vec::new();
    let mut es = Vec::new();
    for l in BufReader::new(MultiGzDecoder::new(File::open("tests/data/gnomad41_joint_chr21_44300000-44302999.tsv.gz").unwrap())).lines() {
        let l = l.unwrap();
        if let Some((c, e)) = tsv_eintrag(&l).unwrap() {
            assert_eq!(c, "chr21");
            zeilen.push(l);
            es.push(e);
        }
    }
    (zeilen, es)
}

#[test]
fn block_gibt_jede_spalte_zurueck() {
    let (zeilen, es) = eintraege();
    assert_eq!(es.len(), 1150);
    let zur = block_dekodieren(&block_kodieren(&es).unwrap()).unwrap();
    assert_eq!(zur, es);
    // Gegen die Originalzeile: alles gleich außer nicht gespeicherter Gruppen-AN ("-").
    for (l, e) in zeilen.iter().zip(&zur) {
        let neu = tsv_zeile("chr21", e);
        for (a, b) in l.split('\t').zip(neu.split('\t')) {
            assert!(a == b || b == "-", "{l}\n{neu}");
        }
    }
}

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

fn info(l: &str) -> HashMap<String, String> {
    l.split('\t')
        .nth(7)
        .unwrap()
        .split(';')
        .filter_map(|kv| kv.split_once('=').map(|(k, v)| (k.to_string(), v.to_string())))
        .collect()
}

#[test]
fn annotate_fragt_paket_ab() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-gnomad-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (_, es) = eintraege();
    // Kleine Blöcke erzwingen nicht nötig: ein Block; Paket schreiben.
    let pak = dir.join("g.agp");
    let mut s = Schreiber::new(File::create(&pak).unwrap()).unwrap();
    for e in &es {
        s.add("chr21", e.clone()).unwrap();
    }
    s.finish().unwrap();
    let mut pk = Paket::open(pak.to_str().unwrap()).unwrap();
    assert_eq!(pk.bloecke.len(), 1);
    assert_eq!(pk.suche("chr21", es[7].pos, &es[7].r#ref, &es[7].alt).unwrap().as_ref(), Some(&es[7]));

    let (fa, seq) = referenz(&dir);
    // Eingabe: jede SNV einzeln; zwei Allele derselben Position in einer Zeile;
    // eine SNV mit vorangestellter Base (nicht minimal); eine Variante, die fehlt.
    let mut zeilen: Vec<(u32, String)> = Vec::new();
    let snv: Vec<&Eintrag> = es.iter().filter(|e| e.r#ref.len() == 1 && e.alt.len() == 1).collect();
    for e in &snv {
        assert_eq!(seq[e.pos as usize - 1], e.r#ref[0], "Referenz passt nicht bei {}", e.pos);
        zeilen.push((e.pos, format!("chr21\t{}\t.\t{}\t{}\t.\tPASS\t.", e.pos, e.r#ref[0] as char, e.alt[0] as char)));
    }
    let paar = snv.windows(2).find(|w| w[0].pos == w[1].pos).expect("zwei SNVs an einer Position");
    zeilen.push((paar[0].pos, format!("chr21\t{}\tmulti\t{}\t{},{}\t.\tPASS\tDP=5", paar[0].pos, paar[0].r#ref[0] as char, paar[0].alt[0] as char, paar[1].alt[0] as char)));
    let e = snv[10];
    let vor = seq[e.pos as usize - 2] as char;
    zeilen.push((e.pos - 1, format!("chr21\t{}\tpad\t{vor}{}\t{vor}{}\t.\tPASS\t.", e.pos - 1, e.r#ref[0] as char, e.alt[0] as char)));
    zeilen.push((44_303_500, format!("chr21\t44303500\tfehlt\t{}\tN\t.\tPASS\tgnomAD_AC=7", seq[44_303_499] as char)));
    zeilen.sort_by_key(|z| z.0);
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    for (_, z) in &zeilen {
        writeln!(f, "{z}").unwrap();
    }
    drop(f);
    let out = dir.join("aus.vcf").to_string_lossy().into_owned();
    let o = Optionen {
        gtf: "tests/data/gencode39_ausschnitt.gtf.gz".into(),
        fasta: fa,
        input: vcf.to_string_lossy().into_owned(),
        output: out.clone(),
        regeln: Regeln::V116,
        threads: 2,
        gnomad: Some(pak.to_string_lossy().into_owned()),
        clinvar: None,
        rsid: None,
        kette: None,
    };
    let z = run(&o).unwrap();
    assert_eq!(z.gnomad_treffer as usize, snv.len() + 3);
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("##INFO=<ID=gnomAD_AF_nfe,Number=A,Type=Float"));
    let mut n = 0;
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        let i = info(l);
        match t[2] {
            "multi" => {
                assert_eq!(i["gnomAD_AC"], format!("{},{}", paar[0].ac, paar[1].ac));
                assert_eq!(i["DP"], "5");
            }
            "pad" => assert_eq!(i["gnomAD_AN"], e.an.to_string()),
            "fehlt" => assert!(i.keys().all(|k| !k.starts_with("gnomAD_")), "altes gnomAD_AC muss weg: {l}"),
            _ => {
                let p: u32 = t[1].parse().unwrap();
                let g = snv.iter().find(|x| x.pos == p && x.alt[0] == t[4].as_bytes()[0]).unwrap();
                assert_eq!(i["gnomAD_AC"], g.ac.to_string());
                assert_eq!(i["gnomAD_nhomalt"], g.nhomalt.to_string());
                assert_eq!(i["gnomAD_FAF95"], g.faf_text());
                assert_eq!(i["gnomAD_grpmax"], g.grpmax_text());
                assert!(i.contains_key("CSQ"));
                n += 1;
            }
        }
    }
    assert_eq!(n, snv.len());
    let _ = std::fs::remove_dir_all(&dir);
}
