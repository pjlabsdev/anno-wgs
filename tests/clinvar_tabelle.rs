//! ClinVar-Tabelle (AWGTAB1): Packen aus der ClinVar-VCF, Rücklesen und
//! annotate --clinvar (minimale Form, mehrere ALT, nicht gefunden).

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::tabelle::{clinvar_packen, clinvar_packen_direkt, umpacken, clinvar_zeile, Tabelle};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};

const CHR21_LEN: usize = 46_709_983;
const CV: &str = "tests/data/clinvar20250504_chr21_44.2-44.5M.vcf.gz";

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
    l.split('\t').nth(7).unwrap().split(';').filter_map(|kv| kv.split_once('=').map(|(k, v)| (k.to_string(), v.to_string()))).collect()
}

fn wert<'a>(info: &'a str, k: &str) -> &'a str {
    info.split(';').find_map(|kv| kv.strip_prefix(k).and_then(|x| x.strip_prefix('='))).unwrap_or(".")
}

/// In einem Durchgang gepackt: dieselbe Datei wie gepackt und umgepackt, bei jeder Thread-Zahl.
#[test]
fn clinvar_direkt_gleich() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-clinvar-direkt-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let n = clinvar_packen(CV, &p("a1")).unwrap();
    umpacken(&p("a1"), &p("a2"), 2).unwrap();
    for t in [1, 3] {
        assert_eq!(clinvar_packen_direkt(CV, &p("b"), t).unwrap(), n);
        assert!(std::fs::read(p("a2")).unwrap() == std::fs::read(p("b")).unwrap(), "{t} Threads");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn clinvar_packen_und_annotieren() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-clinvar-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let tab = dir.join("c.awt").to_string_lossy().into_owned();
    let n = clinvar_packen(CV, &tab).unwrap();
    let zeilen: Vec<String> = BufReader::new(MultiGzDecoder::new(File::open(CV).unwrap())).lines().map(|l| l.unwrap()).filter(|l| !l.starts_with('#')).collect();
    let mit_alt: Vec<&String> = zeilen.iter().filter(|l| l.split('\t').nth(4) != Some(".")).collect();
    assert_eq!(n as usize, mit_alt.len());
    // Rücklesen: jede Zeile genau wieder da.
    let mut t = Tabelle::open(&tab).unwrap();
    for l in &mit_alt {
        let (c, z) = clinvar_zeile(l.as_bytes()).unwrap();
        assert!(t.suche(&c, z.pos, &z.r#ref, &z.alt).unwrap().contains(&z), "{l}");
    }

    let (fa, seq) = referenz(&dir);
    // Eingabe: jede ClinVar-Zeile mit chr; eine SNV mit vorangestellter Base;
    // zwei ALT, davon nur einer in ClinVar.
    let mut ein: Vec<(u32, String)> = Vec::new();
    for l in &mit_alt {
        let c: Vec<&str> = l.split('\t').collect();
        ein.push((c[1].parse().unwrap(), format!("chr21\t{}\t{}\t{}\t{}\t.\tPASS\t.", c[1], c[2], c[3], c[4])));
    }
    let snv: Vec<Vec<&str>> = mit_alt.iter().map(|l| l.split('\t').collect::<Vec<_>>()).filter(|c| c[3].len() == 1 && c[4].len() == 1).collect();
    let s = &snv[5];
    let p: u32 = s[1].parse().unwrap();
    assert_eq!(seq[p as usize - 1], s[3].as_bytes()[0]);
    let vor = seq[p as usize - 2] as char;
    ein.push((p - 1, format!("chr21\t{}\tpad\t{vor}{}\t{vor}{}\t.\tPASS\t.", p - 1, s[3], s[4])));
    // Zweiter ALT: eine Base, die an dieser Stelle nicht in ClinVar steht.
    let andere = b"ACGT".iter().map(|&b| b as char).find(|&b| b.to_string() != s[3] && !snv.iter().any(|x| x[1] == s[1] && x[4] == b.to_string())).unwrap();
    ein.push((p, format!("chr21\t{}\tmulti\t{}\t{andere},{}\t.\tPASS\tClinVar_ID=alt", p, s[3], s[4])));
    ein.sort_by_key(|z| z.0);
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
    for (_, z) in &ein {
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
        gnomad: None,
        clinvar: Some(tab),
        rsid: None,
        kette: None,
    };
    let z = run(&o).unwrap();
    assert_eq!(z.clinvar_treffer as usize, mit_alt.len() + 2);
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("##INFO=<ID=ClinVar_CLNSIG,Number=A,Type=String"));
    let roh: HashMap<&str, &str> = mit_alt.iter().map(|l| {
        let c: Vec<&str> = l.split('\t').collect();
        (c[2], c[7])
    }).collect();
    let mut n = 0;
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        let i = info(l);
        match t[2] {
            "pad" => assert_eq!(i["ClinVar_ID"], s[2]),
            "multi" => {
                assert_eq!(i["ClinVar_ID"], format!(".,{}", s[2]));
                assert_eq!(i["ClinVar_CLNSIG"], format!(".,{}", wert(s[7], "CLNSIG").replace(',', "%2C")));
            }
            id => {
                // Gleiche Position, REF und ALT können in ClinVar mehrfach stehen.
                assert!(i["ClinVar_ID"].split('&').any(|x| x == id), "{l}");
                if !i["ClinVar_ID"].contains('&') {
                    for k in ["CLNSIG", "CLNREVSTAT", "CLNDN"] {
                        let w = wert(roh[id], k);
                        assert_eq!(i.get(&format!("ClinVar_{k}")).map(|s| s.as_str()).unwrap_or("."), w.replace(',', "%2C"), "{k} {l}");
                    }
                }
                n += 1;
            }
        }
    }
    assert_eq!(n, mit_alt.len());
    let _ = std::fs::remove_dir_all(&dir);
}
