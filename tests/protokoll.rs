//! Protokoll genome.log.v1, Fehlercodes und `anno-wgs diag` am echten Programm,
//! auf dem freien chr21-Ausschnitt.

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{Read, Write};
use std::process::Command;

const CHR21_LEN: usize = 46_709_983;

fn vorbereiten(dir: &std::path::Path) -> (String, String) {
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
    // Zwei Stellen in GENCODE-Transkripten des Ausschnitts, eine Zeile auf einem
    // Chromosom ohne Referenz, ein symbolisches Allel.
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n##contig=<ID=chrUn_x,length=1000>").unwrap();
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1").unwrap();
    writeln!(f, "chr21\t44300010\trs1\tA\tG,<DEL>\t.\tPASS\t.\tGT:GQ\t0/1:4711").unwrap();
    writeln!(f, "chr21\t44300500\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t1|1:4712").unwrap();
    writeln!(f, "chrUn_x\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0/1").unwrap();
    (fa.to_string_lossy().into_owned(), vcf.to_string_lossy().into_owned())
}

fn anno(args: &[&str], env: &[(&str, &str)]) -> std::process::Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_anno-wgs"));
    c.args(args).env_remove("ANNO_TRACE").env_remove("ANNO_PROTOKOLL");
    for (k, v) in env {
        c.env(k, v);
    }
    c.output().unwrap()
}

fn zahl(zeile: &str, feld: &str) -> u64 {
    let i = zeile.find(&format!("\"{feld}\":")).unwrap_or_else(|| panic!("{feld} fehlt in {zeile}")) + feld.len() + 3;
    zeile[i..].split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
}

#[test]
fn protokoll_fehler_und_diag() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-log-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (fa, vcf) = vorbereiten(&dir);
    let d = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let gtf = "tests/data/gencode39_ausschnitt.gtf.gz";

    let r = anno(&["annotate", "--gtf", gtf, "--fasta", &fa, "-i", &vcf, "-o", &d("aus.vcf.gz"), "--threads", "2", "--trace", "chr21:44300500,rs1"], &[]);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let j = std::fs::read_to_string(d("aus.log.jsonl")).unwrap();
    let z: Vec<&str> = j.lines().collect();
    for (i, l) in z.iter().enumerate() {
        assert!(l.starts_with(&format!("{{\"schema\":\"genome.log.v1\",\"seq\":{},", i + 1)), "{l}");
        assert!(!l.contains("4711") && !l.contains("4712"), "Probenspalte im Protokoll: {l}");
        assert!(!l.contains(dir.to_str().unwrap()), "Ordner im Protokoll: {l}");
    }
    assert!(z[0].contains("\"kind\":\"header\"") && z[0].contains("\"crc32\":"));
    assert!(z.last().unwrap().contains("\"kind\":\"end_run\",\"ok\":true"));
    let ende = z.iter().find(|l| l.contains("\"kind\":\"end\",\"step\":\"annotate\"")).unwrap();
    assert_eq!(zahl(ende, "lines_in"), 3);
    assert_eq!(zahl(ende, "lines_out"), 3);
    assert_eq!(zahl(ende, "lines_without_reference"), 1);
    // Allele zählen nur auf Zeilen mit Referenz: G, <DEL>, T
    assert_eq!(zahl(ende, "alleles_annotated") + zahl(ende, "alleles_skipped_symbolic"), 3);
    assert_eq!(zahl(ende, "alleles_skipped_symbolic"), 1);
    let spur: Vec<&&str> = z.iter().filter(|l| l.contains("\"kind\":\"trace\"")).collect();
    assert_eq!(spur.len(), 2, "{spur:?}");
    assert!(spur.iter().all(|l| l.contains("\"CSQ\":")));
    assert!(z.iter().any(|l| l.contains("\"subject\":\"HCSQ\",\"decision\":\"on\"")));
    let txt = std::fs::read_to_string(d("aus.log.txt")).unwrap();
    assert_eq!(txt.lines().count(), z.len());

    // Ohne Protokoll: keine Protokolldateien, Ausgabe byte-gleich.
    let r = anno(&["annotate", "--gtf", gtf, "--fasta", &fa, "-i", &vcf, "-o", &d("ohne.vcf.gz"), "--threads", "2"], &[("ANNO_PROTOKOLL", "0")]);
    assert!(r.status.success());
    assert!(!dir.join("ohne.log.jsonl").exists());
    assert_eq!(std::fs::read(d("aus.vcf.gz")).unwrap(), std::fs::read(d("ohne.vcf.gz")).unwrap());

    // Diagnosepaket
    let r = anno(&["diag", &d("aus")], &[]);
    assert!(r.status.success());
    let t = std::fs::read(d("aus.diag.tar")).unwrap();
    assert_eq!(&t[257..262], b"ustar");
    assert!(t.windows(14).any(|w| w == b"diag.log.jsonl"));

    // Fehlercodes: fehlende Eingabe, leere Eingabe, falscher Aufruf, diag ohne Protokoll.
    let r = anno(&["annotate", "--gtf", gtf, "--fasta", &fa, "-i", &d("fehlt.vcf"), "-o", &d("f.vcf.gz")], &[]);
    assert_eq!(r.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&r.stderr).contains("AW-E010"));
    std::fs::write(d("leer.vcf"), b"").unwrap();
    let r = anno(&["annotate", "--gtf", gtf, "--fasta", &fa, "-i", &d("leer.vcf"), "-o", &d("f.vcf.gz")], &[]);
    assert!(String::from_utf8_lossy(&r.stderr).contains("AW-E011"));
    let r = anno(&["annotate", "--gtf", gtf, "--fasta", &fa, "-i", &vcf, "-o", &d("f.vcf.gz"), "--wie"], &[]);
    assert_eq!(r.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&r.stderr).contains("AW-E001"));
    let r = anno(&["diag", &d("gibtsnicht")], &[]);
    assert!(String::from_utf8_lossy(&r.stderr).contains("AW-E021"));
    let _ = std::fs::remove_dir_all(&dir);
}
