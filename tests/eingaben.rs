//! Ungewöhnliche und kaputte Eingaben: kein Absturz, keine stille falsche Annotation.
//! Läuft auf chrM (tests/data, frei).

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct Ordner(PathBuf);

impl Ordner {
    fn neu(name: &str) -> Ordner {
        let d = std::env::temp_dir().join(format!("anno-eingaben-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let mut fa = Vec::new();
        MultiGzDecoder::new(fs::File::open("tests/data/chrM.fa.gz").unwrap()).read_to_end(&mut fa).unwrap();
        fs::write(d.join("m.fa"), fa).unwrap();
        fs::write(d.join("m.fa.fai"), "chrM\t16569\t6\t100\t101\n").unwrap();
        Ordner(d)
    }

    fn lauf(&self, ein: &str, aus: &str, env: &[(&str, &str)]) -> Output {
        let mut c = Command::new(env!("CARGO_BIN_EXE_anno-wgs"));
        c.args(["annotate", "--gtf", "tests/data/gencode49_chrM.gtf.gz", "--fasta"]).arg(self.0.join("m.fa"));
        c.arg("-i").arg(self.0.join(ein)).arg("-o").arg(self.0.join(aus)).env("ANNO_LANG", "en");
        c.envs(env.iter().copied()).output().unwrap()
    }

    /// Zeilen (ohne Kopf) durch anno-wgs: Ausgabezeilen und stderr.
    fn zeilen(&self, z: &str, env: &[(&str, &str)]) -> (Vec<String>, String) {
        fs::write(self.0.join("ein.vcf"), format!("{KOPF}{z}")).unwrap();
        let o = self.lauf("ein.vcf", "aus.vcf", env);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        (daten(&self.0.join("aus.vcf")), String::from_utf8_lossy(&o.stderr).into_owned())
    }
}

impl Drop for Ordner {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const KOPF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
const GUT: &str = "chrM\t3342\t.\tC\tCA\t.\t.\t.\n";

fn daten(p: &Path) -> Vec<String> {
    String::from_utf8_lossy(&fs::read(p).unwrap()).lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
}

/// REF aus einem anderen Build: keine Folge, dafür ein Hinweis.
#[test]
fn falsche_ref_bekommt_keine_folge() {
    let d = Ordner::neu("ref");
    let z = format!("chrM\t3342\t.\tG\tA\t.\t.\tAC=1\nchrM\t16569\t.\tGAA\tG\t.\t.\t.\nchrM\t99999\t.\tG\tA\t.\t.\t.\n{GUT}");
    let (v, err) = d.zeilen(&z, &[]);
    assert_eq!(v[0], "chrM\t3342\t.\tG\tA\t.\t.\tAC=1");
    assert!(!v[1].contains("CSQ=") && !v[2].contains("CSQ=") && v[3].contains("frameshift_variant"));
    assert!(err.contains("3 lines without CSQ: REF does not match the reference"), "{err}");
    // Schalter: wie VEP ohne --check_ref
    let (v, err) = d.zeilen(&z, &[("ANNO_REF_PRUEFEN", "0")]);
    assert!(v[0].contains("CSQ=") && !err.contains("warning"), "{err}");
}

#[test]
fn unlesbare_zeilen_werden_gemeldet() {
    let d = Ordner::neu("zeilen");
    let z = format!("chrM\tabc\t.\tC\tA\t.\t.\t.\nchrM\t3342\t.\tC\nchrQ\t1\t.\tC\tA\t.\t.\t.\n\n{GUT}");
    let (v, err) = d.zeilen(&z, &[]);
    assert_eq!(v.len(), 4);
    assert_eq!(v[1], "chrM\t3342\t.\tC");
    assert!(err.contains("2 lines unchanged") && err.contains("1 lines without CSQ: their chromosome is missing"), "{err}");
}

/// Strukturvarianten ohne bekanntes Ende, ALT gleich REF und leere Felder bekommen keine CSQ, die anderen
/// Allele derselben Zeile schon.
#[test]
fn allele_ohne_annotation() {
    let d = Ordner::neu("allele");
    let ohne = ["<DEL>", "<NON_REF>", "*", ".", "<CN1>", "C", "R", ""];
    let z: String = ohne.iter().map(|a| format!("chrM\t3342\t.\tC\t{a}\t.\t.\t.\n")).collect();
    let (v, _) = d.zeilen(&(z + "chrM\t3342\t.\tC\t*,CA\t.\t.\t.\nchrM\t3342\t.\tc\tca\t.\t.\t.\n"), &[]);
    assert!(v[..ohne.len()].iter().all(|l| !l.contains("CSQ=")), "{v:?}");
    for l in &v[ohne.len()..] {
        assert!(l.contains("CSQ=A|") && l.contains("p.Ile13AsnfsTer17"), "{l}");
    }
}

#[test]
fn gzip_crlf_und_abgeschnitten() {
    let d = Ordner::neu("gzip");
    let (soll, _) = d.zeilen(GUT, &[]);
    let vcf = format!("{KOPF}{GUT}");
    fs::write(d.0.join("crlf.vcf"), vcf.replace('\n', "\r\n")).unwrap();
    // gewöhnliches gzip, kein BGZF
    let mut g = GzEncoder::new(Vec::new(), flate2::Compression::default());
    g.write_all(vcf.as_bytes()).unwrap();
    let g = g.finish().unwrap();
    fs::write(d.0.join("gz.vcf.gz"), &g).unwrap();
    fs::write(d.0.join("halb.vcf.gz"), &g[..g.len() / 2]).unwrap();
    for f in ["crlf.vcf", "gz.vcf.gz"] {
        assert!(d.lauf(f, "x.vcf", &[]).status.success(), "{f}");
        assert_eq!(daten(&d.0.join("x.vcf")), soll, "{f}");
    }
    // BGZF ohne Schlussblock: Hinweis
    assert!(d.lauf("ein.vcf", "b.vcf.gz", &[]).status.success());
    let b = fs::read(d.0.join("b.vcf.gz")).unwrap();
    fs::write(d.0.join("c.vcf.gz"), &b[..b.len() - 28]).unwrap();
    let o = d.lauf("c.vcf.gz", "x.vcf", &[]);
    assert!(String::from_utf8_lossy(&o.stderr).contains("end marker of the compressed file is missing"));
    // Abbruch: Fehlercode, und weder eine halbe Ausgabe noch ein Rest bleibt liegen
    let o = d.lauf("halb.vcf.gz", "neu.vcf", &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("NW-E014"));
    assert!(!d.0.join("neu.vcf").exists() && !d.0.join("neu.vcf.part").exists());
}

#[test]
fn ausgabe_gleich_eingabe() {
    let d = Ordner::neu("gleich");
    d.zeilen(GUT, &[]);
    let vorher = fs::read(d.0.join("ein.vcf")).unwrap();
    let o = d.lauf("ein.vcf", "ein.vcf", &[]);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("NW-E022"));
    assert_eq!(fs::read(d.0.join("ein.vcf")).unwrap(), vorher);
}
