//! Das Handbuch (docs/handbuch) muss zum Code passen: Links lösen auf, jeder
//! Befehl und jede Umgebungsvariable `ANNO_*` aus dem Quelltext steht darin.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

fn dateien(d: &Path, endung: &str, out: &mut Vec<PathBuf>) {
    for e in fs::read_dir(d).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            dateien(&p, endung, out);
        } else if p.extension().is_some_and(|x| x == endung) {
            out.push(p);
        }
    }
}

fn wurzel() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// Text aller Seiten einer Sprache; Englisch ist die Hauptfassung, Deutsch endet auf .de.md.
fn handbuch_text(deutsch: bool) -> String {
    let mut v = Vec::new();
    dateien(&wurzel().join("docs/handbuch"), "md", &mut v);
    v.iter().filter(|p| p.to_string_lossy().ends_with(".de.md") == deutsch).map(|p| fs::read_to_string(p).unwrap()).collect::<Vec<_>>().join("\n")
}

#[test]
fn links_loesen_auf() {
    let mut v = Vec::new();
    dateien(&wurzel().join("docs/handbuch"), "md", &mut v);
    v.extend([wurzel().join("README.md"), wurzel().join("README.de.md")]);
    for p in &v {
        let t = fs::read_to_string(p).unwrap();
        for teil in t.split("](").skip(1) {
            let ziel = teil.split(')').next().unwrap();
            if ziel.starts_with("http") || ziel.starts_with('#') {
                continue;
            }
            let ziel = ziel.split('#').next().unwrap();
            assert!(p.parent().unwrap().join(ziel).exists(), "{}: Link {ziel} fehlt", p.display());
        }
    }
}

#[test]
fn jede_umgebungsvariable_steht_im_handbuch() {
    let mut v = Vec::new();
    dateien(&wurzel().join("src"), "rs", &mut v);
    let mut namen = BTreeSet::new();
    for p in &v {
        let t = fs::read_to_string(p).unwrap();
        for teil in t.split("var(\"ANNO_").skip(1) {
            namen.insert(format!("ANNO_{}", teil.split('"').next().unwrap()));
        }
    }
    assert!(namen.len() > 20);
    for seite in ["schalter.md", "schalter.de.md"] {
        let h = fs::read_to_string(wurzel().join("docs/handbuch").join(seite)).unwrap();
        for n in &namen {
            assert!(h.contains(&format!("`{n}")), "{n} fehlt in docs/handbuch/{seite}");
        }
    }
}

#[test]
fn jeder_befehl_steht_im_handbuch() {
    befehle_in(&handbuch_text(false));
    befehle_in(&handbuch_text(true));
}

fn befehle_in(h: &str) {
    let paket = fs::read_to_string(wurzel().join("src/bin/anno-wgs-paket.rs")).unwrap();
    for teil in paket.split("Some(\"").skip(1) {
        let b = teil.split('"').next().unwrap();
        if b.chars().all(|c| c.is_ascii_lowercase() || c == '-') && teil.contains(") if") {
            assert!(h.contains(&format!("`{b} ")), "anno-wgs-paket {b} fehlt im Handbuch");
        }
    }
    let val = fs::read_to_string(wurzel().join("src/bin/anno-wgs-validate.rs")).unwrap();
    for teil in val.split("a[1] == \"").skip(1) {
        let b = teil.split('"').next().unwrap();
        assert!(h.contains(&format!("`{b} ")), "anno-wgs-validate {b} fehlt im Handbuch");
    }
    assert!(h.contains("anno-wgs annotate"));
}

/// Der Kopf des Protokolls nennt jeden Schalter mit Vorgabe.
#[test]
fn jede_umgebungsvariable_steht_im_protokollkopf() {
    let mut v = Vec::new();
    dateien(&wurzel().join("src"), "rs", &mut v);
    for p in &v {
        let t = fs::read_to_string(p).unwrap();
        for teil in t.split("var(\"ANNO_").skip(1) {
            let n = format!("ANNO_{}", teil.split('"').next().unwrap());
            assert!(anno_wgs::protokoll::SCHALTER.iter().any(|(k, _)| *k == n), "{n} fehlt in protokoll::SCHALTER");
        }
    }
}

/// Zu jeder englischen Seite gehört eine deutsche mit gleichem Aufbau, denselben Zahlen
/// und Links auf Seiten derselben Sprache.
#[test]
fn englisch_und_deutsch_passen_zusammen() {
    // Zahlen ohne Tausender- und Dezimalzeichen, sortiert
    let zahlen = |t: &str| {
        let z: Vec<char> = t.chars().collect();
        let mut v = vec![String::new()];
        for (i, &c) in z.iter().enumerate() {
            let trenner = (c == '.' || c == ',') && i > 0 && z[i - 1].is_ascii_digit() && z.get(i + 1).is_some_and(|x| x.is_ascii_digit());
            if c.is_ascii_digit() {
                v.last_mut().unwrap().push(c);
            } else if !trenner {
                v.push(String::new());
            }
        }
        v.retain(|x| !x.is_empty());
        v.sort();
        v
    };
    let zeilen = |t: &str, anfang: &str| t.lines().filter(|l| l.starts_with(anfang)).count();
    let mut v = Vec::new();
    dateien(&wurzel().join("docs/handbuch"), "md", &mut v);
    v.push(wurzel().join("README.md"));
    let mut n = 0;
    for p in v.iter().filter(|p| !p.to_string_lossy().ends_with(".de.md")) {
        let d = p.with_extension("de.md");
        let en = fs::read_to_string(p).unwrap();
        let de = fs::read_to_string(&d).unwrap_or_else(|_| panic!("{} fehlt", d.display()));
        for a in ["# ", "## ", "| ", "- "] {
            assert_eq!(zeilen(&en, a), zeilen(&de, a), "{}: Zeilen mit {a:?}", p.display());
        }
        assert_eq!(zahlen(&en), zahlen(&de), "{}", p.display());
        let ohne_namen = en.replace("[Deutsche Fassung]", "");
        assert!(!ohne_namen.contains(['ä', 'ö', 'ü', 'ß']), "{}: deutscher Text", p.display());
        for (t, deutsch) in [(&en, false), (&de, true)] {
            let fremd = t.split("](").skip(1).map(|x| x.split(')').next().unwrap()).filter(|z| z.ends_with(".md") && z.ends_with(".de.md") != deutsch).count();
            // nur die Startseiten verweisen auf die andere Sprache
            assert_eq!(fremd, usize::from(p.ends_with("index.md") || p.ends_with("README.md")), "{} (deutsch: {deutsch})", p.display());
        }
        n += 1;
    }
    assert!(n >= 19, "{n} Seiten");
}
