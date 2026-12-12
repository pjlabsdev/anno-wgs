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

fn handbuch_text() -> String {
    let mut v = Vec::new();
    dateien(&wurzel().join("docs/handbuch"), "md", &mut v);
    v.iter().map(|p| fs::read_to_string(p).unwrap()).collect::<Vec<_>>().join("\n")
}

#[test]
fn links_loesen_auf() {
    let mut v = Vec::new();
    dateien(&wurzel().join("docs/handbuch"), "md", &mut v);
    for p in &v {
        let t = fs::read_to_string(p).unwrap();
        for teil in t.split("](").skip(1) {
            let ziel = teil.split(')').next().unwrap();
            if ziel.starts_with("http") || ziel.starts_with('#') {
                continue;
            }
            let ziel = ziel.split('#').next().unwrap();
            assert!(p.parent().unwrap().join(ziel).is_file(), "{}: Link {ziel} fehlt", p.display());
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
    let h = fs::read_to_string(wurzel().join("docs/handbuch/schalter.md")).unwrap();
    for n in &namen {
        assert!(h.contains(&format!("`{n}")), "{n} fehlt in docs/handbuch/schalter.md");
    }
}

#[test]
fn jeder_befehl_steht_im_handbuch() {
    let h = handbuch_text();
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
