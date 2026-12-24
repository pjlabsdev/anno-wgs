//! Meldungen des Programms: Englisch als Vorgabe, Deutsch mit ANNO_LANG=de oder LANG.

use std::process::Command;

fn meldung(args: &[&str], anno: Option<&str>, lang: Option<&str>) -> String {
    let mut c = Command::new(env!("CARGO_BIN_EXE_anno-wgs"));
    c.args(args).env_remove("ANNO_LANG").env_remove("LANG");
    if let Some(v) = anno {
        c.env("ANNO_LANG", v);
    }
    if let Some(v) = lang {
        c.env("LANG", v);
    }
    let o = c.output().unwrap();
    String::from_utf8([o.stdout, o.stderr].concat()).unwrap()
}

#[test]
fn englisch_ist_vorgabe_und_deutsch_waehlbar() {
    let ordner = env!("CARGO_MANIFEST_DIR");
    let faelle: &[(&[&str], &str, &str)] = &[
        (&[], "Usage:", "Aufruf:"),
        (&["quatsch"], "Usage:", "Aufruf:"),
        (&["pack", "list"], "data pack", "Datenpaket"),
        (&["pack", "check", "gibt-es-nicht"], "pack folder not found", "Paketordner nicht gefunden"),
        (&["annotate", "--threads", "x"], "a number from 1", "eine Zahl ab 1"),
        (&["annotate", "--rules", "7"], "allowed are 116 and 105", "erlaubt sind 116 und 105"),
        (&["annotate"], "are required", "sind nötig"),
        (&["annotate", "--gtf", ordner, "--fasta", ordner, "-i", ordner, "-o", "x.vcf"], "is a folder, not a file", "ist ein Ordner, keine Datei"),
    ];
    for (args, en, de) in faelle {
        for (anno, lang) in [(None, None), (None, Some("en_US.UTF-8")), (None, Some("C")), (Some("en"), Some("de_AT.UTF-8"))] {
            let t = meldung(args, anno, lang);
            assert!(t.contains(en) && !t.contains(de), "{args:?} {anno:?} {lang:?}: {t}");
            assert!(!t.contains(['ä', 'ö', 'ü', 'ß']) && !t.contains("zu tun"), "{args:?}: {t}");
        }
        for (anno, lang) in [(Some("de"), None), (Some("de"), Some("en_US.UTF-8")), (None, Some("de_AT.UTF-8"))] {
            let t = meldung(args, anno, lang);
            assert!(t.contains(de) && !t.contains("what to do"), "{args:?} {anno:?} {lang:?}: {t}");
        }
    }
}

/// Protokoll (Schalter, Fehlertexte) ist englisch, jeder Fehlercode hat beide Sprachen.
#[test]
fn protokoll_texte_sind_englisch() {
    let umlaut = |t: &str| t.contains(['ä', 'ö', 'ü', 'ß', 'Ä', 'Ö', 'Ü']);
    for (k, v) in anno_wgs::protokoll::SCHALTER {
        assert!(!v.is_empty() && !umlaut(v), "{k}: {v}");
    }
    for c in anno_wgs::fehler::CODES {
        assert!(c.en.iter().all(|t| !t.is_empty() && !umlaut(t)) && !c.tun.is_empty(), "{}", c.code);
    }
}
