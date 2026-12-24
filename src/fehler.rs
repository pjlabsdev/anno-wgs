//! Feste Fehlercodes. Jeder Weg, auf dem ein Lauf mit Fehler endet, hat hier einen
//! Code mit Was, üblicher Ursache und was zu tun ist. Ein Code ändert nie seine
//! Bedeutung; neue Fälle bekommen neue Nummern. docs/handbuch/fehler.md beschreibt
//! jeden Code (ein Test prüft das).

pub struct Code {
    pub code: &'static str,
    pub was: &'static str,
    pub ursache: &'static str,
    pub tun: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "NW-E001", was: "falscher Aufruf", ursache: "Argument fehlt, unbekannte Option oder ungültiger Wert", tun: "anno-wgs ohne Argumente zeigt die Aufrufzeilen; das Handbuch beschreibt jede Option" },
    Code { code: "NW-E010", was: "Eingabedatei fehlt", ursache: "VCF, GTF, FASTA oder Paketdatei gibt es unter dem Pfad nicht", tun: "Pfad prüfen; Pfade mit Leerzeichen in Anführungszeichen setzen" },
    Code { code: "NW-E011", was: "Eingabedatei leer", ursache: "Datei mit Größe 0, meist ein abgebrochener Download oder Kopiervorgang", tun: "Datei neu laden oder kopieren" },
    Code { code: "NW-E012", was: "Ordner statt Datei", ursache: "an einer Stelle, die eine Datei erwartet, steht ein Ordner (oder umgekehrt bei --paket)", tun: "die Datei im Ordner angeben; --paket erwartet den Paketordner" },
    Code { code: "NW-E013", was: "Datenpaket unvollständig", ursache: "im Paketordner fehlt eine Datei, etwa die Transkriptdatei (*.gtf.gz)", tun: "anno-wgs paket laden ORDNER (für GRCh37 mit --grch37) oder --gtf angeben" },
    Code { code: "NW-E014", was: "Eingabe oder Paket beschädigt", ursache: "ungültiges VCF/BCF, falsches Paketformat oder abgeschnittene Datei", tun: "Datei neu laden; ein Paket mit anno-wgs-paket pruefen prüfen" },
    Code { code: "NW-E015", was: "Lesen oder Schreiben fehlgeschlagen", ursache: "Datenträger getrennt, Netzlaufwerk weg oder Platte voll", tun: "Datenträger verbinden oder auf eine lokale Platte mit freiem Platz kopieren und neu starten" },
    Code { code: "NW-E016", was: "Genome-Build nicht unterstützt", ursache: "VCF oder FASTA liegen weder auf GRCh38 noch auf GRCh37, mischen Contigs zweier Builds oder gehören zu verschiedenen Builds", tun: "VCF und Referenz desselben Builds (GRCh38 oder GRCh37) angeben; andere Builds zuerst umrechnen" },
    Code { code: "NW-E017", was: "Datenpaket lässt sich nicht laden", ursache: "keine Verbindung, Quelle ohne diese Datei, oder weder curl noch wget vorhanden", tun: "Verbindung prüfen und denselben Befehl noch einmal starten (er setzt fort); mit --quelle geht auch ein lokaler Ordner" },
    Code { code: "NW-E018", was: "Paketdatei passt nicht zum Manifest", ursache: "beschädigte Übertragung, veraltete oder veränderte Datei im Paketordner", tun: "anno-wgs paket laden ORDNER --ersetzen lädt die Datei neu" },
    Code { code: "NW-E020", was: "Ergebnis lässt sich nicht schreiben", ursache: "Ausgabeordner fehlt oder ist schreibgeschützt", tun: "einen beschreibbaren Ordner mit freiem Platz für -o wählen" },
    Code { code: "NW-E021", was: "Protokoll nicht lesbar", ursache: "anno-wgs diag findet PREFIX.log.jsonl oder PREFIX.log.txt nicht", tun: "das Präfix der Ausgabe eines Laufs angeben (aus.vcf.gz → aus)" },
    Code { code: "NW-E099", was: "interner Fehler", ursache: "ein Zustand, den das Programm nicht erwartet (ein Programmfehler)", tun: "das Diagnosepaket (anno-wgs diag PREFIX) mit einer Beschreibung an den Issue-Tracker schicken" },
];

pub fn finden(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// Lauf beenden: Meldung mit Code und was zu tun ist auf stderr, Ereignis im
/// Protokoll, Rückgabewert 1 (2 bei falschem Aufruf).
pub fn abbruch(code: &str, msg: &str) -> ! {
    eprintln!("anno-wgs: Fehler {code}: {msg}");
    if let Some(c) = finden(code) {
        eprintln!("  zu tun: {}", c.tun);
    }
    crate::protokoll::fehler(code, msg);
    crate::protokoll::schluss(false, vec![]);
    std::process::exit(if code == "NW-E001" { 2 } else { 1 })
}

/// Ein I/O-Fehler des Laufs bekommt seinen Code nach Art.
pub fn code_fuer(e: &std::io::Error) -> &'static str {
    use std::io::ErrorKind as K;
    match e.kind() {
        K::NotFound => "NW-E010",
        K::InvalidData | K::UnexpectedEof => "NW-E014",
        K::PermissionDenied => "NW-E020",
        K::Unsupported => "NW-E016",
        _ => "NW-E015",
    }
}

/// Panics werden zu NW-E099 mit ihrer Stelle im Code, im Protokoll und auf stderr.
pub fn panik_haken() {
    let vorher = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let wo = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::protokoll::fehler("NW-E099", &format!("{msg} bei {wo}"));
        vorher(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_eindeutig_und_im_handbuch() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/handbuch/fehler.md")).unwrap();
        let mut gesehen = std::collections::HashSet::new();
        for c in CODES {
            assert!(gesehen.insert(c.code), "{} doppelt", c.code);
            assert!(doc.contains(&format!("## {}", c.code)), "{} fehlt in docs/handbuch/fehler.md", c.code);
        }
    }

    /// Jeder Code im Quelltext steht in der Tabelle.
    #[test]
    fn codes_im_quelltext_bekannt() {
        fn alle(d: &std::path::Path, v: &mut Vec<std::path::PathBuf>) {
            for e in std::fs::read_dir(d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    alle(&p, v);
                } else if p.extension().is_some_and(|x| x == "rs") {
                    v.push(p);
                }
            }
        }
        let mut v = vec![];
        alle(std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/src")), &mut v);
        for p in v {
            let s = std::fs::read_to_string(&p).unwrap();
            for (i, _) in s.match_indices("\"NW-E") {
                let code = &s[i + 1..(i + 8).min(s.len())];
                if code[4..].bytes().all(|b| b.is_ascii_digit()) {
                    assert!(finden(code).is_some(), "{code} in {} fehlt in CODES", p.display());
                }
            }
        }
    }
}
