//! `paket laden` gegen einen kleinen HTTP-Server: Stücke, Fortsetzen nach
//! Verbindungsabbruch, verfälschte Übertragung, vorhandene Dateien, Fehlercodes.

use anno_wgs::laden::{beschreiben, laden, zustand, Datei, Manifest, Zustand};
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// Wie der Server die erste Anfrage nach einer Datei stört.
#[derive(Clone, Copy, PartialEq)]
enum Stoerung {
    /// Verbindung nach der Hälfte der Bytes schließen
    Abbruch,
    /// ein Byte ändern
    Falsch,
    /// jede Anfrage verfälschen
    ImmerFalsch,
}

type Anfragen = Arc<Mutex<Vec<(String, u64)>>>;

fn server(dateien: HashMap<String, Vec<u8>>, stoerung: HashMap<String, Stoerung>) -> (String, Anfragen) {
    let l = TcpListener::bind("127.0.0.1:0").unwrap();
    let adresse = format!("http://{}", l.local_addr().unwrap());
    let anfragen: Anfragen = Default::default();
    let log = anfragen.clone();
    std::thread::spawn(move || {
        for s in l.incoming() {
            let Ok(mut s) = s else { continue };
            let mut r = BufReader::new(s.try_clone().unwrap());
            let mut zeile = String::new();
            if r.read_line(&mut zeile).unwrap_or(0) == 0 {
                continue;
            }
            let name = zeile.split(' ').nth(1).unwrap_or("/").trim_start_matches('/').to_string();
            let mut ab = 0u64;
            loop {
                let mut h = String::new();
                if r.read_line(&mut h).unwrap_or(0) == 0 || h.trim().is_empty() {
                    break;
                }
                if let Some(x) = h.to_lowercase().strip_prefix("range: bytes=") {
                    ab = x.trim().trim_end_matches('-').parse().unwrap();
                }
            }
            let erste = !log.lock().unwrap().iter().any(|(n, _)| *n == name);
            log.lock().unwrap().push((name.clone(), ab));
            let Some(d) = dateien.get(&name) else {
                let _ = s.write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n");
                continue;
            };
            let mut teil = d[ab as usize..].to_vec();
            let st = stoerung.get(&name).copied().filter(|&x| erste || x == Stoerung::ImmerFalsch);
            if matches!(st, Some(Stoerung::Falsch | Stoerung::ImmerFalsch)) {
                teil[0] ^= 1;
            }
            let kopf = if ab > 0 { format!("206 Partial Content\r\nContent-Range: bytes {ab}-{}/{}", d.len() - 1, d.len()) } else { "200 OK".into() };
            let _ = s.write_all(format!("HTTP/1.1 {kopf}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n", teil.len()).as_bytes());
            let bis = if st == Some(Stoerung::Abbruch) { teil.len() / 2 } else { teil.len() };
            let _ = s.write_all(&teil[..bis]);
        }
    });
    (adresse, anfragen)
}

fn ordner(name: &str) -> PathBuf {
    std::env::set_var("ANNO_LADEN_PAUSE_MS", "1");
    let d = std::env::temp_dir().join(format!("anno laden {name} {}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Zwei Dateien, die zweite in drei Stücken; Manifest, Quelldaten je Adresse, Inhalte.
fn paket(d: &Path) -> (Manifest, HashMap<String, Vec<u8>>, Vec<Vec<u8>>) {
    let inhalt = |n: usize, k: u32| (0..n as u32).map(|i| (i.wrapping_mul(2_654_435_761).wrapping_add(k) >> 13) as u8).collect::<Vec<u8>>();
    let (a, b) = (inhalt(70_000, 1), inhalt(250_000, 2));
    let mut dateien = vec![];
    let mut netz = HashMap::new();
    for (name, x) in [("klein.agp", &a), ("gross.agp", &b)] {
        let p = d.join(format!("quelle-{name}"));
        std::fs::write(&p, x).unwrap();
        let (bytes, sha256, teile) = beschreiben(&p, name, 100_000).unwrap();
        if teile.is_empty() {
            netz.insert(name.to_string(), x.clone());
        }
        let mut ab = 0;
        for t in &teile {
            netz.insert(t.name.clone(), x[ab..ab + t.bytes as usize].to_vec());
            ab += t.bytes as usize;
        }
        dateien.push(Datei { name: name.into(), gruppe: "basis".into(), bytes, sha256, stand: "Test".into(), lizenz: "frei".into(), url: None, teile });
    }
    assert_eq!(dateien[1].teile.len(), 3);
    (Manifest { version: "t".into(), quelle: String::new(), dateien }, netz, vec![a, b])
}

fn vollstaendig(z: &Path, m: &Manifest, soll: &[Vec<u8>]) {
    for (d, s) in m.dateien.iter().zip(soll) {
        assert!(std::fs::read(z.join(&d.name)).unwrap() == *s, "{}", d.name);
    }
    let n = std::fs::read_dir(z).unwrap().count();
    assert_eq!(n, m.dateien.len(), "Reste im Ordner");
}

#[test]
fn laden_mit_abbruch_und_falschem_byte() {
    let d = ordner("stoerung");
    let (m, netz, soll) = paket(&d);
    let st = HashMap::from([("klein.agp".to_string(), Stoerung::Falsch), ("gross.agp.02".to_string(), Stoerung::Abbruch)]);
    let (url, anfragen) = server(netz, st);
    let z = d.join("paket");
    laden(&m, &url, &z, false, false, false).unwrap();
    vollstaendig(&z, &m, &soll);
    // nach dem Abbruch ging es mitten im Stück weiter, nicht von vorn
    let v: Vec<u64> = anfragen.lock().unwrap().iter().filter(|x| x.0 == "gross.agp.02").map(|x| x.1).collect();
    assert_eq!(v, [0, 50_000]);
    // zweiter Lauf: alles da, keine neue Anfrage
    let vorher = anfragen.lock().unwrap().len();
    let r = laden(&m, &url, &z, false, false, false).unwrap();
    assert!(r.iter().all(|x| x.1 == Zustand::Gut));
    assert_eq!(anfragen.lock().unwrap().len(), vorher);
    std::fs::remove_dir_all(&d).unwrap();
}

/// Ein abgebrochener Lauf: ein ganzes Stück und ein halb angehängtes in `.laden`.
#[test]
fn fortsetzen_aus_frueherem_lauf() {
    let d = ordner("fort");
    let (m, netz, soll) = paket(&d);
    let (url, anfragen) = server(netz.clone(), HashMap::new());
    let z = d.join("paket");
    std::fs::create_dir_all(&z).unwrap();
    std::fs::write(z.join("gross.agp.laden"), &soll[1][..130_000]).unwrap();
    std::fs::write(z.join("gross.agp.02.laden"), &netz["gross.agp.02"][..70_000]).unwrap();
    laden(&m, &url, &z, false, false, false).unwrap();
    vollstaendig(&z, &m, &soll);
    let v: Vec<(String, u64)> = anfragen.lock().unwrap().iter().filter(|x| x.0.starts_with("gross")).cloned().collect();
    assert_eq!(v, [("gross.agp.02".to_string(), 70_000), ("gross.agp.03".to_string(), 0)]);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn fehler_und_vorhandene_dateien() {
    let d = ordner("fehler");
    let (m, mut netz, soll) = paket(&d);
    let z = d.join("paket");
    let (url, _) = server(netz.clone(), HashMap::from([("klein.agp".to_string(), Stoerung::ImmerFalsch)]));
    assert_eq!(laden(&m, &url, &z, false, false, false).unwrap_err().0, "NW-E018");
    assert!(!z.join("klein.agp").exists());
    netz.remove("gross.agp.03");
    let (url, _) = server(netz.clone(), HashMap::new());
    assert_eq!(laden(&m, &url, &z, false, false, false).unwrap_err().0, "NW-E017");
    assert!(!z.join("gross.agp").exists());
    // eine abweichende Datei wird nicht ungefragt überschrieben
    std::fs::write(z.join("klein.agp"), b"anders").unwrap();
    let (url, _) = server(paket(&d).1, HashMap::new());
    assert_eq!(laden(&m, &url, &z, false, false, false).unwrap_err().0, "NW-E018");
    assert_eq!(std::fs::read(z.join("klein.agp")).unwrap(), b"anders");
    laden(&m, &url, &z, false, false, true).unwrap();
    vollstaendig(&z, &m, &soll);
    // schnell prüft nur die Größe
    let mut x = soll[0].clone();
    x[9] ^= 1;
    std::fs::write(z.join("klein.agp"), &x).unwrap();
    assert_eq!(zustand(&z, &m.dateien[0], true).unwrap(), Zustand::Gut);
    assert_eq!(zustand(&z, &m.dateien[0], false).unwrap(), Zustand::Anders);
    std::fs::remove_dir_all(&d).unwrap();
}

/// Lokaler Ordner als Quelle (Stücke auf einer Platte).
#[test]
fn laden_aus_ordner() {
    let d = ordner("lokal");
    let (m, netz, soll) = paket(&d);
    let q = d.join("quelle");
    std::fs::create_dir_all(&q).unwrap();
    for (n, x) in &netz {
        std::fs::write(q.join(n), x).unwrap();
    }
    let z = d.join("paket");
    laden(&m, q.to_str().unwrap(), &z, false, false, false).unwrap();
    vollstaendig(&z, &m, &soll);
    std::fs::remove_dir_all(&d).unwrap();
}

/// `paket clinvar` aus einer VCF, `paket pruefen --json` und falsches Build am Programm.
#[test]
fn clinvar_und_pruefen() {
    let d = ordner("clinvar");
    let vcf = d.join("clinvar.vcf");
    let text = |b: &str| format!("##fileformat=VCFv4.1\n##fileDate=2026-12-20\n##reference={b}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n21\t44300010\t17\tA\tG\t.\t.\tCLNSIG=Pathogenic\n");
    let z = d.join("paket");
    let lauf = |a: &[&str]| std::process::Command::new(env!("CARGO_BIN_EXE_anno-wgs")).arg("paket").args(a).output().unwrap();
    let (zs, vs) = (z.to_str().unwrap(), vcf.to_str().unwrap());
    std::fs::write(&vcf, text("GRCh37")).unwrap();
    let o = lauf(&["clinvar", zs, "--quelle", vs]);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("NW-E016"));
    std::fs::write(&vcf, text("GRCh38")).unwrap();
    let o = lauf(&["clinvar", zs, "--quelle", vs]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let mut t = anno_wgs::tabelle::Tabelle::open(z.join("clinvar.awt").to_str().unwrap()).unwrap();
    assert_eq!(t.suche("chr21", 44300010, b"A", b"G").unwrap().len(), 1);
    let o = lauf(&["pruefen", zs, "--schnell", "--json"]);
    assert_eq!(o.status.code(), Some(1));
    let v: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(v["complete"], false);
    assert!(v["missing"].as_array().unwrap().iter().any(|x| x == "gnomad.agp"));
    assert!(v["files"].as_array().unwrap().iter().any(|x| x["name"] == "clinvar.awt" && x["state"] == "own_version"));
    assert!(v["bytes_needed"].as_u64() > v["bytes_present"].as_u64());
    std::fs::remove_dir_all(&d).unwrap();
}
