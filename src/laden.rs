//! Datenpaket holen und prüfen: `anno-wgs paket laden|pruefen|liste|clinvar`.
//!
//! Das eingebaute Manifest (pakete/manifest.json) nennt jede Datei mit Größe,
//! SHA-256, Stand und Lizenz. Große Dateien liegen in Stücken unter 2 GB (Grenze je
//! Datei an einem GitHub-Release). Jedes Stück wird unter vorläufigem Namen geladen,
//! geprüft und angehängt; erst die ganze, geprüfte Datei bekommt ihren Namen. Ein
//! abgebrochener Lauf setzt am letzten Byte fort. Geladen wird in Rust
//! (src/netz.rs), mit ANNO_LADEN_RUST=0 über curl oder wget. Übertragen werden nur öffentliche Paketdateien,
//! nie Daten des Nutzers.

use crate::txt;
use crate::protokoll::{self as pr, J};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::io::{self, IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// Manifest dieser Programmversion.
pub const MANIFEST: &str = include_str!("../pakete/manifest.json");
pub const SCHEMA: &str = "anno-wgs.manifest.v1";
/// Aktuelles ClinVar (NCBI, wöchentlich neu).
pub const CLINVAR_URL: &str = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz";
const VERSUCHE: u32 = 5;

#[derive(Clone, Debug)]
pub struct Teil {
    pub name: String,
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Clone, Debug)]
pub struct Datei {
    pub name: String,
    /// "basis", "rsid" oder "grch37"
    pub gruppe: String,
    pub bytes: u64,
    pub sha256: String,
    pub stand: String,
    pub lizenz: String,
    /// feste Adresse, wenn die Datei nicht mit dem Paket verteilt wird
    pub url: Option<String>,
    /// Stücke in Reihenfolge; leer: die Datei am Stück
    pub teile: Vec<Teil>,
}

#[derive(Clone, Debug)]
pub struct Manifest {
    pub version: String,
    pub quelle: String,
    pub dateien: Vec<Datei>,
}

/// Fehler mit seinem Code (src/fehler.rs).
#[derive(Debug)]
pub struct Fehler(pub &'static str, pub String);

impl From<io::Error> for Fehler {
    fn from(e: io::Error) -> Self {
        Fehler(if e.kind() == io::ErrorKind::PermissionDenied { "NW-E020" } else { "NW-E015" }, e.to_string())
    }
}

fn ungueltig(was: &str) -> Fehler {
    Fehler("NW-E014", format!("Manifest: {was}"))
}

impl Manifest {
    pub fn lesen(text: &str) -> Result<Manifest, Fehler> {
        let v: Value = serde_json::from_str(text).map_err(|e| ungueltig(&e.to_string()))?;
        if v["schema"] != SCHEMA {
            return Err(ungueltig(&txt!("schema is not {SCHEMA}", "schema ist nicht {SCHEMA}")));
        }
        let s = |v: &Value, k: &str| v[k].as_str().map(String::from).ok_or_else(|| ungueltig(&txt!("{k} is missing", "{k} fehlt")));
        // Namen kommen in Pfade: nur einfache Dateinamen
        let name = |v: &Value| {
            let n = s(v, "name")?;
            let gut = !n.is_empty() && !n.starts_with('.') && n.bytes().all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b));
            if gut { Ok(n) } else { Err(ungueltig(&txt!("invalid file name {n:?}", "ungültiger Dateiname {n:?}"))) }
        };
        let summe = |v: &Value| {
            let h = s(v, "sha256")?;
            if h.len() == 64 && h.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)) { Ok(h) } else { Err(ungueltig(&txt!("invalid sha256", "sha256 ungültig"))) }
        };
        let groesse = |v: &Value| v["bytes"].as_u64().filter(|&n| n > 0).ok_or_else(|| ungueltig(&txt!("bytes is missing", "bytes fehlt")));
        let mut dateien = vec![];
        for d in v["files"].as_array().ok_or_else(|| ungueltig(&txt!("files is missing", "files fehlt")))? {
            let mut teile = vec![];
            for t in d["parts"].as_array().unwrap_or(&vec![]) {
                teile.push(Teil { name: name(t)?, bytes: groesse(t)?, sha256: summe(t)? });
            }
            let bytes = groesse(d)?;
            if !teile.is_empty() && teile.iter().map(|t| t.bytes).sum::<u64>() != bytes {
                return Err(ungueltig(&txt!("parts do not add up to the file size", "Stücke ergeben nicht die Dateigröße")));
            }
            dateien.push(Datei { name: name(d)?, gruppe: s(d, "group")?, bytes, sha256: summe(d)?, stand: s(d, "release")?, lizenz: s(d, "license")?, url: d["url"].as_str().map(String::from), teile });
        }
        Ok(Manifest { version: s(&v, "version")?, quelle: s(&v, "source")?, dateien })
    }

    pub fn eingebaut() -> Manifest {
        Manifest::lesen(MANIFEST).expect("eingebautes Manifest")
    }

    pub fn auswahl(&self, rsid: bool, grch37: bool) -> Vec<&Datei> {
        self.dateien.iter().filter(|d| match d.gruppe.as_str() { "rsid" => rsid, "grch37" => grch37, _ => true }).collect()
    }
}

fn hex(h: impl AsRef<[u8]>) -> String {
    h.as_ref().iter().map(|b| format!("{b:02x}")).collect()
}

/// SHA-256 einer Datei; `anhaengen` schreibt die gelesenen Bytes zugleich weiter.
pub fn sha256(p: &Path, mut anhaengen: Option<&mut std::fs::File>) -> io::Result<String> {
    let mut f = std::fs::File::open(p)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 4 << 20];
    loop {
        let k = f.read(&mut buf)?;
        if k == 0 {
            return Ok(hex(h.finalize()));
        }
        h.update(&buf[..k]);
        if let Some(z) = anhaengen.as_deref_mut() {
            z.write_all(&buf[..k])?;
        }
    }
}

fn laenge(p: &Path) -> u64 {
    std::fs::metadata(p).map(|m| m.len()).unwrap_or(0)
}

fn gb(n: u64) -> String {
    let s = if n >= 100_000_000 { format!("{:.2} GB", n as f64 / 1e9) } else { format!("{:.1} MB", n as f64 / 1e6) };
    if crate::sprache::deutsch() { s.replace('.', ",") } else { s }
}

/// Fortschritt über alle Dateien: Zeile auf stderr und Ereignis im Protokoll.
struct Anzeige {
    gesamt: u64,
    fertig: u64,
    /// beim Start schon vorhanden: zählt nicht für die Restzeit
    vorher: u64,
    t: Instant,
    protokoll: Option<Instant>,
    zehntel: u64,
}

impl Anzeige {
    fn zeigen(&mut self, name: &str, teil: u64) {
        let n = (self.fertig + teil).min(self.gesamt);
        let neu = n.saturating_sub(self.vorher);
        let s = self.t.elapsed().as_secs_f64();
        let rate = neu as f64 / s.max(0.001);
        let rest = (neu > 0).then(|| (self.gesamt - n) as f64 / rate);
        let zeile = txt!("{:5.1} %  {} of {}  {:.0} MB/s{}  {name}", "{:5.1} %  {} von {}  {:.0} MB/s{}  {name}", 100.0 * n as f64 / self.gesamt.max(1) as f64, gb(n), gb(self.gesamt), rate / 1e6, rest.map(|r| txt!("  {}:{:02} min left", "  noch {}:{:02} min", r as u64 / 60, r as u64 % 60)).unwrap_or_default());
        if io::stderr().is_terminal() {
            eprint!("\r\x1b[K{zeile}");
        } else if n * 10 / self.gesamt.max(1) > self.zehntel {
            self.zehntel = n * 10 / self.gesamt.max(1);
            eprintln!("{zeile}");
        }
        if self.protokoll.is_none_or(|t| t.elapsed() > Duration::from_secs(5)) {
            self.protokoll = Some(Instant::now());
            pr::ereignis(
                "progress",
                vec![("step", J::s("pack_download")), ("done", J::U(n)), ("total", J::U(self.gesamt)), ("eta_s", rest.map_or(J::N, J::F)), ("values", J::o(vec![("file", J::s(name))]))],
                &zeile,
            );
        }
    }
    fn ende(&self) {
        if io::stderr().is_terminal() {
            eprint!("\r\x1b[K");
        }
    }
}

fn ist_url(q: &str) -> bool {
    ["https://", "http://"].iter().any(|p| q.starts_with(p))
}

/// Ein Versuch, `adresse` nach `ziel` zu laden; vorhandene Bytes werden fortgesetzt.
/// `Err` nennt den Grund als Text.
fn holen(adresse: &str, ziel: &Path, mut takt: impl FnMut(u64)) -> Result<(), Fehler> {
    let schreibfehler = || Fehler("NW-E015", txt!("{} cannot be written (disk full?)", "{} lässt sich nicht schreiben (Platte voll?)", ziel.display()));
    if !ist_url(adresse) {
        // lokaler Ordner als Quelle: kopieren
        let p = Path::new(adresse.strip_prefix("file://").unwrap_or(adresse));
        let mut e = std::fs::File::open(p).map_err(|e| Fehler("NW-E017", format!("{}: {e}", p.display())))?;
        let mut a = std::fs::File::create(ziel)?;
        let mut buf = vec![0u8; 4 << 20];
        let mut n = 0u64;
        loop {
            let k = e.read(&mut buf)?;
            if k == 0 {
                return Ok(());
            }
            a.write_all(&buf[..k])?;
            n += k as u64;
            takt(n);
        }
    }
    if crate::netz::eigener_weg() {
        return crate::netz::holen(adresse, ziel, &mut takt).map_err(|e| match e {
            crate::netz::Fehler::Schreiben => schreibfehler(),
            crate::netz::Fehler::Netz(s) => Fehler("NW-E017", format!("{adresse}: {s}")),
        });
    }
    let curl = if cfg!(windows) { "curl.exe" } else { "curl" };
    let mut c = Command::new(curl);
    // Abbruch, wenn eine Minute lang weniger als 1 kB/s ankommt; dann neuer Versuch
    c.args(["-fsSL", "--connect-timeout", "30", "--speed-limit", "1000", "--speed-time", "60", "-C", "-", "-o"]).arg(ziel).arg("--").arg(adresse);
    let mut programm = "curl";
    let start = |c: &mut Command| c.stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::piped()).spawn();
    let mut kind = match start(&mut c) {
        Ok(k) => k,
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            programm = "wget";
            let mut w = Command::new("wget");
            w.args(["-q", "-c", "--timeout=60", "--tries=1", "-O"]).arg(ziel).arg("--").arg(adresse);
            start(&mut w).map_err(|_| Fehler("NW-E017", txt!("neither curl nor wget found", "weder curl noch wget gefunden")))?
        }
        Err(e) => return Err(Fehler("NW-E017", format!("curl: {e}"))),
    };
    // stderr nebenher lesen, sonst könnte das Kind an einer vollen Leitung hängen
    let mut rohr = kind.stderr.take().unwrap();
    let text = std::thread::spawn(move || {
        let mut s = vec![];
        let _ = rohr.read_to_end(&mut s);
        String::from_utf8_lossy(&s).trim().to_string()
    });
    let mut pause = 20;
    let status = loop {
        if let Some(s) = kind.try_wait()? {
            break s;
        }
        std::thread::sleep(Duration::from_millis(pause));
        pause = (pause * 2).min(500);
        takt(laenge(ziel));
    };
    let text = text.join().unwrap_or_default();
    match (programm, status.code()) {
        (_, Some(0)) => Ok(()),
        ("curl", Some(23)) | ("wget", Some(3)) => Err(schreibfehler()),
        (p, c) => Err(Fehler("NW-E017", format!("{adresse}: {}", if text.is_empty() { txt!("{p} ended with {c:?}", "{p} endete mit {c:?}") } else { text }))),
    }
}

/// Ein Stück unter `ziel` laden und prüfen, mit Wiederholung und Fortsetzen.
fn stueck(adresse: &str, ziel: &Path, bytes: u64, summe: &str, an: &mut Anzeige, name: &str) -> Result<(), Fehler> {
    let mut letzter = Fehler("NW-E017", String::new());
    let mut verworfen = 0;
    for v in 0..VERSUCHE {
        if v > 0 {
            pr::warnung("pack_download", &format!("{name}: {}; attempt {} of {VERSUCHE}", letzter.1, v + 1));
            std::thread::sleep(Duration::from_millis(wartezeit(v)));
        }
        if laenge(ziel) > bytes {
            std::fs::remove_file(ziel)?;
        }
        if laenge(ziel) < bytes {
            match holen(adresse, ziel, |n| an.zeigen(name, n)) {
                Ok(()) => {}
                // Platte voll, Quelle ohne Datei: Wiederholen hilft nicht
                Err(e) if e.0 != "NW-E017" || !ist_url(adresse) || e.1.contains(" 404") || e.1.contains(" 403") => return Err(e),
                Err(e) => {
                    letzter = e;
                    continue;
                }
            }
        }
        if laenge(ziel) < bytes {
            letzter = Fehler("NW-E017", txt!("{name}: only {} of {bytes} bytes arrived", "{name}: nur {} von {bytes} Bytes angekommen", laenge(ziel)));
            continue;
        }
        if laenge(ziel) == bytes && sha256(ziel, None)? == summe {
            return Ok(());
        }
        std::fs::remove_file(ziel)?;
        letzter = Fehler("NW-E018", txt!("{name}: SHA-256 or size does not match the manifest", "{name}: SHA-256 oder Größe passt nicht zum Manifest"));
        verworfen += 1;
        if verworfen == 2 {
            break;
        }
    }
    Err(letzter)
}

/// Pause vor Versuch v (Millisekunden): 1, 2, 4, 8 s; ANNO_LADEN_PAUSE_MS setzt den Anfang.
fn wartezeit(v: u32) -> u64 {
    std::env::var("ANNO_LADEN_PAUSE_MS").ok().and_then(|x| x.parse::<u64>().ok()).unwrap_or(1000) << (v - 1)
}

/// Zustand einer Datei im Paketordner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Zustand {
    Gut,
    Fehlt,
    /// andere Größe oder Prüfsumme
    Anders,
    /// eigene ClinVar-Fassung (`paket clinvar`), lesbar
    Eigen,
}

impl Zustand {
    pub fn text(self) -> &'static str {
        match self {
            Zustand::Gut => "ok",
            Zustand::Fehlt => "missing",
            Zustand::Anders => "mismatch",
            Zustand::Eigen => "own_version",
        }
    }
}

/// `schnell`: nur die Größe vergleichen.
pub fn zustand(ordner: &Path, d: &Datei, schnell: bool) -> io::Result<Zustand> {
    let p = ordner.join(&d.name);
    if !p.is_file() {
        return Ok(Zustand::Fehlt);
    }
    if laenge(&p) == d.bytes && (schnell || sha256(&p, None)? == d.sha256) {
        return Ok(Zustand::Gut);
    }
    if d.name == "clinvar.awt" && laenge(&p) != d.bytes && crate::tabelle::Tabelle::open(&p.to_string_lossy()).is_ok() {
        return Ok(Zustand::Eigen);
    }
    Ok(Zustand::Anders)
}

fn mit(p: &Path, endung: &str) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(endung);
    PathBuf::from(s)
}

/// Eine Datei holen: Stücke laden, prüfen, anhängen, ganze Datei prüfen, umbenennen.
fn datei(quelle: &str, ordner: &Path, d: &Datei, an: &mut Anzeige) -> Result<(), Fehler> {
    let ziel = ordner.join(&d.name);
    let vorl = mit(&ziel, ".laden");
    let adresse = |n: &str| if ist_url(quelle) { format!("{}/{n}", quelle.trim_end_matches('/')) } else { Path::new(quelle).join(n).to_string_lossy().into_owned() };
    if d.teile.is_empty() {
        // eine lokale Quelle gilt auch für Dateien mit eigener Adresse, wenn sie dort liegen
        let a = match &d.url {
            Some(u) if ist_url(quelle) || !Path::new(quelle).join(&d.name).is_file() => u.clone(),
            _ => adresse(&d.name),
        };
        stueck(&a, &vorl, d.bytes, &d.sha256, an, &d.name)?;
    } else {
        // Länge von .laden: ganze Stücke behalten, ein halb angehängtes abschneiden
        let (mut ab, mut stand) = (0, 0u64);
        while ab < d.teile.len() && stand + d.teile[ab].bytes <= laenge(&vorl) {
            stand += d.teile[ab].bytes;
            ab += 1;
        }
        // Kein append(true): Windows verweigert set_len darauf (Zugriff verweigert).
        let mut f = std::fs::OpenOptions::new().create(true).write(true).truncate(false).open(&vorl)?;
        f.set_len(stand)?;
        io::Seek::seek(&mut f, io::SeekFrom::End(0))?;
        an.fertig += stand;
        for t in &d.teile[ab..] {
            let tp = ordner.join(format!("{}.laden", t.name));
            stueck(&adresse(&t.name), &tp, t.bytes, &t.sha256, an, &t.name)?;
            sha256(&tp, Some(&mut f))?;
            f.sync_all()?;
            std::fs::remove_file(&tp)?;
            an.fertig += t.bytes;
        }
        an.fertig -= d.bytes;
        drop(f);
        if laenge(&vorl) != d.bytes || sha256(&vorl, None)? != d.sha256 {
            std::fs::remove_file(&vorl)?;
            return Err(Fehler("NW-E018", txt!("{}: the joined file does not match the manifest", "{}: zusammengesetzte Datei passt nicht zum Manifest", d.name)));
        }
    }
    std::fs::OpenOptions::new().write(true).open(&vorl)?.sync_all()?;
    std::fs::rename(&vorl, &ziel)?;
    an.fertig += d.bytes;
    Ok(())
}

/// Stand und Lizenz einer benutzten Paketdatei: aus dem Manifest, wenn die Größe passt,
/// sonst aus der Beilage `<datei>.stand.json` (`paket clinvar`), sonst unbekannt.
pub fn stand(p: &str) -> J {
    let pfad = Path::new(p);
    let name = pfad.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let n = laenge(pfad);
    let (s, l) = Manifest::eingebaut()
        .dateien
        .into_iter()
        .find(|d| d.bytes == n)
        .map(|d| (Some(d.stand), Some(d.lizenz)))
        .or_else(|| {
            let v: Value = serde_json::from_str(&std::fs::read_to_string(mit(pfad, ".stand.json")).ok()?).ok()?;
            (v["bytes"] == n).then(|| (v["release"].as_str().map(String::from), v["license"].as_str().map(String::from)))
        })
        .unwrap_or((None, None));
    J::o(vec![("name", J::s(name)), ("release", J::opt(s.as_deref())), ("license", J::opt(l.as_deref()))])
}

/// Bytes, die von `d` schon vorläufig im Ordner liegen (für Anzeige und Restzeit).
fn angefangen(ordner: &Path, d: &Datei) -> u64 {
    let v = laenge(&mit(&ordner.join(&d.name), ".laden"));
    (v + d.teile.iter().map(|t| laenge(&ordner.join(format!("{}.laden", t.name)))).sum::<u64>()).min(d.bytes)
}

/// Fehlende Dateien laden. Vorhandene passende bleiben; abweichende werden nur mit
/// `ersetzen` neu geladen, sonst NW-E018.
pub fn laden(m: &Manifest, quelle: &str, ordner: &Path, rsid: bool, grch37: bool, ersetzen: bool) -> Result<Vec<(String, Zustand)>, Fehler> {
    std::fs::create_dir_all(ordner).map_err(|e| Fehler("NW-E020", format!("{}: {e}", ordner.display())))?;
    let wahl = m.auswahl(rsid, grch37);
    let mut aus = vec![];
    let mut offen = vec![];
    for d in wahl {
        let z = zustand(ordner, d, false)?;
        let laden = z == Zustand::Fehlt || (ersetzen && z != Zustand::Gut);
        pr::entscheidung("pack_download", &d.name, if laden { "download" } else { "keep" }, z.text(), J::o(vec![("bytes", J::U(d.bytes)), ("release", J::s(&*d.stand))]));
        if z == Zustand::Anders && !ersetzen {
            return Err(Fehler("NW-E018", txt!("{} is already there but does not match pack {}", "{} liegt schon da, passt aber nicht zum Paket {}", ordner.join(&d.name).display(), m.version)));
        }
        if laden {
            offen.push(d);
        } else {
            eprintln!("{}", txt!("present    {:<34} {:>10}{}", "vorhanden  {:<34} {:>10}{}", d.name, gb(laenge(&ordner.join(&d.name))), if z == Zustand::Eigen { txt!("  own version, kept", "  eigene Fassung, bleibt") } else { String::new() }));
        }
        aus.push((d.name.clone(), z));
    }
    let gesamt = offen.iter().map(|d| d.bytes).sum();
    let vorher = offen.iter().map(|d| angefangen(ordner, d)).sum();
    let mut an = Anzeige { gesamt, fertig: 0, vorher, t: Instant::now(), protokoll: None, zehntel: 0 };
    for d in offen {
        if d.url.is_some() {
            eprintln!("{}", txt!("note       {}: {}", "Hinweis    {}: {}", d.name, d.lizenz));
        }
        let s = pr::beginn(&format!("pack_download {}", d.name));
        let r = datei(quelle, ordner, d, &mut an);
        an.ende();
        r?;
        s.ende(J::o(vec![("bytes", J::U(d.bytes))]));
        eprintln!("{}", txt!("loaded     {:<34} {:>10}  checked", "geladen    {:<34} {:>10}  geprüft", d.name, gb(d.bytes)));
    }
    Ok(aus)
}

/// Aktuelles ClinVar laden (oder eine lokale Datei nehmen) und als clinvar.awt in den
/// Ordner packen. Gibt Zeilen und Stand (##fileDate) zurück.
pub fn clinvar(quelle: &str, ordner: &Path) -> Result<(u64, String), Fehler> {
    std::fs::create_dir_all(ordner).map_err(|e| Fehler("NW-E020", format!("{}: {e}", ordner.display())))?;
    let geladen = ist_url(quelle);
    let vcf = if geladen { ordner.join("clinvar.vcf.gz.laden") } else { PathBuf::from(quelle) };
    if geladen {
        // NCBI ersetzt die Datei wöchentlich: nie an eine ältere Fassung anhängen
        if vcf.exists() {
            std::fs::remove_file(&vcf)?;
        }
        let mut letzter = None;
        for v in 0..VERSUCHE {
            if v > 0 {
                std::thread::sleep(Duration::from_millis(wartezeit(v)));
            }
            match holen(quelle, &vcf, |_| {}) {
                Ok(()) => {
                    letzter = None;
                    break;
                }
                Err(e) if e.0 != "NW-E017" => return Err(e),
                Err(e) => letzter = Some(e),
            }
        }
        if let Some(e) = letzter {
            return Err(e);
        }
    }
    let name = vcf.to_string_lossy().into_owned();
    let kaputt = |e: io::Error| Fehler(crate::fehler::code_fuer(&e), format!("{name}: {e}"));
    let (stand, build) = clinvar_kopf(&name).map_err(kaputt)?;
    if build != "GRCh38" {
        return Err(Fehler("NW-E016", txt!("{name}: ClinVar for {build:?}, GRCh38 is needed", "{name}: ClinVar für {build:?}, gebraucht wird GRCh38")));
    }
    let ziel = ordner.join("clinvar.awt");
    // packen in Format 2; jeder Block wird zurückgelesen und verglichen
    let v1 = ordner.join("clinvar.v1.laden").to_string_lossy().into_owned();
    let v2 = ordner.join("clinvar.awt.laden").to_string_lossy().into_owned();
    let r = (|| {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let direkt = std::env::var("ANNO_CLINVAR_DIREKT").map_or(true, |v| v != "0");
        let n = if direkt { crate::tabelle::clinvar_packen_direkt(&name, &v2, threads)? } else { crate::tabelle::clinvar_packen(&name, &v1)? };
        // eine abgeschnittene oder fremde Datei ergibt keine brauchbare Tabelle
        if n == 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, txt!("no ClinVar lines", "keine ClinVar-Zeilen")));
        }
        if !direkt {
            crate::tabelle::umpacken(&v1, &v2, threads)?;
        }
        Ok(n)
    })();
    std::fs::remove_file(&v1).ok();
    if geladen {
        std::fs::remove_file(&vcf).ok();
    }
    let n = r.map_err(|e| {
        std::fs::remove_file(&v2).ok();
        for p in [&v1, &v2] {
            std::fs::remove_file(format!("{p}.tmp")).ok();
        }
        kaputt(e)
    })?;
    std::fs::rename(&v2, &ziel)?;
    let beilage = serde_json::json!({"release": format!("ClinVar {stand}"), "license": "public domain (NCBI)", "bytes": laenge(&ziel)});
    std::fs::write(mit(&ziel, ".stand.json"), beilage.to_string())?;
    Ok((n, stand))
}

/// `##fileDate` und `##reference` der ClinVar-VCF.
fn clinvar_kopf(p: &str) -> io::Result<(String, String)> {
    let r = crate::annotate::vcf_oeffnen(Path::new(p), 1)?;
    let k = r.header.to_vcf_text();
    let wert = |s: &str| k.lines().find_map(|l| l.strip_prefix(s)).unwrap_or("").trim().to_string();
    Ok((wert("##fileDate="), wert("##reference=")))
}

/// Teil des Manifests für eine Datei beschreiben: Stücke von höchstens `grenze` Bytes
/// mit Prüfsummen. Für `anno-wgs-paket manifest`.
pub fn beschreiben(p: &Path, name: &str, grenze: u64) -> io::Result<(u64, String, Vec<Teil>)> {
    let bytes = laenge(p);
    let mut f = std::fs::File::open(p)?;
    let (mut ganz, mut h) = (Sha256::new(), Sha256::new());
    let (mut teile, mut im) = (vec![], 0u64);
    let mut buf = vec![0u8; 4 << 20];
    loop {
        let k = f.read(&mut buf[..(grenze - im).min(4 << 20) as usize])?;
        ganz.update(&buf[..k]);
        h.update(&buf[..k]);
        im += k as u64;
        if im > 0 && (k == 0 || im == grenze) {
            teile.push(Teil { name: format!("{name}.{:02}", teile.len() + 1), bytes: im, sha256: hex(std::mem::take(&mut h).finalize()) });
            im = 0;
        }
        if k == 0 {
            break;
        }
    }
    if teile.len() < 2 {
        teile.clear();
    }
    Ok((bytes, hex(ganz.finalize()), teile))
}

fn aufruf() -> ! {
    crate::fehler::abbruch("NW-E001", "anno-wgs pack load <folder> [--rsid] [--grch37] [--replace] [--source <url|folder>] [--log <prefix>] | pack check <folder> [--rsid] [--grch37] [--quick] [--json] | pack list [--json] | pack clinvar <folder> [--source <url|clinvar.vcf.gz>]")
}

/// `anno-wgs paket …` (`a` ohne Programmname und "paket").
pub fn befehl(a: &[String]) {
    let abbruch = |e: Fehler| -> ! { crate::fehler::abbruch(e.0, &e.1) };
    let m = Manifest::eingebaut();
    let mut ordner = None;
    let (mut rsid, mut grch37, mut ersetzen, mut schnell, mut json) = (false, false, false, false, false);
    let (mut quelle, mut log) = (None, None);
    let mut i = 1;
    while i < a.len() {
        match a[i].as_str() {
            "--rsid" => rsid = true,
            "--grch37" => grch37 = true,
            "--ersetzen" | "--replace" => ersetzen = true,
            "--schnell" | "--quick" => schnell = true,
            "--json" => json = true,
            "--quelle" | "--source" | "--log" => {
                let v = a.get(i + 1).cloned().unwrap_or_else(|| aufruf());
                if a[i] == "--log" { log = Some(v) } else { quelle = Some(v) }
                i += 1;
            }
            x if x.starts_with("--") || ordner.is_some() => aufruf(),
            x => ordner = Some(PathBuf::from(x)),
        }
        i += 1;
    }
    let start = |name: &str, d: &Path| {
        let p = log.clone().or_else(|| (std::fs::create_dir_all(d).is_ok() && pr::schalter()).then(|| d.join("paket").to_string_lossy().into_owned()));
        if let Some(p) = p {
            if let Err(e) = pr::start(&p) {
                crate::fehler::abbruch("NW-E020", &format!("{p}.log.jsonl: {e}"));
            }
            let mut args = vec!["anno-wgs".to_string(), "paket".into()];
            args.extend(a.iter().cloned());
            pr::kopf(name, &args, J::o(vec![("pack_version", J::s(&*m.version)), ("rsid", J::B(rsid)), ("grch37", J::B(grch37)), ("replace", J::B(ersetzen))]), &[]);
        }
    };
    match (a.first().map(String::as_str), ordner) {
        (Some("laden" | "load" | "download"), Some(d)) => {
            start("pack_download", &d);
            let q = quelle.or_else(|| std::env::var("ANNO_PAKET_QUELLE").ok()).unwrap_or_else(|| m.quelle.clone());
            let v = laden(&m, &q, &d, rsid, grch37, ersetzen).unwrap_or_else(|e| abbruch(e));
            pr::schluss(true, v.into_iter().map(|x| x.0).collect());
            eprintln!("{}", txt!("anno-wgs: data pack {} complete in {}", "anno-wgs: Datenpaket {} vollständig in {}", m.version, d.display()));
        }
        (Some("pruefen" | "check" | "verify"), Some(d)) => {
            if !d.is_dir() && !json {
                crate::fehler::abbruch("NW-E010", &txt!("pack folder not found: {}", "Paketordner nicht gefunden: {}", d.display()));
            }
            let (mut fehlt, mut anders, mut zeilen) = (vec![], vec![], vec![]);
            let (mut noetig, mut da) = (0u64, 0u64);
            for f in &m.dateien {
                let z = zustand(&d, f, schnell).unwrap_or_else(|e| abbruch(e.into()));
                // zählt für "vollständig": Grundpaket und was mit --rsid/--grch37 verlangt ist
                let gewollt = match f.gruppe.as_str() { "rsid" => rsid, "grch37" => grch37, _ => true };
                let gut = matches!(z, Zustand::Gut | Zustand::Eigen);
                if gewollt {
                    noetig += f.bytes;
                    da += if gut { f.bytes } else if z == Zustand::Fehlt { angefangen(&d, f) } else { 0 };
                }
                match z {
                    Zustand::Fehlt if gewollt => fehlt.push(f.name.clone()),
                    Zustand::Anders => anders.push(f.name.clone()),
                    _ => {}
                }
                if json {
                    zeilen.push(serde_json::json!({"name": f.name, "group": f.gruppe, "required": gewollt, "bytes": f.bytes, "release": f.stand, "license": f.lizenz, "state": z.text()}));
                } else {
                    println!("{:<12} {:<8} {}", z.text(), f.gruppe, f.name);
                }
            }
            let ok = fehlt.is_empty() && anders.is_empty();
            if json {
                println!(
                    "{}",
                    serde_json::json!({"schema": "anno-wgs.pack_status.v1", "pack_version": m.version, "complete": ok, "checked": if schnell { "size" } else { "sha256" },
                        "bytes_needed": noetig, "bytes_present": da, "missing": fehlt, "mismatch": anders, "files": zeilen})
                );
            }
            if !anders.is_empty() {
                crate::fehler::abbruch("NW-E018", &txt!("does not match pack {}: {}", "passt nicht zum Paket {}: {}", m.version, anders.join(", ")));
            }
            if !fehlt.is_empty() {
                crate::fehler::abbruch("NW-E013", &txt!("missing in {}: {}", "fehlt in {}: {}", d.display(), fehlt.join(", ")));
            }
        }
        (Some("liste" | "list"), None) => {
            if json {
                print!("{MANIFEST}");
            } else {
                println!("{}", txt!("data pack {} from {}", "Datenpaket {} von {}", m.version, m.quelle));
                for d in &m.dateien {
                    println!("{:<8} {:<34} {:>10}  {}  [{}]", d.gruppe, d.name, gb(d.bytes), d.stand, d.lizenz);
                }
            }
        }
        (Some("clinvar"), Some(d)) => {
            start("pack_clinvar", &d);
            let q = quelle.unwrap_or_else(|| CLINVAR_URL.into());
            let (n, stand) = clinvar(&q, &d).unwrap_or_else(|e| abbruch(e));
            pr::notiz("pack_clinvar", &format!("{n} lines, release {stand}"));
            pr::schluss(true, vec!["clinvar.awt".into()]);
            eprintln!("{}", txt!("anno-wgs: ClinVar {stand}, {n} lines in {}", "anno-wgs: ClinVar {stand}, {n} Zeilen in {}", d.join("clinvar.awt").display()));
        }
        _ => aufruf(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eingebautes_manifest() {
        let m = Manifest::eingebaut();
        for n in ["gnomad.agp", "gnomad.agp.selten", "clinvar.awt"] {
            assert!(m.auswahl(false, false).iter().any(|d| d.name == n), "{n}");
        }
        assert!(m.auswahl(true, false).iter().any(|d| d.name == "rsid.awt"));
        // GitHub nimmt höchstens 2 GiB je Datei
        for d in &m.dateien {
            let groesste = d.teile.iter().map(|t| t.bytes).max().unwrap_or(d.bytes);
            assert!(groesste < 2 << 30, "{}", d.name);
        }
    }

    #[test]
    fn manifest_lehnt_pfade_ab() {
        let s = |n: &str| format!(r#"{{"schema":"{SCHEMA}","version":"1","source":"x","files":[{{"name":"{n}","group":"basis","bytes":1,"sha256":"{}","release":"","license":""}}]}}"#, "0".repeat(64));
        assert!(Manifest::lesen(&s("a.agp")).is_ok());
        for n in ["../a", "a/b", "a\\\\b", ".a", ""] {
            assert!(Manifest::lesen(&s(n)).is_err(), "{n}");
        }
    }
}
