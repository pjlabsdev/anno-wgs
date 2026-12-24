//! Dateien über HTTP(S) laden, in reinem Rust: ureq mit rustls, Verschlüsselung aus
//! graviola (Rust und Assembler, keine C-Bibliothek), Zertifikate aus dem Speicher des
//! Systems, Proxy aus HTTPS_PROXY/HTTP_PROXY/NO_PROXY. `ANNO_LADEN_RUST=0` lädt wie
//! früher mit curl oder wget; das gilt auch auf Prozessoren, denen die nötigen Befehle
//! fehlen (src/laden.rs).

use crate::txt;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};
use ureq::tls::{RootCerts, TlsConfig, TlsProvider};

/// Eine Anfrage dauert höchstens so lange, danach geht es mit einer neuen am letzten
/// Byte weiter: so fällt auch eine Verbindung auf, die steht, ohne abzureißen.
const DAUER: Duration = Duration::from_secs(120);
/// Unter 1 kB/s gilt die Verbindung als tot (dieselbe Grenze wie beim Weg über curl).
const MINDESTENS: u64 = 1000;

/// graviola bricht ohne diese Befehle ab (x86-64 seit etwa 2015, alle ARM-Macs).
fn prozessor_kann_es() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::is_x86_feature_detected as hat;
        hat!("aes") && hat!("pclmulqdq") && hat!("bmi1") && hat!("bmi2") && hat!("adx") && hat!("avx") && hat!("avx2")
    }
    #[cfg(target_arch = "aarch64")]
    {
        use std::arch::is_aarch64_feature_detected as hat;
        hat!("neon") && hat!("aes") && hat!("pmull") && hat!("sha2")
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    false
}

/// Mit dem eigenen Weg laden? Sonst über curl oder wget.
pub fn eigener_weg() -> bool {
    std::env::var("ANNO_LADEN_RUST").map_or(true, |v| v != "0") && prozessor_kann_es()
}

fn agent() -> &'static ureq::Agent {
    static A: OnceLock<ureq::Agent> = OnceLock::new();
    A.get_or_init(|| {
        let tls = TlsConfig::builder()
            .provider(TlsProvider::Rustls)
            .root_certs(RootCerts::PlatformVerifier)
            .unversioned_rustls_crypto_provider(Arc::new(rustls_graviola::default_provider()))
            .build();
        ureq::Agent::config_builder()
            .http_status_as_error(false)
            .timeout_connect(Some(Duration::from_secs(30)))
            .timeout_recv_response(Some(Duration::from_secs(60)))
            .timeout_recv_body(Some(DAUER))
            .user_agent(concat!("anno-wgs/", env!("CARGO_PKG_VERSION")))
            .tls_config(tls)
            .build()
            .into()
    })
}

pub enum Fehler {
    /// Verbindung oder Quelle, mit Grund
    Netz(String),
    /// Zieldatei nicht schreibbar
    Schreiben,
}

/// `adresse` nach `ziel` laden; vorhandene Bytes werden fortgesetzt. Läuft nur die Zeit
/// einer Anfrage ab, während Bytes ankommen, folgt gleich die nächste.
pub fn holen(adresse: &str, ziel: &Path, takt: &mut dyn FnMut(u64)) -> Result<(), Fehler> {
    // kein append(true): Windows verweigert set_len darauf
    let mut f = std::fs::OpenOptions::new().create(true).write(true).truncate(false).open(ziel).map_err(|_| Fehler::Schreiben)?;
    let mut da = f.seek(SeekFrom::End(0)).map_err(|_| Fehler::Schreiben)?;
    loop {
        let (vorher, t) = (da, Instant::now());
        match anfrage(adresse, &mut f, &mut da, takt) {
            Err(Fehler::Netz(_)) if t.elapsed() >= DAUER && da > vorher + MINDESTENS * t.elapsed().as_secs() => {}
            r => return r,
        }
    }
}

fn anfrage(adresse: &str, f: &mut std::fs::File, da: &mut u64, takt: &mut dyn FnMut(u64)) -> Result<(), Fehler> {
    let netz = |s: String| Fehler::Netz(s);
    let mut r = agent().get(adresse);
    if *da > 0 {
        r = r.header("Range", format!("bytes={da}-"));
    }
    let mut a = r.call().map_err(|e| netz(e.to_string()))?;
    let feld = |n: &str| a.headers().get(n).and_then(|v| v.to_str().ok()).unwrap_or("").to_string();
    let von_vorn = |f: &mut std::fs::File, da: &mut u64| -> Result<(), Fehler> {
        *da = 0;
        f.set_len(0).and_then(|()| f.rewind()).map_err(|_| Fehler::Schreiben)
    };
    let gesamt: Option<u64> = match a.status().as_u16() {
        206 => {
            let b = feld("content-range");
            match bereich(&b) {
                Some((ab, n)) if ab == *da => n,
                _ => {
                    von_vorn(f, da)?;
                    return Err(netz(txt!("unexpected range {b:?}", "unerwarteter Bereich {b:?}")));
                }
            }
        }
        // die Quelle kennt keine Bereiche und schickt alles
        200 => {
            von_vorn(f, da)?;
            feld("content-length").parse().ok()
        }
        s => {
            if s == 416 {
                von_vorn(f, da)?;
            }
            return Err(netz(format!("HTTP {s}")));
        }
    };
    let mut koerper = a.body_mut().with_config().limit(u64::MAX).reader();
    let mut buf = vec![0u8; 1 << 18];
    let mut gemeldet = Instant::now();
    loop {
        match koerper.read(&mut buf) {
            Ok(0) => break,
            Ok(k) => {
                f.write_all(&buf[..k]).map_err(|_| Fehler::Schreiben)?;
                *da += k as u64;
                if gemeldet.elapsed() > Duration::from_millis(500) {
                    gemeldet = Instant::now();
                    takt(*da);
                }
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(netz(e.to_string())),
        }
    }
    takt(*da);
    match gesamt {
        Some(n) if *da < n => Err(netz(txt!("only {da} of {n} bytes arrived", "nur {da} von {n} Bytes angekommen"))),
        _ => Ok(()),
    }
}

/// `bytes 100-199/1234` → (100, Some(1234))
fn bereich(v: &str) -> Option<(u64, Option<u64>)> {
    let (b, n) = v.trim().strip_prefix("bytes ")?.split_once('/')?;
    Some((b.split_once('-')?.0.trim().parse().ok()?, n.trim().parse().ok()))
}

#[cfg(test)]
mod tests {
    #[test]
    fn bereich_lesen() {
        assert_eq!(super::bereich("bytes 100-199/1234"), Some((100, Some(1234))));
        assert_eq!(super::bereich("bytes 5-9/*"), Some((5, None)));
        assert_eq!(super::bereich("items 1-2/3"), None);
    }
}
