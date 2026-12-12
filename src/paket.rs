//! Datenpaket gnomAD (Format AWGPAK1): gnomAD joint v4.1 exakt, spaltenweise
//! in Blöcken zu 65 536 Varianten, jede Spalte einzeln mit LZMA2 (reines Rust).
//!
//! Aufbau der Datei:
//!   "AWGPAK1\n", dann die Blöcke, dann das Verzeichnis, dann
//!   u64 LE Beginn des Verzeichnisses und "AWGPEND\n".
//! Verzeichnis: varint Anzahl, je Block: Chromosom (varint Länge + Bytes),
//!   erste und letzte Position, Anzahl Varianten, Beginn, Länge (varint).
//! Block: je Spalte varint Rohlänge, varint gepackte Länge, Daten.
//!
//! Gespeichert werden nur Varianten mit AC_joint > 0. Die Gruppen-AN steht nur
//! dort, wo die Gruppen-AC > 0 ist (sonst unbekannt, AF der Gruppe 0).
//! Gemessen auf chr21 (1,9 Mio. Varianten): 8,3 Byte je Variante; die
//! Gruppen-AN ist Rauschen (Entropie nullter Ordnung 2,5 Byte, LZMA2 2,4).
//!
//! FAF95 (fafmax_faf95_max_joint) lässt sich aus AC/AN der Gruppen nicht exakt
//! nachrechnen: gnomAD nutzt dafür ein anderes AN (Abweichung 0,1 bis 7 %).
//! Gespeichert wird deshalb der genaue Wert im 1e-8-Raster als Abstand zu einer
//! Näherung (Wilson-Hilferty), das gibt 0,6 Byte je Variante. grpmax wird
//! nachgerechnet (größte AF über afr, amr, eas, sas, mid, nfe, bei Gleichstand
//! die letzte); Abweichungen (67 von 1,9 Mio.) stehen als Ausnahme im Block.

use crate::spalte::Strom;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"AWGPAK1\n";
/// Format 2: gleicher Aufbau, Blöcke nach `block_kodieren2`.
pub const MAGIC2: &[u8; 8] = b"AWGPAK2\n";
pub const ENDE: &[u8; 8] = b"AWGPEND\n";
pub const BLOCK: usize = 65536;
const DICT: u32 = 1 << 22;
pub const GRUPPEN: [&str; 8] = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"];
/// Gruppen der FAF in gnomAD v4 (ohne Engpass-Gruppen asj, fin, mid).
const FAF_GR: [usize; 5] = [0, 1, 3, 6, 7];
/// Gruppen von grpmax in der Reihenfolge, in der bei Gleichstand die letzte gewinnt
/// (aus chr21 bestimmt: 5122220 alle AF 1 -> nfe, 5097843 eas=mid -> mid).
const GRPMAX_GR: [usize; 6] = [0, 1, 3, 7, 5, 6];
const NSP: usize = 12;

/// Eine Variante wie in gnomAD (Felder der Paket-TSV aus `anno-wgs-paket gnomad`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Eintrag {
    pub pos: u32,
    pub r#ref: Vec<u8>,
    pub alt: Vec<u8>,
    /// FILTER, exomes_filters, genomes_filters, mit '|' getrennt.
    pub filter: String,
    pub ac: u64,
    pub an: u64,
    pub nhomalt: u64,
    /// fafmax_faf95_max_joint im 1e-8-Raster, 0 = fehlt.
    pub faf: u64,
    /// grpmax: 0 = fehlt, sonst 1 + Index in GRUPPEN.
    pub grpmax: u8,
    pub gac: [u64; 8],
    /// Gruppen-AN; 0 wenn Gruppen-AC 0 (dann nicht gespeichert).
    pub gan: [u64; 8],
}

impl Eintrag {
    /// FAF95 so geschrieben wie in gnomAD (printf "%#.6g"), "." wenn er fehlt.
    pub fn faf_text(&self) -> String {
        if self.faf == 0 { ".".into() } else { fmt6(self.faf as f64 / 1e8) }
    }
    pub fn grpmax_text(&self) -> &'static str {
        if self.grpmax == 0 { "." } else { GRUPPEN[self.grpmax as usize - 1] }
    }
}

/// printf "%#.6g" (sechs gültige Stellen, Nullen bleiben stehen).
pub fn fmt6(v: f64) -> String {
    if !schalter_fmt6() {
        return fmt6_alt(v);
    }
    if schalter_fmt6_ganz() {
        if let Some((q, ex)) = sechs_ziffern(v) {
            if (-4..6).contains(&ex) {
                return fmt6_aus(q, ex);
            }
        }
    }
    // Die Ziffern aus "{:.5e}" sind dieselben, die "{:.*}" an derselben Stelle
    // rundet; so reicht eine Formatierung (Test fmt6_wie_vorher).
    let s = format!("{:.5e}", v);
    let (m, ex) = s.split_once('e').unwrap();
    let ex: i32 = ex.parse().unwrap();
    if !(-4..6).contains(&ex) || v < 0.0 || !v.is_finite() {
        return fmt6_alt(v);
    }
    let d: Vec<u8> = m.bytes().filter(|c| c.is_ascii_digit()).collect();
    let mut o = String::with_capacity(12);
    if ex >= 0 {
        let k = ex as usize + 1;
        o.push_str(std::str::from_utf8(&d[..k]).unwrap());
        if k < d.len() {
            o.push('.');
            o.push_str(std::str::from_utf8(&d[k..]).unwrap());
        }
    } else {
        o.push_str("0.");
        for _ in 0..(-ex - 1) {
            o.push('0');
        }
        o.push_str(std::str::from_utf8(&d).unwrap());
    }
    o
}

/// Schalter ANNO_FMT6_GANZ=0: Ziffern wieder über format! statt ganzzahlig.
fn schalter_fmt6_ganz() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_FMT6_GANZ").map(|v| v != "0").unwrap_or(true))
}

/// Sechs gültige Ziffern von v wie "{:.5e}" (exakter Dezimalwert der Zahl,
/// halbe Stelle zur geraden Ziffer), ganzzahlig in u128 gerechnet:
/// (q, Exponent) mit 100000 <= q < 1000000. None außerhalb des schnellen
/// Bereichs. chr21 callgrind: fmt6 6,7 % der Befehle mit gnomAD.
fn sechs_ziffern(v: f64) -> Option<(u32, i32)> {
    if !(v > 0.0 && v.is_finite()) {
        return None;
    }
    let b = v.to_bits();
    let e2 = ((b >> 52) & 0x7ff) as i32;
    if e2 == 0 {
        return None;
    }
    let mant = ((b & ((1u64 << 52) - 1)) | (1u64 << 52)) as u128;
    // v = mant / 2^k
    let k = 1075 - e2;
    if !(1..=100).contains(&k) {
        return None;
    }
    let p10 = |n: i32| -> u128 { 10u128.pow(n as u32) };
    // 10^e <= v  <=>  10^e * 2^k <= mant (e >= 0)  bzw.  2^k <= mant * 10^-e.
    let ge = |e: i32| -> bool {
        if e >= 0 {
            let a = p10(e);
            e <= 12 && a.leading_zeros() > k as u32 && (a << k) <= mant
        } else {
            (1u128 << k) <= mant * p10(-e)
        }
    };
    let mut ex = v.log10().floor() as i32;
    if !(-6..=6).contains(&ex) {
        return None;
    }
    while !ge(ex) {
        ex -= 1;
    }
    while ex < 6 && ge(ex + 1) {
        ex += 1;
    }
    if !(-5..=5).contains(&ex) {
        return None;
    }
    let n = mant * p10(5 - ex);
    let mut q = n >> k;
    let r = n & ((1u128 << k) - 1);
    let half = 1u128 << (k - 1);
    if r > half || (r == half && q & 1 == 1) {
        q += 1;
    }
    let (mut q, mut ex) = (q as u32, ex);
    if q == 1_000_000 {
        q = 100_000;
        ex += 1;
    }
    Some((q, ex))
}

fn fmt6_aus(q: u32, ex: i32) -> String {
    let mut buf = [0u8; 6];
    let mut x = q;
    for i in (0..6).rev() {
        buf[i] = b'0' + (x % 10) as u8;
        x /= 10;
    }
    let d = &buf[..];
    let mut o = String::with_capacity(12);
    // SAFETY für from_utf8_unchecked: nur ASCII-Ziffern.
    if ex >= 0 {
        let k = ex as usize + 1;
        o.push_str(unsafe { std::str::from_utf8_unchecked(&d[..k]) });
        if k < d.len() {
            o.push('.');
            o.push_str(unsafe { std::str::from_utf8_unchecked(&d[k..]) });
        }
    } else {
        o.push_str("0.");
        for _ in 0..(-ex - 1) {
            o.push('0');
        }
        o.push_str(unsafe { std::str::from_utf8_unchecked(d) });
    }
    o
}

/// Schalter ANNO_FMT6=0: AF-Text wieder über zwei Formatierungen.
fn schalter_fmt6() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_FMT6").map(|v| v != "0").unwrap_or(true))
}

fn fmt6_alt(v: f64) -> String {
    let s = format!("{:.5e}", v);
    let (m, ex) = s.split_once('e').unwrap();
    let ex: i32 = ex.parse().unwrap();
    if !(-4..6).contains(&ex) {
        format!("{}e{}{:02}", m, if ex < 0 { '-' } else { '+' }, ex.abs())
    } else {
        format!("{:.*}", (5 - ex) as usize, v)
    }
}

/// Näherung der FAF95 einer Gruppe im 1e-8-Raster (Wilson-Hilferty für die
/// untere 95-%-Grenze von Poisson). Nur Grundrechenarten und sqrt, damit das
/// Ergebnis auf jeder Plattform bitgleich ist.
fn faf_naeherung(ac: u64, an: u64) -> i64 {
    if ac <= 1 || an == 0 {
        return 0;
    }
    let k = ac as f64;
    let x = 1.0 - 1.0 / (9.0 * k) - 1.6448536269514722 / (3.0 * k.sqrt());
    let lam = k * x * x * x;
    ((lam / an as f64) * 1e8).round() as i64
}

fn faf_vorhersage(e: &Eintrag) -> i64 {
    FAF_GR.iter().map(|&g| faf_naeherung(e.gac[g], e.gan[g])).max().unwrap_or(0)
}

fn grpmax_vorhersage(e: &Eintrag) -> u8 {
    let mut best: Option<(u64, u64, usize)> = None;
    for &g in &GRPMAX_GR {
        let (ac, an) = (e.gac[g], e.gan[g]);
        if ac > 0 && an > 0 {
            // Vergleich ac/an >= b_ac/b_an ohne Gleitkomma.
            if best.is_none_or(|(bac, ban, _)| (ac as u128) * (ban as u128) >= (bac as u128) * (an as u128)) {
                best = Some((ac, an, g));
            }
        }
    }
    best.map_or(0, |(_, _, g)| g as u8 + 1)
}

pub(crate) fn vput(v: &mut Vec<u8>, mut x: u64) {
    while x >= 0x80 {
        v.push((x as u8) | 0x80);
        x >>= 7;
    }
    v.push(x as u8);
}
pub fn vget(b: &[u8], i: &mut usize) -> io::Result<u64> {
    let mut x = 0u64;
    let mut s = 0;
    loop {
        let c = *b.get(*i).ok_or_else(|| fehler("Paket: varint abgeschnitten"))?;
        *i += 1;
        x |= ((c & 0x7f) as u64) << s;
        if c < 0x80 {
            return Ok(x);
        }
        s += 7;
        if s > 63 {
            return Err(fehler("Paket: varint zu lang"));
        }
    }
}
fn zz(x: i64) -> u64 {
    ((x << 1) ^ (x >> 63)) as u64
}
fn unzz(x: u64) -> i64 {
    ((x >> 1) as i64) ^ -((x & 1) as i64)
}
pub(crate) fn fehler(m: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m.to_string())
}
fn basis(c: &[u8]) -> Option<u8> {
    match c {
        b"A" => Some(0),
        b"C" => Some(1),
        b"G" => Some(2),
        b"T" => Some(3),
        _ => None,
    }
}
const BASEN: [u8; 4] = *b"ACGT";

fn wb_klein() -> bool {
    static W: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *W.get_or_init(|| std::env::var("ANNO_WB_KLEIN").map(|v| v != "0").unwrap_or(true))
}

pub(crate) fn packen(b: &[u8]) -> io::Result<Vec<u8>> {
    let mut o = lzma_rust2::Lzma2Options::with_preset(9);
    // Wörterbuch nicht größer als die Daten (wie beim Entpacken): das volle
    // 4-MiB-Wörterbuch je kleinem Strom anzulegen machte das Zweiteilen in
    // 4096er-Blöcke rund 10x langsamer, die Ausgabe bleibt gleich lesbar.
    o.lzma_options.dict_size = if wb_klein() { (b.len().max(4096).next_power_of_two() as u32).min(DICT) } else { DICT };
    let mut w = lzma_rust2::Lzma2Writer::new(Vec::new(), o);
    w.write_all(b)?;
    w.finish()
}
pub(crate) fn entpacken(b: &[u8], roh: usize) -> io::Result<Vec<u8>> {
    // Das Wörterbuch muss nicht größer sein als die entpackten Daten (kein
    // Abstand reicht weiter zurück); 4 MiB je kleiner Spalte anzulegen kostete
    // bei den rsID-Blöcken mehr als das Entpacken selbst.
    let dict = (roh.max(4096).next_power_of_two() as u32).min(DICT);
    let mut r = lzma_rust2::Lzma2Reader::new(b, dict, None);
    let mut o = Vec::with_capacity(roh);
    r.read_to_end(&mut o)?;
    if o.len() != roh {
        return Err(fehler("Paket: Spalte hat falsche Länge"));
    }
    Ok(o)
}

/// Kodiert einen Block (alle Einträge desselben Chromosoms, nach Position sortiert).
pub fn block_kodieren(es: &[Eintrag]) -> io::Result<Vec<u8>> {
    let sp = spalten(es)?;
    let mut out = Vec::new();
    vput(&mut out, es.len() as u64);
    for s in &sp {
        let p = packen(s)?;
        vput(&mut out, s.len() as u64);
        vput(&mut out, p.len() as u64);
        out.extend(&p);
    }
    Ok(out)
}

/// Block im Format 2: Gruppen-AC und Gruppen-AN je Gruppe als eigener Strom,
/// jeder Strom in Byte-Ebenen (src/spalte.rs) mit dem schnellsten Codierer.
pub fn block_kodieren2(es: &[Eintrag]) -> io::Result<Vec<u8>> {
    let sp = spalten(es)?;
    let mut gac: Vec<Vec<u8>> = vec![Vec::new(); 8];
    let mut gan: Vec<Vec<u8>> = vec![Vec::new(); 8];
    let mut maske: Vec<u8> = Vec::with_capacity(es.len());
    let (mut i8, mut i9) = (0usize, 0usize);
    for _ in es {
        let mut m = 0u8;
        for g in 0..8 {
            let x = vget(&sp[8], &mut i8)?;
            if x > 0 {
                m |= 1 << g;
                vput(&mut gac[g], x - 1);
                let a = i9;
                vget(&sp[9], &mut i9)?;
                gan[g].extend(&sp[9][a..i9]);
            }
        }
        maske.push(m);
    }
    let mut out = Vec::new();
    vput(&mut out, es.len() as u64);
    for (k, s) in sp.iter().enumerate() {
        if k != 8 && k != 9 {
            crate::spalte::ebenen_schreiben(&mut out, s)?;
        }
    }
    for s in gac.iter().chain(&gan) {
        crate::spalte::ebenen_schreiben(&mut out, s)?;
    }
    crate::spalte::schreiben(&mut out, &maske)?;
    Ok(out)
}

pub fn block_dekodieren2(b: &[u8]) -> io::Result<Vec<Eintrag>> {
    let (n, mut sp, mut g) = stroeme2(b)?;
    aus_spalten(n, &mut sp, &mut g, None)
}

type Stroeme = (usize, Vec<Strom>, Vec<Strom>);

fn stroeme2(b: &[u8]) -> io::Result<Stroeme> {
    let mut i = 0;
    let n = vget(b, &mut i)? as usize;
    let mut sp: Vec<Strom> = Vec::with_capacity(NSP);
    for k in 0..NSP {
        sp.push(match k {
            8 | 9 => Strom::flach(Vec::new()),
            // Allele und Filtertext werden als Bytes gelesen.
            2 | 4 => Strom::flach(crate::spalte::ebenen_lesen(b, &mut i)?),
            _ => crate::spalte::ebenen_strom(b, &mut i)?,
        });
    }
    let mut g: Vec<Strom> = (0..16).map(|_| crate::spalte::ebenen_strom(b, &mut i)).collect::<io::Result<_>>()?;
    // Blöcke mit Gruppen-Bitfeld (17. Strom); ältere Format-2-Blöcke ohne.
    if i < b.len() {
        g.push(Strom::flach(crate::spalte::lesen(b, &mut i)?));
    }
    if i != b.len() {
        return Err(fehler("Paket: Block zu lang"));
    }
    Ok((n, sp, g))
}

fn stroeme1(b: &[u8]) -> io::Result<Stroeme> {
    let mut i = 0;
    let n = vget(b, &mut i)? as usize;
    let mut sp: Vec<Vec<u8>> = Vec::with_capacity(NSP);
    for _ in 0..NSP {
        let roh = vget(b, &mut i)? as usize;
        let l = vget(b, &mut i)? as usize;
        let d = b.get(i..i + l).ok_or_else(|| fehler("Paket: Block abgeschnitten"))?;
        sp.push(entpacken(d, roh)?);
        i += l;
    }
    let g = gruppen_trennen(n, &sp)?.into_iter().map(Strom::flach).collect();
    Ok((n, sp.into_iter().map(Strom::flach).collect(), g))
}

/// Nur die Einträge an diesen Positionen (aufsteigend); Format 1 oder 2.
pub fn block_auszug(b: &[u8], v2: bool, nur: &[u32]) -> io::Result<Vec<Eintrag>> {
    let (n, mut sp, mut g) = if v2 { stroeme2(b)? } else { stroeme1(b)? };
    aus_spalten(n, &mut sp, &mut g, Some(nur))
}

/// Rohe Spalten eines Blocks (Bedeutung siehe Kopf).
fn spalten(es: &[Eintrag]) -> io::Result<Vec<Vec<u8>>> {
    let mut sp: Vec<Vec<u8>> = vec![Vec::new(); NSP];
    let mut dict: Vec<&str> = Vec::new();
    let (mut lpos, mut lan) = (0i64, 0i64);
    let mut ratio = [0.0f64; 8];
    for e in es {
        vput(&mut sp[0], zz(e.pos as i64 - lpos));
        lpos = e.pos as i64;
        match (basis(&e.r#ref), basis(&e.alt)) {
            (Some(x), Some(y)) if x != y => sp[1].push(1 + x * 4 + y),
            _ => {
                sp[1].push(0);
                vput(&mut sp[2], e.r#ref.len() as u64);
                sp[2].extend(&e.r#ref);
                vput(&mut sp[2], e.alt.len() as u64);
                sp[2].extend(&e.alt);
            }
        }
        let id = match dict.iter().position(|d| *d == e.filter) {
            Some(i) => i,
            None => {
                dict.push(&e.filter);
                dict.len() - 1
            }
        };
        vput(&mut sp[3], id as u64);
        vput(&mut sp[5], e.ac);
        vput(&mut sp[6], zz(e.an as i64 - lan));
        lan = e.an as i64;
        vput(&mut sp[7], e.nhomalt);
        for g in 0..8 {
            vput(&mut sp[8], e.gac[g]);
            if e.gac[g] > 0 {
                let p = (e.an as f64 * ratio[g]).round() as i64;
                vput(&mut sp[9], zz(e.gan[g] as i64 - p));
                if e.an > 0 {
                    ratio[g] = e.gan[g] as f64 / e.an as f64;
                }
            } else if e.gan[g] != 0 {
                return Err(fehler("Paket: Gruppen-AN ohne Gruppen-AC"));
            }
        }
        if e.faf == 0 {
            sp[10].push(0);
        } else {
            vput(&mut sp[10], 1 + zz(faf_vorhersage(e) - e.faf as i64));
        }
        let gp = grpmax_vorhersage(e);
        sp[11].push(if gp == e.grpmax { 0 } else { 1 + e.grpmax });
    }
    sp[4] = dict.join("\n").into_bytes();
    Ok(sp)
}

pub fn block_dekodieren(b: &[u8]) -> io::Result<Vec<Eintrag>> {
    let (n, mut sp, mut g) = stroeme1(b)?;
    aus_spalten(n, &mut sp, &mut g, None)
}

/// Gruppen-AC und Gruppen-AN je Gruppe aus den verschränkten Spalten 8 und 9
/// (Format 1) lösen.
fn gruppen_trennen(n: usize, sp: &[Vec<u8>]) -> io::Result<Vec<Vec<u8>>> {
    let mut g: Vec<Vec<u8>> = vec![Vec::new(); 16];
    let (mut i8, mut i9) = (0usize, 0usize);
    for _ in 0..n {
        for gr in 0..8 {
            let a = i8;
            let x = vget(&sp[8], &mut i8)?;
            g[gr].extend(&sp[8][a..i8]);
            if x > 0 {
                let a = i9;
                vget(&sp[9], &mut i9)?;
                g[8 + gr].extend(&sp[9][a..i9]);
            }
        }
    }
    Ok(g)
}

/// Baut die Einträge aus den Spalten; Gruppen-AC/AN je Gruppe in `gr`.
/// Mit `nur` (aufsteigende Positionen) werden nur Einträge an diesen
/// Positionen erzeugt; die übrigen werden nur überlesen (ohne Speicher
/// anzulegen), denn die Vorhersagen für AN und Gruppen-AN hängen von allen
/// vorherigen Einträgen ab.
fn aus_spalten(n: usize, sp: &mut [Strom], gr: &mut [Strom], nur: Option<&[u32]>) -> io::Result<Vec<Eintrag>> {
    if let (Some(f), true) = (nur, schalter_springen()) {
        return aus_spalten_springen(n, sp, gr, f);
    }
    aus_spalten_alt(n, sp, gr, nur)
}

/// Schalter ANNO_SPRINGEN=0: beim Auszug jede Spalte Eintrag für Eintrag lesen.
fn schalter_springen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_SPRINGEN").map(|v| v != "0").unwrap_or(true))
}

/// Wie `aus_spalten_alt` mit `nur`, aber Spalten ohne Zustand (Filter, AC,
/// nhomalt, FAF, grpmax und bei Blöcken mit Bitfeld die Gruppen-AC) werden für
/// nicht gesuchte Einträge nicht einzeln gelesen, sondern vor dem nächsten
/// gesuchten in einem Zug übersprungen (`Strom::ueberspringen`). Gelesen
/// werden je Eintrag nur Position, Allel-Code (und Allel-Text), AN und die
/// Gruppen-AN, deren Vorhersage vom vorigen Eintrag abhängt.
/// gnomAD-Auszug (callgrind): aus_spalten 525 Befehle je Eintrag.
fn aus_spalten_springen(n: usize, sp: &mut [Strom], gr: &mut [Strom], f: &[u32]) -> io::Result<Vec<Eintrag>> {
    let dict: Vec<String> = String::from_utf8_lossy(&sp[4].p[0]).split('\n').map(|s| s.to_string()).collect();
    let mut out = Vec::new();
    let (mut lpos, mut lan) = (0i64, 0i64);
    let mut ratio = [0.0f64; 8];
    let mut ni = 0usize;
    let maske = gr.len() == 17;
    // Noch zu überspringende Werte je Spalte ohne Zustand und je Gruppen-AC.
    let mut offen = 0usize;
    let mut g_offen = [0usize; 8];
    for _ in 0..n {
        lpos += unzz(sp[0].v()?);
        let pos = lpos as u32;
        while ni < f.len() && f[ni] < pos {
            ni += 1;
        }
        let will = ni < f.len() && f[ni] == pos;
        let c = sp[1].v()? as u8;
        let (mut r, mut a) = (Vec::new(), Vec::new());
        if c == 0 {
            for z in [&mut r, &mut a] {
                let s = &mut sp[2];
                let l = vget(&s.p[0], &mut s.k[0])? as usize;
                let x = s.p[0].get(s.k[0]..s.k[0] + l).ok_or_else(|| fehler("Paket: Allel abgeschnitten"))?;
                if will {
                    z.extend(x);
                }
                s.k[0] += l;
            }
        } else if will {
            r = vec![BASEN[((c - 1) / 4) as usize]];
            a = vec![BASEN[((c - 1) % 4) as usize]];
        }
        lan += unzz(sp[6].v()?);
        let an = lan as u64;
        let m = if maske {
            let s = &mut gr[16];
            let m = *s.p[0].get(s.k[0]).ok_or_else(|| fehler("Paket: Bitfeld abgeschnitten"))?;
            s.k[0] += 1;
            m
        } else {
            0xff
        };
        let mut gac = [0u64; 8];
        let mut gan = [0u64; 8];
        for g in 0..8 {
            if m >> g & 1 == 0 {
                continue;
            }
            let x = if maske {
                if !will {
                    g_offen[g] += 1;
                    1
                } else {
                    gr[g].ueberspringen(g_offen[g])?;
                    g_offen[g] = 0;
                    gr[g].v()? + 1
                }
            } else {
                gr[g].v()?
            };
            gac[g] = x;
            if x > 0 {
                let p = (an as f64 * ratio[g]).round() as i64;
                gan[g] = (p + unzz(gr[8 + g].v()?)) as u64;
                if an > 0 {
                    ratio[g] = gan[g] as f64 / an as f64;
                }
            }
        }
        if !will {
            offen += 1;
            continue;
        }
        for k in [3, 5, 7, 10, 11] {
            sp[k].ueberspringen(offen)?;
        }
        offen = 0;
        let id = sp[3].v()? as usize;
        let ac = sp[5].v()?;
        let nh = sp[7].v()?;
        let fv = sp[10].v()?;
        let gv = sp[11].v()? as u8;
        let mut e = Eintrag { pos, r#ref: r, alt: a, gac, gan, ..Default::default() };
        e.filter = dict.get(id).cloned().ok_or_else(|| fehler("Paket: Filter fehlt"))?;
        e.ac = ac;
        e.an = an;
        e.nhomalt = nh;
        if fv > 0 {
            e.faf = (faf_vorhersage(&e) - unzz(fv - 1)) as u64;
        }
        e.grpmax = if gv == 0 { grpmax_vorhersage(&e) } else { gv - 1 };
        out.push(e);
    }
    Ok(out)
}

fn aus_spalten_alt(n: usize, sp: &mut [Strom], gr: &mut [Strom], nur: Option<&[u32]>) -> io::Result<Vec<Eintrag>> {
    let dict: Vec<String> = String::from_utf8_lossy(&sp[4].p[0]).split('\n').map(|s| s.to_string()).collect();
    let mut out = Vec::with_capacity(if nur.is_some() { 0 } else { n });
    let (mut lpos, mut lan) = (0i64, 0i64);
    let mut ratio = [0.0f64; 8];
    let mut ni = 0usize;
    let maske = gr.len() == 17;
    for _ in 0..n {
        lpos += unzz(sp[0].v()?);
        let pos = lpos as u32;
        let will = match nur {
            None => true,
            Some(f) => {
                while ni < f.len() && f[ni] < pos {
                    ni += 1;
                }
                ni < f.len() && f[ni] == pos
            }
        };
        let c = sp[1].v()? as u8;
        let mut e = Eintrag { pos, ..Default::default() };
        if c == 0 {
            for z in [&mut e.r#ref, &mut e.alt] {
                let a = &mut sp[2];
                let l = vget(&a.p[0], &mut a.k[0])? as usize;
                let x = a.p[0].get(a.k[0]..a.k[0] + l).ok_or_else(|| fehler("Paket: Allel abgeschnitten"))?;
                if will {
                    z.extend(x);
                }
                a.k[0] += l;
            }
        } else if will {
            e.r#ref = vec![BASEN[((c - 1) / 4) as usize]];
            e.alt = vec![BASEN[((c - 1) % 4) as usize]];
        }
        let id = sp[3].v()? as usize;
        let ac = sp[5].v()?;
        lan += unzz(sp[6].v()?);
        let nh = sp[7].v()?;
        let an = lan as u64;
        let m = if maske {
            let s = &mut gr[16];
            let m = *s.p[0].get(s.k[0]).ok_or_else(|| fehler("Paket: Bitfeld abgeschnitten"))?;
            s.k[0] += 1;
            m
        } else {
            0xff
        };
        for g in 0..8 {
            e.gac[g] = if m >> g & 1 == 1 { gr[g].v()? + maske as u64 } else { 0 };
            if e.gac[g] > 0 {
                let p = (an as f64 * ratio[g]).round() as i64;
                e.gan[g] = (p + unzz(gr[8 + g].v()?)) as u64;
                if an > 0 {
                    ratio[g] = e.gan[g] as f64 / an as f64;
                }
            }
        }
        let f = sp[10].v()?;
        let g = sp[11].v()? as u8;
        if !will {
            continue;
        }
        e.filter = dict.get(id).cloned().ok_or_else(|| fehler("Paket: Filter fehlt"))?;
        e.ac = ac;
        e.an = an;
        e.nhomalt = nh;
        if f > 0 {
            e.faf = (faf_vorhersage(&e) - unzz(f - 1)) as u64;
        }
        e.grpmax = if g == 0 { grpmax_vorhersage(&e) } else { g - 1 };
        out.push(e);
    }
    Ok(out)
}

/// Eintrag im Verzeichnis.
#[derive(Clone, Debug)]
pub struct BlockInfo {
    pub chrom: String,
    pub erste: u32,
    pub letzte: u32,
    pub n: u32,
    pub beginn: u64,
    pub laenge: u64,
}

/// Schreibt ein Paket blockweise.
pub struct Schreiber<W: Write> {
    w: W,
    pos: u64,
    pub bloecke: Vec<BlockInfo>,
    chrom: String,
    puffer: Vec<Eintrag>,
    v2: bool,
}

/// Neue Pakete im Format 2 schreiben; `ANNO_FORMAT2=0` schreibt Format 1
/// (byte-gleich zu vorher). Lesen können beide Seiten immer beide Formate.
pub fn format2_an() -> bool {
    std::env::var("ANNO_FORMAT2").map(|v| v != "0").unwrap_or(true)
}

impl<W: Write> Schreiber<W> {
    pub fn new(w: W) -> io::Result<Self> {
        Self::mit_format(w, format2_an())
    }
    pub fn mit_format(mut w: W, v2: bool) -> io::Result<Self> {
        w.write_all(if v2 { MAGIC2 } else { MAGIC })?;
        Ok(Schreiber { w, pos: MAGIC.len() as u64, bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new(), v2 })
    }
    pub fn add(&mut self, chrom: &str, e: Eintrag) -> io::Result<()> {
        if chrom != self.chrom {
            self.leeren()?;
            if self.bloecke.iter().any(|b| b.chrom == chrom) {
                return Err(fehler("Paket: Chromosom kommt zweimal vor"));
            }
            self.chrom = chrom.to_string();
        } else if let Some(l) = self.puffer.last() {
            if e.pos < l.pos {
                return Err(fehler("Paket: Eingabe nicht nach Position sortiert"));
            }
        }
        self.puffer.push(e);
        if self.puffer.len() == BLOCK {
            self.leeren()?;
        }
        Ok(())
    }
    fn leeren(&mut self) -> io::Result<()> {
        if self.puffer.is_empty() {
            return Ok(());
        }
        let b = if self.v2 { block_kodieren2(&self.puffer)? } else { block_kodieren(&self.puffer)? };
        self.w.write_all(&b)?;
        self.bloecke.push(BlockInfo {
            chrom: self.chrom.clone(),
            erste: self.puffer[0].pos,
            letzte: self.puffer.last().unwrap().pos,
            n: self.puffer.len() as u32,
            beginn: self.pos,
            laenge: b.len() as u64,
        });
        self.pos += b.len() as u64;
        self.puffer.clear();
        Ok(())
    }
    pub fn finish(mut self) -> io::Result<W> {
        self.leeren()?;
        verzeichnis_schreiben(&mut self.w, &self.bloecke, self.pos)?;
        self.w.flush()?;
        Ok(self.w)
    }
}

/// Blöcke vor dem Nachschlagen gleichzeitig entpacken; `ANNO_VORLADEN=0` wie vorher
/// (ein Block nach dem anderen). Die Ausgabe ist in beiden Fällen dieselbe.
pub fn vorladen_an() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_VORLADEN").map(|v| v != "0").unwrap_or(true))
}

/// Schreibt Verzeichnis und Schluss; `pos` ist der Beginn des Verzeichnisses.
pub fn verzeichnis_schreiben<W: Write>(w: &mut W, bloecke: &[BlockInfo], pos: u64) -> io::Result<()> {
    let mut v = Vec::new();
    vput(&mut v, bloecke.len() as u64);
    for b in bloecke {
        vput(&mut v, b.chrom.len() as u64);
        v.extend(b.chrom.as_bytes());
        for x in [b.erste as u64, b.letzte as u64, b.n as u64, b.beginn, b.laenge] {
            vput(&mut v, x);
        }
    }
    w.write_all(&v)?;
    w.write_all(&pos.to_le_bytes())?;
    w.write_all(ENDE)
}

/// Ausgabe mit fester Blockgröße, deren volle Blöcke gesammelt und dann
/// gleichzeitig gepackt werden (für `zweiteilen`).
struct Ausgabe {
    w: io::BufWriter<File>,
    pos: u64,
    bloecke: Vec<BlockInfo>,
    chrom: String,
    puffer: Vec<Eintrag>,
    groesse: usize,
    bereit: Vec<(String, Vec<Eintrag>)>,
    n: u64,
}

impl Ausgabe {
    fn neu(pfad: &str, groesse: usize) -> io::Result<Ausgabe> {
        let mut w = io::BufWriter::with_capacity(1 << 22, File::create(pfad)?);
        w.write_all(MAGIC2)?;
        Ok(Ausgabe { w, pos: MAGIC2.len() as u64, bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new(), groesse, bereit: Vec::new(), n: 0 })
    }
    fn add(&mut self, chrom: &str, e: Eintrag) {
        if chrom != self.chrom {
            self.abschliessen();
            self.chrom = chrom.to_string();
        }
        self.puffer.push(e);
        if self.puffer.len() == self.groesse {
            self.abschliessen();
        }
    }
    fn abschliessen(&mut self) {
        if !self.puffer.is_empty() {
            self.bereit.push((self.chrom.clone(), std::mem::take(&mut self.puffer)));
        }
    }
    /// Packt alle bereiten Blöcke gleichzeitig, prüft sie und schreibt sie.
    fn schreiben(&mut self, threads: usize) -> io::Result<()> {
        let bl = std::mem::take(&mut self.bereit);
        let k = threads.max(1).min(bl.len().max(1));
        let mut fertig: Vec<(usize, io::Result<Vec<u8>>)> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..k)
                .map(|j| {
                    let bl = &bl;
                    sc.spawn(move || {
                        (j..bl.len())
                            .step_by(k)
                            .map(|q| {
                                let r = (|| {
                                    let d = block_kodieren2(&bl[q].1)?;
                                    if block_dekodieren2(&d)? != bl[q].1 {
                                        return Err(fehler("Paket: geteilter Block weicht ab"));
                                    }
                                    Ok(d)
                                })();
                                (q, r)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            h.into_iter().flat_map(|x| x.join().unwrap()).collect()
        });
        fertig.sort_by_key(|x| x.0);
        for (q, d) in fertig {
            let d = d?;
            let (c, es) = &bl[q];
            self.w.write_all(&d)?;
            self.bloecke.push(BlockInfo { chrom: c.clone(), erste: es[0].pos, letzte: es.last().unwrap().pos, n: es.len() as u32, beginn: self.pos, laenge: d.len() as u64 });
            self.pos += d.len() as u64;
            self.n += es.len() as u64;
        }
        Ok(())
    }
    fn fertig(mut self, threads: usize) -> io::Result<u64> {
        self.abschliessen();
        self.schreiben(threads)?;
        verzeichnis_schreiben(&mut self.w, &self.bloecke, self.pos)?;
        self.w.flush()?;
        Ok(self.n)
    }
}

/// Schlüssel (siehe `tabelle::zweiteilen`) aller Einträge eines Chromosoms.
pub(crate) fn schluessel_menge(p: &Paket, chrom: &str, threads: usize) -> io::Result<std::collections::HashSet<u64>> {
    let Some(&(a0, a1)) = p.bereiche.get(chrom) else { return Ok(Default::default()) };
    let idx: Vec<usize> = (a0..=a1).collect();
    let k = threads.max(1);
    let teile: Vec<io::Result<Vec<u64>>> = std::thread::scope(|sc| {
        let h: Vec<_> = (0..k)
            .map(|j| {
                let idx = &idx;
                sc.spawn(move || {
                    let mut v = Vec::new();
                    for &i in idx.iter().skip(j).step_by(k) {
                        let b = &p.bloecke[i];
                        for e in dekodieren(&lesen_bei(&p.f, b.beginn, b.laenge as usize)?, p.v2)? {
                            v.push(crate::tabelle::schluessel_pub(e.pos, &e.r#ref, &e.alt));
                        }
                    }
                    Ok(v)
                })
            })
            .collect();
        h.into_iter().map(|x| x.join().unwrap()).collect()
    });
    let mut m = std::collections::HashSet::new();
    for t in teile {
        m.extend(t?);
    }
    Ok(m)
}

/// Teilt ein Paket in häufige Einträge (AF = AC/AN ≥ `schwelle`, Blöcke zu
/// 65.536, Datei `aus`) und seltene (Blöcke zu `klein`, Datei
/// `<aus>.selten`). Eine Probe trifft fast nur häufige Varianten (HG002: 99,7 %
/// der Allele mit AF ≥ 1e-4, in gnomAD aber nur 12 % der Einträge); der
/// häufige Teil wird wie bisher ganz durchlaufen, vom seltenen nur die
/// kleinen Blöcke der Fehlgriffe. Jeder Block wird nach dem Packen geprüft.
/// Gibt (häufig, selten) zurück.
pub fn zweiteilen(ein: &str, aus: &str, schwelle: f64, klein: usize, threads: usize) -> io::Result<(u64, u64)> {
    let p = Paket::open(ein)?;
    if p.selten.is_some() {
        return Err(fehler("Paket: Eingabe ist schon zweigeteilt"));
    }
    let mut f = File::open(ein)?;
    let sp = selten_pfad(aus);
    let (ta, ts) = (format!("{aus}.tmp"), format!("{sp}.tmp"));
    let mut oh = Ausgabe::neu(&ta, BLOCK)?;
    let mut os = Ausgabe::neu(&ts, klein)?;
    let th = threads.max(1);
    let haeufig = |e: &Eintrag| e.an > 0 && e.ac as f64 >= schwelle * e.an as f64;
    for teil in p.bloecke.chunks(th * 4) {
        let mut roh = Vec::with_capacity(teil.len());
        for b in teil {
            let mut d = vec![0u8; b.laenge as usize];
            f.seek(SeekFrom::Start(b.beginn))?;
            f.read_exact(&mut d)?;
            roh.push(d);
        }
        let k = th.min(teil.len());
        let mut es: Vec<(usize, io::Result<Vec<Eintrag>>)> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..k)
                .map(|j| {
                    let roh = &roh;
                    sc.spawn(move || (j..teil.len()).step_by(k).map(|q| (q, dekodieren(&roh[q], p.v2))).collect::<Vec<_>>())
                })
                .collect();
            h.into_iter().flat_map(|x| x.join().unwrap()).collect()
        });
        es.sort_by_key(|x| x.0);
        for (q, r) in es {
            let r = r?;
            if r.len() != teil[q].n as usize {
                return Err(fehler("Paket: Block hat falsche Anzahl"));
            }
            for e in r {
                if haeufig(&e) {
                    oh.add(&teil[q].chrom, e);
                } else {
                    os.add(&teil[q].chrom, e);
                }
            }
        }
        oh.schreiben(th)?;
        os.schreiben(th)?;
    }
    let nh = oh.fertig(th)?;
    let ns = os.fertig(th)?;
    std::fs::rename(&ts, &sp)?;
    std::fs::rename(&ta, aus)?;
    Ok((nh, ns))
}

/// Packt ein Paket (Format 1 oder 2) ins Format 2 um; jeder Block wird nach
/// dem Packen zurückgelesen und mit dem alten verglichen. Gibt die Anzahl
/// Einträge zurück.
pub fn umpacken(ein: &str, aus: &str, threads: usize) -> io::Result<u64> {
    let p = Paket::open(ein)?;
    let v2 = p.v2;
    let mut f = File::open(ein)?;
    let tmp = format!("{aus}.tmp");
    let mut w = io::BufWriter::with_capacity(1 << 22, File::create(&tmp)?);
    w.write_all(MAGIC2)?;
    let (mut pos, mut n) = (MAGIC2.len() as u64, 0u64);
    let mut neu = Vec::with_capacity(p.bloecke.len());
    let th = threads.max(1);
    for teil in p.bloecke.chunks(th * 4) {
        let mut roh = Vec::with_capacity(teil.len());
        for b in teil {
            let mut d = vec![0u8; b.laenge as usize];
            f.seek(SeekFrom::Start(b.beginn))?;
            f.read_exact(&mut d)?;
            roh.push(d);
        }
        let k = th.min(teil.len());
        let mut fertig: Vec<(usize, io::Result<Vec<u8>>)> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..k)
                .map(|j| {
                    let roh = &roh;
                    sc.spawn(move || {
                        (j..teil.len())
                            .step_by(k)
                            .map(|q| {
                                let r = (|| {
                                    let es = dekodieren(&roh[q], v2)?;
                                    if es.len() != teil[q].n as usize {
                                        return Err(fehler("Paket: Block hat falsche Anzahl"));
                                    }
                                    let d2 = block_kodieren2(&es)?;
                                    if block_dekodieren2(&d2)? != es {
                                        return Err(fehler("Paket: umgepackter Block weicht ab"));
                                    }
                                    Ok(d2)
                                })();
                                (q, r)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            h.into_iter().flat_map(|x| x.join().unwrap()).collect()
        });
        fertig.sort_by_key(|x| x.0);
        for (q, d) in fertig {
            let d = d?;
            w.write_all(&d)?;
            neu.push(BlockInfo { beginn: pos, laenge: d.len() as u64, ..teil[q].clone() });
            pos += d.len() as u64;
            n += teil[q].n as u64;
        }
    }
    verzeichnis_schreiben(&mut w, &neu, pos)?;
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, aus)?;
    Ok(n)
}

/// Nachschlagen einer Variante (Paket selbst oder eine `Sicht`).
pub trait Suche {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>>;
}

impl Suche for Paket {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        Paket::suche(self, chrom, pos, r, a)
    }
}

/// Liest `n` Bytes ab `off`, ohne die Dateiposition zu brauchen (mehrere
/// Threads lesen dieselbe Datei).
pub(crate) fn lesen_bei(f: &File, off: u64, n: usize) -> io::Result<Vec<u8>> {
    let mut d = vec![0u8; n];
    #[cfg(unix)]
    std::os::unix::fs::FileExt::read_exact_at(f, &mut d, off)?;
    #[cfg(windows)]
    {
        let mut k = 0;
        while k < n {
            let m = std::os::windows::fs::FileExt::seek_read(f, &mut d[k..], off + k as u64)?;
            if m == 0 {
                return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
            }
            k += m;
        }
    }
    Ok(d)
}

/// Blöcke eines Pakets für eine Gruppe von Positionen: je Block nur die
/// Einträge an diesen Positionen. Braucht das Paket nur lesend, damit mehrere
/// Threads gleichzeitig nachschlagen können (`ANNO_PIPELINE`).
pub struct Sicht<'a> {
    pk: &'a Paket,
    vorrat: std::collections::HashMap<usize, (Vec<u32>, Vec<Eintrag>)>,
}

impl Paket {
    pub fn sicht(&self, stellen: &[(&str, u32)]) -> io::Result<Sicht<'_>> {
        let mut je: Vec<(usize, u32)> = stellen.iter().flat_map(|(c, p)| self.bloecke_bei(c, *p).map(move |i| (i, *p))).collect();
        je.sort_unstable();
        je.dedup();
        let mut vorrat = std::collections::HashMap::new();
        let mut k = 0;
        while k < je.len() {
            let i = je[k].0;
            let nur: Vec<u32> = je[k..].iter().take_while(|x| x.0 == i).map(|x| x.1).collect();
            k += nur.len();
            let b = &self.bloecke[i];
            let d = lesen_bei(&self.f, b.beginn, b.laenge as usize)?;
            let es = block_auszug(&d, self.v2, &nur)?;
            vorrat.insert(i, (nur, es));
        }
        Ok(Sicht { pk: self, vorrat })
    }
}

impl Suche for Sicht<'_> {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        for i in self.pk.bloecke_bei(chrom, pos) {
            let voll;
            let es = match self.vorrat.get(&i) {
                Some((nur, es)) if nur.binary_search(&pos).is_ok() => &es[..],
                _ => {
                    // Nicht vorgemerkt (z. B. andere Schreibweise): ganzer Block.
                    let b = &self.pk.bloecke[i];
                    voll = dekodieren(&lesen_bei(&self.pk.f, b.beginn, b.laenge as usize)?, self.pk.v2)?;
                    &voll[..]
                }
            };
            let s = es.partition_point(|e| e.pos < pos);
            for e in &es[s..] {
                if e.pos != pos {
                    break;
                }
                if e.r#ref == r && e.alt == a {
                    return Ok(Some(e.clone()));
                }
            }
        }
        match &self.pk.selten {
            Some(s) => s.einzeln(chrom, pos, r, a),
            None => Ok(None),
        }
    }
}

/// Ein entpackter Block mit seiner Nummer.
type Entpackt = (usize, Vec<Eintrag>);

/// Liest ein Paket; hält den zuletzt entpackten Block, damit sortierte
/// Abfragen jeden Block nur einmal entpacken.
pub struct Paket {
    f: File,
    pub bloecke: Vec<BlockInfo>,
    /// Blöcke je Chromosom (Beginn, Ende) im Verzeichnis.
    bereiche: std::collections::HashMap<String, (usize, usize)>,
    cache: Option<(usize, Vec<Eintrag>)>,
    /// Gleichzeitig entpackte Blöcke für den nächsten Zeilenblock (`vorladen`).
    vorrat: std::collections::HashMap<usize, (Vec<u32>, Vec<Eintrag>)>,
    /// Format 2 (AWGPAK2)?
    pub v2: bool,
    /// Seltene Einträge in kleinen Blöcken (Datei `<pfad>.selten`, siehe
    /// `zweiteilen`); gesucht wird dort nur, was hier fehlt.
    pub selten: Option<Box<Paket>>,
}

/// Schalter ANNO_SELTEN=0: den seltenen Teil eines zweigeteilten Pakets nicht
/// öffnen (dann fehlen dessen Einträge; nur zum Messen).
pub(crate) fn schalter_selten() -> bool {
    std::env::var("ANNO_SELTEN").map(|v| v != "0").unwrap_or(true)
}

/// Pfad des seltenen Teils zu einem Paket- oder Tabellenpfad.
pub fn selten_pfad(pfad: &str) -> String {
    format!("{pfad}.selten")
}

fn dekodieren(d: &[u8], v2: bool) -> io::Result<Vec<Eintrag>> {
    if v2 {
        block_dekodieren2(d)
    } else {
        block_dekodieren(d)
    }
}

impl Paket {
    pub fn open(pfad: &str) -> io::Result<Paket> {
        let mut f = File::open(pfad)?;
        let mut m = [0u8; 8];
        f.read_exact(&mut m)?;
        if &m != MAGIC && &m != MAGIC2 {
            return Err(fehler("Paket: kein AWGPAK1/AWGPAK2"));
        }
        let v2 = &m == MAGIC2;
        let len = f.seek(SeekFrom::End(0))?;
        if len < 32 {
            return Err(fehler("Paket: zu kurz"));
        }
        f.seek(SeekFrom::End(-16))?;
        let mut t = [0u8; 16];
        f.read_exact(&mut t)?;
        if &t[8..] != ENDE {
            return Err(fehler("Paket: Ende fehlt (unvollständige Datei?)"));
        }
        let vbeg = u64::from_le_bytes(t[..8].try_into().unwrap());
        if vbeg < 8 || vbeg > len - 16 {
            return Err(fehler("Paket: Verzeichnis außerhalb"));
        }
        f.seek(SeekFrom::Start(vbeg))?;
        let mut v = vec![0u8; (len - 16 - vbeg) as usize];
        f.read_exact(&mut v)?;
        let mut i = 0;
        let n = vget(&v, &mut i)? as usize;
        let mut bloecke = Vec::with_capacity(n);
        for _ in 0..n {
            let l = vget(&v, &mut i)? as usize;
            let chrom = String::from_utf8_lossy(v.get(i..i + l).ok_or_else(|| fehler("Paket: Verzeichnis abgeschnitten"))?).into_owned();
            i += l;
            let mut x = [0u64; 5];
            for y in x.iter_mut() {
                *y = vget(&v, &mut i)?;
            }
            bloecke.push(BlockInfo { chrom, erste: x[0] as u32, letzte: x[1] as u32, n: x[2] as u32, beginn: x[3], laenge: x[4] });
        }
        let mut bereiche: std::collections::HashMap<String, (usize, usize)> = Default::default();
        for (i, b) in bloecke.iter().enumerate() {
            let e = bereiche.entry(b.chrom.clone()).or_insert((i, i));
            if e.1 + 1 != i && e.0 != i {
                return Err(fehler("Paket: Blöcke eines Chromosoms nicht zusammenhängend"));
            }
            e.1 = i;
            if i > e.0 && bloecke[i - 1].letzte > b.erste {
                return Err(fehler("Paket: Blöcke nicht nach Position sortiert"));
            }
        }
        let sp = selten_pfad(pfad);
        let selten = if schalter_selten() && std::path::Path::new(&sp).exists() { Some(Box::new(Paket::open(&sp)?)) } else { None };
        Ok(Paket { f, bloecke, bereiche, cache: None, vorrat: Default::default(), v2, selten })
    }

    /// Blöcke, in denen eine Position stehen kann.
    fn bloecke_bei(&self, chrom: &str, pos: u32) -> std::ops::Range<usize> {
        let Some(&(a0, a1)) = self.bereiche.get(chrom) else { return 0..0 };
        let erster = a0 + self.bloecke[a0..=a1].partition_point(|b| b.letzte < pos);
        let n = self.bloecke[erster..=a1.max(erster.saturating_sub(1))].iter().take_while(|b| b.erste <= pos).count();
        erster..erster + n
    }

    /// Entpackt alle Blöcke für diese Positionen gleichzeitig und behält von
    /// jedem Block nur die Einträge an diesen Positionen (das Entpacken ist der
    /// teure Schritt; Einträge anzulegen kostete im Format 2 mehr als das
    /// Entpacken selbst). Der Vorrat aus früheren Aufrufen fällt weg.
    pub fn vorladen(&mut self, stellen: &[(&str, u32)], threads: usize) -> io::Result<()> {
        let mut je: Vec<(usize, u32)> = stellen.iter().flat_map(|(c, p)| self.bloecke_bei(c, *p).map(move |i| (i, *p))).collect();
        je.sort_unstable();
        je.dedup();
        self.vorrat.clear();
        let mut roh: Vec<(usize, Vec<u8>, Vec<u32>)> = Vec::new();
        for (i, p) in je {
            if roh.last().map(|r| r.0) != Some(i) {
                let b = &self.bloecke[i];
                let mut d = vec![0u8; b.laenge as usize];
                self.f.seek(SeekFrom::Start(b.beginn))?;
                self.f.read_exact(&mut d)?;
                roh.push((i, d, Vec::new()));
            }
            roh.last_mut().unwrap().2.push(p);
        }
        let t = threads.max(1).min(roh.len().max(1));
        let v2 = self.v2;
        let teile: Vec<io::Result<Vec<Entpackt>>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..t)
                .map(|k| {
                    let roh = &roh;
                    sc.spawn(move || roh.iter().skip(k).step_by(t).map(|(i, d, nur)| block_auszug(d, v2, nur).map(|es| (*i, es))).collect())
                })
                .collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        let mut nur: std::collections::HashMap<usize, Vec<u32>> = roh.into_iter().map(|(i, _, n)| (i, n)).collect();
        for teil in teile {
            for (i, es) in teil? {
                self.vorrat.insert(i, (nur.remove(&i).unwrap_or_default(), es));
            }
        }
        Ok(())
    }

    pub fn block(&mut self, i: usize) -> io::Result<&[Eintrag]> {
        if self.cache.as_ref().map(|c| c.0) != Some(i) {
            let b = &self.bloecke[i];
            let mut d = vec![0u8; b.laenge as usize];
            self.f.seek(SeekFrom::Start(b.beginn))?;
            self.f.read_exact(&mut d)?;
            let es = dekodieren(&d, self.v2)?;
            if es.len() != b.n as usize {
                return Err(fehler("Paket: Block hat falsche Anzahl"));
            }
            self.cache = Some((i, es));
        }
        Ok(&self.cache.as_ref().unwrap().1)
    }

    /// Sucht eine Variante (REF/ALT minimal und links ausgerichtet wie in gnomAD).
    pub fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        let e = self.suche_hier(chrom, pos, r, a)?;
        match (&e, &self.selten) {
            (None, Some(s)) => s.einzeln(chrom, pos, r, a),
            _ => Ok(e),
        }
    }

    /// Sucht eine Variante nur lesend: je möglichem Block ein Auszug an dieser
    /// Position (für den seltenen Teil mit kleinen Blöcken).
    pub fn einzeln(&self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        for i in self.bloecke_bei(chrom, pos) {
            let b = &self.bloecke[i];
            let es = block_auszug(&lesen_bei(&self.f, b.beginn, b.laenge as usize)?, self.v2, &[pos])?;
            if let Some(e) = es.into_iter().find(|e| e.pos == pos && e.r#ref == r && e.alt == a) {
                return Ok(Some(e));
            }
        }
        Ok(None)
    }

    fn suche_hier(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        // Blöcke eines Chromosoms liegen hintereinander und sind nach Position sortiert;
        // eine Position kann an einer Blockgrenze in zwei Blöcken stehen.
        for i in self.bloecke_bei(chrom, pos) {
            let es = match self.vorrat.get(&i) {
                Some((nur, es)) if nur.binary_search(&pos).is_ok() => &es[..],
                _ => self.block(i)?,
            };
            let s = es.partition_point(|e| e.pos < pos);
            for e in &es[s..] {
                if e.pos != pos {
                    break;
                }
                if e.r#ref == r && e.alt == a {
                    return Ok(Some(e.clone()));
                }
            }
        }
        Ok(None)
    }
}

/// Bringt REF/ALT in die Form von gnomAD (gleiches Ende und gleicher Anfang
/// gekürzt, eine Base bleibt stehen); liefert die neue Position.
pub fn minimal(pos: u32, r: &[u8], a: &[u8]) -> (u32, Vec<u8>, Vec<u8>) {
    let (mut r, mut a) = (r, a);
    while r.len() > 1 && a.len() > 1 && r[r.len() - 1] == a[a.len() - 1] {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    let mut p = pos;
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r = &r[1..];
        a = &a[1..];
        p += 1;
    }
    (p, r.to_vec(), a.to_vec())
}

/// Liest eine Zeile der Paket-TSV (`anno-wgs-paket gnomad`). None, wenn AC_joint 0 ist.
pub fn tsv_eintrag(l: &str) -> io::Result<Option<(String, Eintrag)>> {
    let c: Vec<&str> = l.split('\t').collect();
    if c.len() != 28 {
        return Err(fehler("TSV: erwartet 28 Spalten"));
    }
    let zahl = |s: &str| -> io::Result<u64> {
        if s == "." { Ok(0) } else { s.parse().map_err(|_| fehler("TSV: keine Zahl")) }
    };
    let ac = zahl(c[5])?;
    if ac == 0 {
        return Ok(None);
    }
    let mut e = Eintrag {
        pos: c[1].parse().map_err(|_| fehler("TSV: POS"))?,
        r#ref: c[2].as_bytes().to_vec(),
        alt: c[3].as_bytes().to_vec(),
        filter: format!("{}|{}|{}", c[4], c[26], c[27]),
        ac,
        an: zahl(c[6])?,
        nhomalt: zahl(c[7])?,
        ..Default::default()
    };
    if c[8] != "." {
        let v: f64 = c[8].parse().map_err(|_| fehler("TSV: FAF"))?;
        e.faf = (v * 1e8).round() as u64;
        if e.faf == 0 || fmt6(e.faf as f64 / 1e8) != c[8] {
            return Err(fehler(&format!("TSV: FAF {} nicht im 1e-8-Raster darstellbar", c[8])));
        }
    }
    e.grpmax = if c[9] == "." {
        0
    } else {
        1 + GRUPPEN.iter().position(|g| *g == c[9]).ok_or_else(|| fehler("TSV: grpmax"))? as u8
    };
    for g in 0..8 {
        e.gac[g] = zahl(c[10 + 2 * g])?;
        if e.gac[g] > 0 {
            e.gan[g] = zahl(c[11 + 2 * g])?;
        }
    }
    Ok(Some((c[0].to_string(), e)))
}

/// Schreibt einen Eintrag als TSV-Zeile wie `anno-wgs-paket gnomad`; Gruppen-AN
/// ohne Gruppen-AC (nicht gespeichert) als "-".
pub fn tsv_zeile(chrom: &str, e: &Eintrag) -> String {
    let f: Vec<&str> = e.filter.splitn(3, '|').collect();
    let mut s = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        chrom,
        e.pos,
        String::from_utf8_lossy(&e.r#ref),
        String::from_utf8_lossy(&e.alt),
        f[0],
        e.ac,
        e.an,
        e.nhomalt,
        e.faf_text(),
        e.grpmax_text()
    );
    for g in 0..8 {
        s.push_str(&format!("\t{}", e.gac[g]));
        if e.gac[g] > 0 { s.push_str(&format!("\t{}", e.gan[g])) } else { s.push_str("\t-") }
    }
    s.push_str(&format!("\t{}\t{}", f.get(1).unwrap_or(&"."), f.get(2).unwrap_or(&".")));
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fmt6_wie_gnomad() {
        for s in ["0.0151934", "4.41200e-05", "0.000697920", "6.51000e-06", "0.00795797", "0.100000", "1.00000"] {
            let v: f64 = s.parse().unwrap();
            assert_eq!(fmt6(((v * 1e8).round()) / 1e8), s);
        }
    }

    #[test]
    fn fmt6_wie_vorher() {
        let mut z = 12345u64;
        let mut xs: Vec<f64> = vec![1.0, 0.1, 0.999_999_5, 0.000_099_999_95, 0.000_1, 9.999_995e-5, 0.5, 1e-4, 1e-5];
        for _ in 0..200_000 {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let an = (z >> 40) % 2_000_000 + 1;
            let ac = (z >> 8) % an + 1;
            xs.push(ac as f64 / an as f64);
            xs.push(((z >> 20) % 100_000_000) as f64 / 1e8);
        }
        for v in xs {
            assert_eq!(fmt6(v), fmt6_alt(v), "{v}");
        }
    }

    #[test]
    fn fmt6_ganzzahlig_wie_format() {
        // Alle Brüche ac/an bis an = 3000, Zweierbrüche (genaue halbe Stellen)
        // und Zufallswerte: die ganzzahligen Ziffern gleichen "{:.5e}".
        let mut xs: Vec<f64> = Vec::new();
        for an in 1..=3000u64 {
            for ac in 1..=an {
                xs.push(ac as f64 / an as f64);
            }
        }
        for k in 1..60 {
            for m in [1u64, 3, 5, 7, 99, 12345, 1_000_001, 999_999, 1_953_125] {
                xs.push(m as f64 / (1u64 << k) as f64);
            }
        }
        let mut z = 99u64;
        for _ in 0..300_000 {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            xs.push(f64::from_bits(0x3EE0_0000_0000_0000 + (z >> 12) % 0x0130_0000_0000_0000));
        }
        let mut n = 0;
        for v in xs {
            if let Some((q, ex)) = sechs_ziffern(v) {
                n += 1;
                let s = format!("{:.5e}", v);
                let (m, e) = s.split_once('e').unwrap();
                assert_eq!(e.parse::<i32>().unwrap(), ex, "{v}");
                assert_eq!(m.replace('.', "").parse::<u32>().unwrap(), q, "{v}");
            }
        }
        assert!(n > 4_000_000, "{n}");
    }

    #[test]
    fn block_hin_und_zurueck() {
        let zeilen = [
            "chr21\t5030240\tAC\tA\tPASS\t19\t3780\t1\t0.0151934\tsas\t0\t680\t0\t556\t0\t60\t5\t244\t0\t146\t0\t30\t3\t1702\t8\t262\t.\tAC0",
            "chr21\t5030319\tC\tG\tGENOMES_FILTERED\t3\t16838\t0\t0.00124174\teas\t0\t3524\t0\t1832\t0\t384\t3\t658\t0\t1342\t0\t74\t0\t8002\t0\t634\t.\tAS_VQSR",
            "chr21\t5030319\tC\tT\tGENOMES_FILTERED\t2\t16838\t0\t4.41200e-05\tnfe\t0\t3524\t0\t1832\t0\t384\t0\t658\t0\t1342\t0\t74\t2\t8002\t0\t634\t.\tAS_VQSR",
            "chr21\t5097843\tG\tA\tPASS\t200000\t200500\t99000\t0.900000\tmid\t19691\t19712\t12212\t12220\t2906\t2906\t4350\t4350\t8881\t8888\t238\t238\t60163\t60406\t3128\t3130\t.\t.",
            "chr21\t5100000\tA\tG\tPASS\t1\t150000\t0\t.\t.\t0\t1\t0\t1\t0\t1\t0\t1\t0\t1\t0\t1\t0\t1\t0\t1\t.\t.",
        ];
        let es: Vec<Eintrag> = zeilen.iter().map(|z| tsv_eintrag(z).unwrap().unwrap().1).collect();
        let b = block_kodieren(&es).unwrap();
        let zur = block_dekodieren(&b).unwrap();
        assert_eq!(es, zur);
        assert_eq!(zur[3].grpmax_text(), "mid");
        assert_eq!(zur[0].faf_text(), "0.0151934");
        assert_eq!(tsv_zeile("chr21", &zur[4]).split('\t').nth(11), Some("-"));
        // Format 2 liefert dieselben Einträge, auch bei vielen Zeilen.
        let viele: Vec<Eintrag> = (0..3000).map(|k| { let mut e = es[k % 5].clone(); e.pos = 5_000_000 + k as u32 * 7; e }).collect();
        for x in [&es[..], &viele[..]] {
            assert_eq!(block_dekodieren2(&block_kodieren2(x).unwrap()).unwrap(), x);
        }
        // Auszug mit Überspringen gleich Auszug Eintrag für Eintrag, in allen
        // drei Aufbauten (Format 1, Format 2 mit und ohne Bitfeld).
        let nur: Vec<u32> = viele.iter().enumerate().filter(|(k, _)| k % 37 == 3 || k % 101 == 0).map(|(_, e)| e.pos).collect();
        let soll: Vec<Eintrag> = viele.iter().filter(|e| nur.contains(&e.pos)).cloned().collect();
        let b2 = block_kodieren2(&viele).unwrap();
        let b1 = block_kodieren(&viele).unwrap();
        for (b, v2) in [(&b1, false), (&b2, true)] {
            for ohne_maske in [false, true] {
                let (n, mut sp, mut g) = if v2 { stroeme2(b).unwrap() } else { stroeme1(b).unwrap() };
                if ohne_maske && g.len() == 17 {
                    continue;
                }
                let a = aus_spalten_springen(n, &mut sp, &mut g, &nur).unwrap();
                assert_eq!(a, soll);
                let (n, mut sp, mut g) = if v2 { stroeme2(b).unwrap() } else { stroeme1(b).unwrap() };
                assert_eq!(aus_spalten_alt(n, &mut sp, &mut g, Some(&nur)).unwrap(), soll);
            }
        }
    }

    #[test]
    fn minimal_wie_gnomad() {
        assert_eq!(minimal(10, b"CAA", b"CA"), (10, b"CA".to_vec(), b"C".to_vec()));
        assert_eq!(minimal(10, b"CAT", b"CGT"), (11, b"A".to_vec(), b"G".to_vec()));
        assert_eq!(minimal(10, b"ATTT", b"ATTTT"), (10, b"A".to_vec(), b"AT".to_vec()));
        assert_eq!(minimal(10, b"G", b"A"), (10, b"G".to_vec(), b"A".to_vec()));
    }

    #[test]
    fn paket_suche() {
        let z = "chr21\t5030319\tC\tT\tPASS\t2\t16838\t0\t.\tnfe\t0\t3524\t0\t1832\t0\t384\t0\t658\t0\t1342\t0\t74\t2\t8002\t0\t634\t.\t.";
        let (c, e) = tsv_eintrag(z).unwrap().unwrap();
        for v2 in [false, true] {
            let mut s = Schreiber::mit_format(Vec::new(), v2).unwrap();
            s.add(&c, e.clone()).unwrap();
            let v = s.finish().unwrap();
            let p = std::env::temp_dir().join(format!("awgp-test-{}-{v2}.agp", std::process::id()));
            std::fs::write(&p, &v).unwrap();
            let mut pk = Paket::open(p.to_str().unwrap()).unwrap();
            assert_eq!(pk.v2, v2);
            assert_eq!(pk.suche("chr21", 5030319, b"C", b"T").unwrap(), Some(e.clone()));
            assert_eq!(pk.suche("chr21", 5030319, b"C", b"G").unwrap(), None);
            assert_eq!(pk.suche("chr22", 5030319, b"C", b"T").unwrap(), None);
            std::fs::remove_file(p).ok();
        }
    }

    /// Zweigeteiltes Paket und zweigeteilte Tabelle finden dasselbe wie das
    /// ungeteilte, auch über Blockgrenzen und mit mehreren Allelen je Position.
    #[test]
    fn zweiteilen_gleich() {
        let basis = "chr21\t5030319\tC\tT\tPASS\t2\t16838\t0\t.\tnfe\t0\t3524\t0\t1832\t0\t384\t0\t658\t0\t1342\t0\t74\t2\t8002\t0\t634\t.\t.";
        let (_, e0) = tsv_eintrag(basis).unwrap().unwrap();
        let alts: [&[u8]; 3] = [b"A", b"G", b"T"];
        let mut alle: Vec<(String, Eintrag)> = Vec::new();
        for (c, n) in [("chr1", 70_000u32), ("chr2", 7000)] {
            for k in 0..n {
                let mut e = e0.clone();
                e.pos = 1000 + k / 3;
                e.r#ref = b"C".to_vec();
                e.alt = alts[(k % 3) as usize].to_vec();
                e.an = 20_000;
                e.ac = if k % 11 == 0 { 50 } else { 1 + (k % 2) as u64 };
                alle.push((c.to_string(), e));
            }
        }
        let d = std::env::temp_dir().join(format!("awgp-zwei-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let pf = |n: &str| d.join(n).to_str().unwrap().to_string();
        let mut s = Schreiber::mit_format(Vec::new(), true).unwrap();
        for (c, e) in &alle {
            s.add(c, e.clone()).unwrap();
        }
        std::fs::write(pf("g.agp"), s.finish().unwrap()).unwrap();
        let (h, sl) = zweiteilen(&pf("g.agp"), &pf("g2.agp"), 1e-3, 512, 3).unwrap();
        assert_eq!(h + sl, alle.len() as u64);
        assert!(h > 0 && sl > 0);
        let mut ganz = Paket::open(&pf("g.agp")).unwrap();
        let mut zwei = Paket::open(&pf("g2.agp")).unwrap();
        assert!(zwei.selten.is_some());
        let stellen: Vec<(&str, u32)> = alle.iter().step_by(13).map(|(c, e)| (c.as_str(), e.pos)).collect();
        let mut sicht = zwei.sicht(&stellen).unwrap();
        for (k, (c, e)) in alle.iter().enumerate().step_by(13) {
            let a = ganz.suche(c, e.pos, &e.r#ref, &e.alt).unwrap();
            assert_eq!(a.as_ref(), Some(e));
            assert_eq!(sicht.suche(c, e.pos, &e.r#ref, &e.alt).unwrap(), a, "{k}");
        }
        assert_eq!(sicht.suche("chr1", 1000, b"C", b"C").unwrap(), None);
        assert_eq!(sicht.suche("chr3", 1000, b"C", b"A").unwrap(), None);
        drop(sicht);
        for (c, e) in alle.iter().step_by(35) {
            assert_eq!(zwei.suche(c, e.pos, &e.r#ref, &e.alt).unwrap().as_ref(), Some(e));
        }
        // Tabelle nach dem häufigen Teil: Zeilen mit mehreren Treffern je Variante.
        let mut ts = crate::tabelle::Schreiber::mit_format(Vec::new(), &["ID"], true).unwrap();
        let mut zeilen = Vec::new();
        for (c, e) in alle.iter().step_by(2) {
            for w in 0..(1 + e.pos % 2) {
                let z = crate::tabelle::Zeile { pos: e.pos, r#ref: e.r#ref.clone(), alt: e.alt.clone(), felder: vec![format!("{}", e.pos * 3 + w).into_bytes()] };
                ts.add(c, z.clone()).unwrap();
                zeilen.push((c.clone(), z));
            }
        }
        std::fs::write(pf("r.awt"), ts.finish().unwrap()).unwrap();
        let (h, sl) = crate::tabelle::zweiteilen(&pf("r.awt"), &pf("r2.awt"), &pf("g2.agp"), 512, 2).unwrap();
        assert_eq!(h + sl, zeilen.len() as u64);
        assert!(h > 0 && sl > 0);
        let mut tg = crate::tabelle::Tabelle::open(&pf("r.awt")).unwrap();
        let tz = crate::tabelle::Tabelle::open(&pf("r2.awt")).unwrap();
        let mut sicht = tz.sicht(&stellen).unwrap();
        use crate::tabelle::Suche as _;
        for (c, z) in zeilen.iter().step_by(11) {
            let a = tg.suche(c, z.pos, &z.r#ref, &z.alt).unwrap();
            assert!(!a.is_empty());
            assert_eq!(sicht.suche(c, z.pos, &z.r#ref, &z.alt).unwrap(), a);
        }
        drop(sicht);
        std::fs::remove_dir_all(d).ok();
    }
}
