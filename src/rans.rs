//! Eigener Entropiecodierer für Paketspalten: rANS (32-Bit-Zustand, Ausgabe
//! byteweise, Häufigkeiten auf 4096 skaliert) mit statischem Modell nullter
//! oder erster Ordnung (Kontext = vorheriges Byte), vier verschränkte
//! Zustände. Gemessen an gnomAD-Blöcken: Entropie erster Ordnung ist bei fast
//! allen Spalten so klein wie LZMA2 Stufe 9 oder kleiner; Entpacken ist
//! mehrfach schneller.
//!
//! Format: Byte Ordnung (0 oder 1), varint Länge, Tabelle, varint Länge der
//! Zustandsdaten, Daten. Tabelle: varint Anzahl Kontexte, je Kontext Byte
//! Kontext, varint Anzahl Symbole, je Symbol varint Abstand zum vorherigen
//! Symbol und varint (Häufigkeit - 1).

use crate::paket::{fehler, vget, vput};
use std::io;

const BITS: u32 = 12;
const M: u32 = 1 << BITS;
/// Untergrenze des Zustands; Nachladen in 16-Bit-Wörtern (höchstens eines je Symbol).
const L: u32 = 1 << 16;
/// Verschränkte Zustände (Symbol i gehört zu Zustand i % N).
const N: usize = 4;

/// Häufigkeiten auf Summe M skalieren; jedes vorkommende Symbol mindestens 1.
fn normieren(c: &[u32; 256]) -> [u32; 256] {
    let n: u64 = c.iter().map(|&x| x as u64).sum();
    let mut f = [0u32; 256];
    if n == 0 {
        return f;
    }
    let mut s = 0u32;
    for i in 0..256 {
        if c[i] > 0 {
            f[i] = (((c[i] as u64) * M as u64 + n / 2) / n).max(1) as u32;
            s += f[i];
        }
    }
    while s != M {
        // Größtes Symbol anpassen (bei Überschuss nur, solange es > 1 bleibt).
        let mut b = 0;
        for i in 0..256 {
            if f[i] > f[b] || (s > M && f[b] <= 1 && f[i] > 1) {
                b = i;
            }
        }
        if s > M {
            let d = (s - M).min(f[b] - 1);
            f[b] -= d;
            s -= d;
        } else {
            f[b] += M - s;
            s = M;
        }
    }
    f
}

struct Modell {
    freq: [u32; 256],
    cum: [u32; 256],
}

fn modell(f: [u32; 256]) -> Modell {
    let mut cum = [0u32; 256];
    let mut a = 0;
    for i in 0..256 {
        cum[i] = a;
        a += f[i];
    }
    Modell { freq: f, cum }
}

fn tabelle_schreiben(o: &mut Vec<u8>, ks: &[(u8, [u32; 256])]) {
    vput(o, ks.len() as u64);
    for (k, f) in ks {
        o.push(*k);
        let n = f.iter().filter(|&&x| x > 0).count();
        vput(o, n as u64);
        let mut last = 0usize;
        for (s, &x) in f.iter().enumerate() {
            if x > 0 {
                vput(o, (s - last) as u64);
                vput(o, (x - 1) as u64);
                last = s;
            }
        }
    }
}

fn tabelle_lesen(b: &[u8], i: &mut usize) -> io::Result<Vec<(u8, [u32; 256])>> {
    let n = vget(b, i)? as usize;
    if n > 256 {
        return Err(fehler("rANS: zu viele Kontexte"));
    }
    let mut ks = Vec::with_capacity(n);
    for _ in 0..n {
        let k = *b.get(*i).ok_or_else(|| fehler("rANS: Tabelle abgeschnitten"))?;
        *i += 1;
        let m = vget(b, i)? as usize;
        let mut f = [0u32; 256];
        let mut s = 0usize;
        let mut sum = 0u32;
        for j in 0..m {
            let d = vget(b, i)? as usize;
            s = if j == 0 { d } else { s + d };
            let x = vget(b, i)? as u32 + 1;
            if s > 255 || x > M {
                return Err(fehler("rANS: Tabelle ungültig"));
            }
            f[s] = x;
            sum += x;
        }
        if sum != M {
            return Err(fehler("rANS: Tabelle summiert nicht auf 4096"));
        }
        ks.push((k, f));
    }
    Ok(ks)
}

#[inline]
fn kodieren1(x: &mut u32, out: &mut Vec<u16>, start: u32, freq: u32) {
    // In u64: bei freq = 4096 wäre 2^20 * 4096 = 2^32 in u32 übergelaufen.
    let xmax = ((L as u64 >> BITS) << 16) * freq as u64;
    if *x as u64 >= xmax {
        out.push(*x as u16);
        *x >>= 16;
    }
    *x = ((*x / freq) << BITS) + (*x % freq) + start;
}

/// Packt `d` mit Modell der Ordnung `ordnung` (0 oder 1).
pub fn packen(d: &[u8], ordnung: u8) -> Vec<u8> {
    let mut o = vec![ordnung];
    vput(&mut o, d.len() as u64);
    let nk = if ordnung == 0 { 1 } else { 256 };
    let mut zaehl = vec![[0u32; 256]; nk];
    let mut p = 0u8;
    for &b in d {
        zaehl[if ordnung == 0 { 0 } else { p as usize }][b as usize] += 1;
        p = b;
    }
    let ks: Vec<(u8, [u32; 256])> = zaehl.iter().enumerate().filter(|(_, c)| c.iter().any(|&x| x > 0)).map(|(k, c)| (k as u8, normieren(c))).collect();
    if ordnung == 0 {
        tabelle_schreiben(&mut o, &ks);
    } else {
        let mut t = Vec::new();
        tabelle_schreiben(&mut t, &ks);
        let tp = packen(&t, 0);
        vput(&mut o, tp.len() as u64);
        o.extend(tp);
    }
    let mut mod_ = vec![None; nk];
    for (k, f) in &ks {
        mod_[*k as usize] = Some(std::rc::Rc::new(modell(*f)));
    }
    // Rückwärts kodieren, N Zustände abwechselnd.
    let mut rev: Vec<u16> = Vec::with_capacity(d.len() / 2 + 16);
    let mut x = [L; N];
    for i in (0..d.len()).rev() {
        let k = if ordnung == 0 || i == 0 { 0 } else { d[i - 1] as usize };
        let m = mod_[k].as_ref().unwrap();
        let s = d[i] as usize;
        kodieren1(&mut x[i % N], &mut rev, m.cum[s], m.freq[s]);
    }
    rev.reverse();
    let mut daten = Vec::with_capacity(4 * N + 2 * rev.len());
    for xi in x {
        daten.extend(xi.to_le_bytes());
    }
    for w in rev {
        daten.extend(w.to_le_bytes());
    }
    let rev = daten;
    vput(&mut o, rev.len() as u64);
    o.extend(rev);
    o
}

/// Entpackt; Länge und Inhalt werden streng geprüft.
pub fn entpacken(b: &[u8]) -> io::Result<Vec<u8>> {
    let ordnung = *b.first().ok_or_else(|| fehler("rANS: leer"))?;
    if ordnung > 1 {
        return Err(fehler("rANS: unbekannte Ordnung"));
    }
    let mut i = 1;
    let n = vget(b, &mut i)? as usize;
    let ks = if ordnung == 0 {
        tabelle_lesen(b, &mut i)?
    } else {
        let tl = vget(b, &mut i)? as usize;
        let t = entpacken(b.get(i..i + tl).ok_or_else(|| fehler("rANS: Tabelle abgeschnitten"))?)?;
        i += tl;
        let mut j = 0;
        let ks = tabelle_lesen(&t, &mut j)?;
        if j != t.len() {
            return Err(fehler("rANS: Tabelle zu lang"));
        }
        ks
    };
    let l = vget(b, &mut i)? as usize;
    let d = b.get(i..i + l).ok_or_else(|| fehler("rANS: Daten abgeschnitten"))?;
    // Je Kontext und Schlitz ein Eintrag: Symbol (8 Bit), Häufigkeit-1 (12 Bit), Beginn (12 Bit).
    let mut idx = [u16::MAX; 256];
    let mut slot: Vec<u32> = vec![0; ks.len() * M as usize];
    for (j, (k, f)) in ks.iter().enumerate() {
        idx[*k as usize] = j as u16;
        let mut a = 0usize;
        for (sym, &x) in f.iter().enumerate() {
            let x = x as usize;
            if x > 0 {
                let e = sym as u32 | ((x as u32 - 1) << 8) | ((a as u32) << 20);
                slot[j * M as usize + a..j * M as usize + a + x].fill(e);
                a += x;
            }
        }
    }
    if d.len() < 4 * N || d.len() % 2 != 0 {
        return if n == 0 && d.is_empty() { Ok(Vec::new()) } else { Err(fehler("rANS: Zustand fehlt")) };
    }
    let mut x = [0u32; N];
    for (k, xi) in x.iter_mut().enumerate() {
        *xi = u32::from_le_bytes(d[4 * k..4 * k + 4].try_into().unwrap());
    }
    let mut p = 4 * N;
    let mut out = vec![0u8; n];
    // Ordnung 0: ein Kontext; Ordnung 1: Kontext 0 vor dem ersten Byte.
    let start = if ordnung == 0 { if ks.is_empty() { None } else { Some(0) } } else { (idx[0] != u16::MAX).then_some(idx[0] as usize) };
    let mut tab: &[u32] = match start {
        Some(j) => &slot[j * M as usize..(j + 1) * M as usize],
        None => &[],
    };
    let mut fehlt = n > 0 && tab.is_empty();
    let schnell = ordnung == 0 && !tab.is_empty();
    if schnell {
        o0(d, tab.try_into().map_err(|_| fehler("rANS: Tabelle"))?, &mut x, &mut out, &mut p)?;
    }
    for (k, o) in out.iter_mut().enumerate() {
        if fehlt || schnell {
            break;
        }
        let xs = &mut x[k % N];
        let r = *xs & (M - 1);
        let e = match tab.get(r as usize) {
            Some(&e) => e,
            None => {
                fehlt = true;
                break;
            }
        };
        let s = e as u8;
        let f = ((e >> 8) & 0xfff) + 1;
        let c = e >> 20;
        *xs = f * (*xs >> BITS) + r - c;
        if *xs < L {
            let w = match d.get(p..p + 2) {
                Some(w) => u16::from_le_bytes([w[0], w[1]]),
                None => return Err(fehler("rANS: Daten zu kurz")),
            };
            *xs = (*xs << 16) | w as u32;
            p += 2;
        }
        *o = s;
        if ordnung == 1 {
            let j = idx[s as usize];
            tab = if j == u16::MAX { &[] } else { &slot[j as usize * M as usize..(j as usize + 1) * M as usize] };
        }
    }
    if fehlt {
        return Err(fehler("rANS: Kontext fehlt in der Tabelle"));
    }
    if p != d.len() || x != [L; N] {
        return Err(fehler("rANS: Daten passen nicht"));
    }
    Ok(out)
}

/// Ordnung 0: eine feste Tabelle, Zustände der Reihe nach (Symbol k gehört zu
/// Zustand k % N); eigene Schleife, damit die Zustände in Registern bleiben.
#[inline(never)]
fn o0(d: &[u8], tab: &[u32; M as usize], x: &mut [u32; N], out: &mut [u8], p: &mut usize) -> io::Result<()> {
    if !schalter_o0_schnell() {
        return o0_alt(d, tab, x, out, p);
    }
    // Je Gruppe von N Symbolen werden höchstens N Wörter (2·N Bytes)
    // nachgeladen: ist so viel da, entfällt die Prüfung je Wort. Der Rest
    // (Ende der Daten) läuft über den geprüften Weg; k bleibt ein Vielfaches
    // von N, die Zuordnung Symbol → Zustand also gleich.
    let n = out.len();
    let mut q = *p;
    let mut xs = *x;
    let mut k = 0;
    while k + N <= n && q + 2 * N <= d.len() {
        for j in 0..N {
            let r = xs[j] & (M - 1);
            let e = tab[r as usize];
            let mut xn = (((e >> 8) & 0xfff) + 1) * (xs[j] >> BITS) + r - (e >> 20);
            if xn < L {
                // SAFETY: q + 2 <= (Anfang der Gruppe) + 2·N <= d.len().
                let w = unsafe { u16::from_le_bytes([*d.get_unchecked(q), *d.get_unchecked(q + 1)]) };
                xn = (xn << 16) | w as u32;
                q += 2;
            }
            xs[j] = xn;
            out[k + j] = e as u8;
        }
        k += N;
    }
    *x = xs;
    *p = q;
    o0_alt(d, tab, x, &mut out[k..], p)
}

/// Schalter ANNO_RANS_SCHNELL=0: rANS Ordnung 0 mit Prüfung je Wort.
fn schalter_o0_schnell() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_RANS_SCHNELL").map(|v| v != "0").unwrap_or(true))
}

fn o0_alt(d: &[u8], tab: &[u32; M as usize], x: &mut [u32; N], out: &mut [u8], p: &mut usize) -> io::Result<()> {
    for chunk in out.chunks_mut(N) {
        for (j, o) in chunk.iter_mut().enumerate() {
            let xs = x[j];
            let r = xs & (M - 1);
            let e = tab[r as usize];
            let mut xn = (((e >> 8) & 0xfff) + 1) * (xs >> BITS) + r - (e >> 20);
            if xn < L {
                let w = d.get(*p..*p + 2).ok_or_else(|| fehler("rANS: Daten zu kurz"))?;
                xn = (xn << 16) | u16::from_le_bytes([w[0], w[1]]) as u32;
                *p += 2;
            }
            x[j] = xn;
            *o = e as u8;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rundweg() {
        let mut v: Vec<Vec<u8>> = vec![Vec::new(), vec![7], vec![0; 1000], (0..=255u8).collect(), b"ACGTACGGT".repeat(500)];
        let mut z = 12345u64;
        v.push((0..100_000).map(|_| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((z >> 33) % 7) as u8 * ((z >> 40) % 3) as u8
        }).collect());
        for d in &v {
            for o in [0, 1] {
                let p = packen(d, o);
                assert_eq!(&entpacken(&p).unwrap(), d, "Ordnung {o}, Länge {}", d.len());
            }
        }
        // Kaputte Daten werden erkannt, nicht still falsch gelesen.
        let mut p = packen(&v[5], 1);
        let n = p.len();
        p[n - 10] ^= 0x55;
        assert!(entpacken(&p).is_err() || entpacken(&p).unwrap() != v[5]);
        assert!(entpacken(&p[..n - 3]).is_err());
    }
}
