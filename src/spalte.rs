//! Teilströme der Paketformate 2 (AWGPAK2, AWGTAB2): je Strom wird der
//! schnellste Codierer genommen, dessen Ergebnis höchstens 60 % größer ist als
//! das kleinste (roh, rANS Ordnung 0, rANS Ordnung 1, LZMA2 Stufe 9).
//! Spielraum 1,6 statt 1,1 (ANNO_SPIELRAUM=1.1 packt wie vorher), gemessen an
//! 61 gnomAD-Blöcken: +4,3 % Größe, Auszug −32 %; 41 dbSNP-Blöcke mit SNV-Code
//! (src/tabelle.rs): +1,5 % gegen vorher, Auszug 1,03 → 0,33 s. Spielraum 2:
//! gnomAD +16 %, Auszug nur −40 %.
//!
//! Gemessen an 41 gnomAD-Blöcken: LZMA2 entpackt rund 40 MB/s, rANS Ordnung 0
//! rund 240 MB/s; bei Zahlenspalten ist rANS nach Aufteilung in Byte-Ebenen so
//! klein wie LZMA2 (Gruppen-AC 8,89 MB LZMA gegen 9,05 MB rANS). LZMA2 bleibt
//! für Text (Allele, Filter, ClinVar), wo es deutlich kleiner ist.
//!
//! Strom: varint Rohlänge, varint gepackte Länge, Byte Codierer, Daten.
//! Ebenen: ein Bytestrom wird in drei Ströme geteilt (erstes Byte jeder varint,
//! zweites Byte, alle weiteren); das trennt die gut vorhersagbaren
//! Fortsetzungsbytes vom Rauschen. Umkehrbar für jeden Bytestrom.

use crate::paket::{entpacken as lz_entpacken, fehler, packen as lz_packen, vget, vput};
use std::io;

const ROH: u8 = 0;
const LZMA: u8 = 1;
const R0: u8 = 2;
const R1: u8 = 3;

/// Spielraum, um den ein schnellerer Codierer größer sein darf.
const SPIELRAUM: f64 = 1.60;
static SR: std::sync::OnceLock<f64> = std::sync::OnceLock::new();

/// Packt einen Strom (Codierer-Byte + Daten).
pub fn packen(roh: &[u8]) -> io::Result<Vec<u8>> {
    let mut k: Vec<(u8, Vec<u8>)> = vec![(ROH, roh.to_vec())];
    if roh.len() >= 16 {
        k.push((R0, crate::rans::packen(roh, 0)));
        k.push((R1, crate::rans::packen(roh, 1)));
        k.push((LZMA, lz_packen(roh)?));
    }
    // Reihenfolge = Tempo beim Entpacken: roh, rANS 0, rANS 1, LZMA2.
    k.sort_by_key(|(c, _)| [0, 3, 1, 2][*c as usize]);
    let min = k.iter().map(|(_, d)| d.len()).min().unwrap();
    let sr = *SR.get_or_init(|| std::env::var("ANNO_SPIELRAUM").ok().and_then(|v| v.parse().ok()).unwrap_or(SPIELRAUM));
    let (c, d) = k.into_iter().find(|(_, d)| d.len() as f64 <= min as f64 * sr).unwrap();
    let mut o = Vec::with_capacity(d.len() + 1);
    o.push(c);
    o.extend(d);
    Ok(o)
}

pub fn entpacken(b: &[u8], roh: usize) -> io::Result<Vec<u8>> {
    let (&c, d) = b.split_first().ok_or_else(|| fehler("Strom: leer"))?;
    let o = match c {
        ROH => d.to_vec(),
        LZMA => lz_entpacken(d, roh)?,
        R0 | R1 => crate::rans::entpacken(d)?,
        _ => return Err(fehler("Strom: unbekannter Codierer")),
    };
    if o.len() != roh {
        return Err(fehler("Strom: falsche Länge"));
    }
    Ok(o)
}

pub fn schreiben(o: &mut Vec<u8>, roh: &[u8]) -> io::Result<()> {
    let p = packen(roh)?;
    vput(o, roh.len() as u64);
    vput(o, p.len() as u64);
    o.extend(p);
    Ok(())
}

pub fn lesen(b: &[u8], i: &mut usize) -> io::Result<Vec<u8>> {
    let roh = vget(b, i)? as usize;
    let l = vget(b, i)? as usize;
    let d = b.get(*i..*i + l).ok_or_else(|| fehler("Strom: abgeschnitten"))?;
    *i += l;
    entpacken(d, roh)
}

/// Teilt in drei Ebenen (siehe oben).
pub fn ebenen(s: &[u8]) -> [Vec<u8>; 3] {
    let mut pl = [Vec::with_capacity(s.len()), Vec::new(), Vec::new()];
    let mut j = 0;
    for &b in s {
        pl[j.min(2)].push(b);
        j = if b & 0x80 != 0 { j + 1 } else { 0 };
    }
    pl
}

pub fn zusammen(pl: &[Vec<u8>; 3]) -> io::Result<Vec<u8>> {
    let n = pl[0].len() + pl[1].len() + pl[2].len();
    let mut o = Vec::with_capacity(n);
    let mut k = [0usize; 3];
    let mut j = 0;
    while o.len() < n {
        let e = j.min(2);
        let b = *pl[e].get(k[e]).ok_or_else(|| fehler("Ebenen passen nicht"))?;
        k[e] += 1;
        o.push(b);
        j = if b & 0x80 != 0 { j + 1 } else { 0 };
    }
    Ok(o)
}

/// Liest varints direkt aus den drei Ebenen (ohne sie erst zusammenzusetzen)
/// oder, für flache Ströme, aus einem Bytestrom.
pub struct Strom {
    pub p: [Vec<u8>; 3],
    pub k: [usize; 3],
    eben: bool,
}

impl Strom {
    pub fn flach(v: Vec<u8>) -> Strom {
        Strom { p: [v, Vec::new(), Vec::new()], k: [0; 3], eben: false }
    }
    #[inline]
    fn byte(&mut self, e: usize) -> io::Result<u8> {
        let c = *self.p[e].get(self.k[e]).ok_or_else(|| fehler("Strom: varint abgeschnitten"))?;
        self.k[e] += 1;
        Ok(c)
    }
    /// Überspringt `c` varints (Ebenen: erstes Byte je Wert in Ebene 0, je
    /// Fortsetzung eines in Ebene 1, ab dem dritten Byte Ebene 2).
    pub fn ueberspringen(&mut self, c: usize) -> io::Result<()> {
        if c == 0 {
            return Ok(());
        }
        let ende = |s: &[u8], k: &mut usize, mut c: usize| -> io::Result<()> {
            // c Werte enden je an einem Byte < 0x80.
            for (j, &b) in s[*k..].iter().enumerate() {
                if b < 0x80 {
                    c -= 1;
                    if c == 0 {
                        *k += j + 1;
                        return Ok(());
                    }
                }
            }
            Err(fehler("Strom: varint abgeschnitten"))
        };
        if !self.eben {
            return ende(&self.p[0], &mut self.k[0], c);
        }
        let hoch = |s: &[u8]| s.iter().filter(|&&b| b >= 0x80).count();
        let a = self.p[0].get(self.k[0]..self.k[0] + c).ok_or_else(|| fehler("Strom: varint abgeschnitten"))?;
        let n1 = hoch(a);
        self.k[0] += c;
        if n1 == 0 {
            return Ok(());
        }
        let b = self.p[1].get(self.k[1]..self.k[1] + n1).ok_or_else(|| fehler("Strom: varint abgeschnitten"))?;
        let n2 = hoch(b);
        self.k[1] += n1;
        if n2 == 0 {
            return Ok(());
        }
        ende(&self.p[2], &mut self.k[2], n2)
    }

    #[inline]
    pub fn v(&mut self) -> io::Result<u64> {
        if !self.eben {
            return vget(&self.p[0], &mut self.k[0]);
        }
        let c = self.byte(0)?;
        if c < 0x80 {
            return Ok(c as u64);
        }
        let mut x = (c & 0x7f) as u64;
        let c = self.byte(1)?;
        x |= ((c & 0x7f) as u64) << 7;
        let mut s = 14;
        let mut c = c;
        while c >= 0x80 {
            if s > 63 {
                return Err(fehler("Strom: varint zu lang"));
            }
            c = self.byte(2)?;
            x |= ((c & 0x7f) as u64) << s;
            s += 7;
        }
        Ok(x)
    }
}

/// Liest drei Ebenen als Strom für `Strom::v`.
pub fn ebenen_strom(b: &[u8], i: &mut usize) -> io::Result<Strom> {
    Ok(Strom { p: [lesen(b, i)?, lesen(b, i)?, lesen(b, i)?], k: [0; 3], eben: true })
}

pub fn ebenen_schreiben(o: &mut Vec<u8>, s: &[u8]) -> io::Result<()> {
    for e in ebenen(s) {
        schreiben(o, &e)?;
    }
    Ok(())
}

pub fn ebenen_lesen(b: &[u8], i: &mut usize) -> io::Result<Vec<u8>> {
    let pl = [lesen(b, i)?, lesen(b, i)?, lesen(b, i)?];
    zusammen(&pl)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ebenen_rundweg() {
        let mut z = 7u64;
        let mut v: Vec<Vec<u8>> = vec![Vec::new(), vec![0x80], vec![0xff, 0xff, 1, 0x81], b"ACGT".repeat(100)];
        v.push((0..50_000).map(|_| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 56) as u8
        }).collect());
        let mut w = Vec::new();
        for x in 0..20_000u64 {
            vput(&mut w, x * x % 100_003);
        }
        v.push(w);
        for s in &v {
            assert_eq!(&zusammen(&ebenen(s)).unwrap(), s);
            let mut o = Vec::new();
            ebenen_schreiben(&mut o, s).unwrap();
            let mut i = 0;
            assert_eq!(&ebenen_lesen(&o, &mut i).unwrap(), s);
            assert_eq!(i, o.len());
        }
        // varints direkt aus den Ebenen
        let mut w = Vec::new();
        let xs: Vec<u64> = (0..5000u64).map(|x| x.wrapping_mul(0x9e3779b97f4a7c15) >> (x % 64)).collect();
        for &x in &xs {
            vput(&mut w, x);
        }
        let mut o = Vec::new();
        ebenen_schreiben(&mut o, &w).unwrap();
        let mut i = 0;
        let mut st = ebenen_strom(&o, &mut i).unwrap();
        let mut fl = Strom::flach(w.clone());
        for &x in &xs {
            assert_eq!(st.v().unwrap(), x);
            assert_eq!(fl.v().unwrap(), x);
        }
        // Überspringen in Sprüngen beliebiger Länge.
        let mut i = 0;
        let mut st = ebenen_strom(&o, &mut i).unwrap();
        let mut fl = Strom::flach(w.clone());
        let mut j = 0;
        let mut c = 0;
        while j < xs.len() {
            c = c.min(xs.len() - j);
            st.ueberspringen(c).unwrap();
            fl.ueberspringen(c).unwrap();
            j += c;
            if j >= xs.len() {
                break;
            }
            assert_eq!(st.v().unwrap(), xs[j]);
            assert_eq!(fl.v().unwrap(), xs[j]);
            j += 1;
            c = (c * 7 + 3) % 41;
        }
        assert!(st.ueberspringen(1).is_err() && fl.ueberspringen(1).is_err());
    }
}
