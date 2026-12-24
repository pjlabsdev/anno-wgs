//! Textfelder je Variante als Paketteil (Format AWGTAB1), z. B. ClinVar und
//! später rsIDs. Wie AWGPAK1 (src/paket.rs) in Blöcken zu 65 536 Zeilen, jede
//! Spalte einzeln mit LZMA2; die Werte bleiben Byte für Byte erhalten.
//!
//! Aufbau der Datei:
//!   "AWGTAB1\n", dann die Blöcke, dann das Verzeichnis, dann
//!   u64 LE Beginn des Verzeichnisses und "AWGTEND\n".
//! Verzeichnis: varint Anzahl Felder, je Feld Name (varint Länge + Bytes),
//!   dann wie AWGPAK1: varint Anzahl Blöcke, je Block Chromosom, erste und
//!   letzte Position, Anzahl Zeilen, Beginn, Länge.
//! Block: Spalten Position (varint Abstand), REF, ALT, dann je Feld die Werte;
//!   Text-Spalten sind mit "\n" getrennt. Je Spalte varint Rohlänge, varint
//!   gepackte Länge, Daten.

use crate::paket::{entpacken, fehler, packen, vget, vput, BlockInfo, BLOCK};
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"AWGTAB1\n";
/// Format 2: Blöcke nach `block_kodieren2` (Teilströme aus src/spalte.rs).
pub const MAGIC2: &[u8; 8] = b"AWGTAB2\n";
pub const ENDE: &[u8; 8] = b"AWGTEND\n";

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Zeile {
    pub pos: u32,
    pub r#ref: Vec<u8>,
    pub alt: Vec<u8>,
    pub felder: Vec<Vec<u8>>,
}

fn spalte_schreiben(o: &mut Vec<u8>, roh: &[u8]) -> io::Result<()> {
    let p = packen(roh)?;
    vput(o, roh.len() as u64);
    vput(o, p.len() as u64);
    o.extend(p);
    Ok(())
}

fn spalte_lesen(b: &[u8], i: &mut usize) -> io::Result<Vec<u8>> {
    let roh = vget(b, i)? as usize;
    let l = vget(b, i)? as usize;
    let d = b.get(*i..*i + l).ok_or_else(|| fehler("table: block truncated"))?;
    *i += l;
    entpacken(d, roh)
}

fn text(o: &mut Vec<u8>, x: &[u8]) -> io::Result<()> {
    if x.contains(&b'\n') {
        return Err(fehler("table: value contains a line break"));
    }
    o.extend(x);
    o.push(b'\n');
    Ok(())
}

pub fn block_kodieren(zs: &[Zeile], nf: usize) -> io::Result<Vec<u8>> {
    let mut sp: Vec<Vec<u8>> = vec![Vec::new(); 3 + nf];
    let mut l = 0u32;
    for z in zs {
        if z.felder.len() != nf {
            return Err(fehler("table: wrong number of fields"));
        }
        vput(&mut sp[0], (z.pos - l) as u64);
        l = z.pos;
        text(&mut sp[1], &z.r#ref)?;
        text(&mut sp[2], &z.alt)?;
        for (k, f) in z.felder.iter().enumerate() {
            text(&mut sp[3 + k], f)?;
        }
    }
    let mut o = Vec::new();
    for s in &sp {
        spalte_schreiben(&mut o, s)?;
    }
    Ok(o)
}

/// rsID-Listen wie "rs123;rs45" (oder leer) als Zahlen: je Zeile Anzahl, je ID
/// ein Zeichen (0 = wie die vorige ID, 1 = wie die vorletzte andere, 2 = neu)
/// und neue IDs als 4 Bytes (höchstes zuerst) in vier Strömen. Gemessen an 30
/// dbSNP-156-Blöcken: 5,6 MB statt 6,7 MB (Text mit LZMA2), dabei mit rANS.
fn rs_liste(v: &[u8], praefix: &[u8]) -> Option<Vec<u32>> {
    if v.is_empty() {
        return Some(Vec::new());
    }
    v.split(|&c| c == b';')
        .map(|t| {
            let d = t.strip_prefix(praefix)?;
            if d.is_empty() || d.len() > 10 || !d.iter().all(u8::is_ascii_digit) || (d[0] == b'0' && d.len() > 1) {
                return None;
            }
            std::str::from_utf8(d).ok()?.parse::<u32>().ok()
        })
        .collect()
}

/// Block im Format 2: Position in Byte-Ebenen, REF/ALT als Text, je Feld ein
/// Art-Byte (0 Text, 1 rsID-Liste mit "rs", 2 Zahlenliste ohne Vorsilbe wie im
/// rsID-Paket) und die Ströme.
pub fn block_kodieren2(zs: &[Zeile], nf: usize) -> io::Result<Vec<u8>> {
    block_kodieren2_mit(zs, nf, snv_an())
}

fn block_kodieren2_mit(zs: &[Zeile], nf: usize, snv: bool) -> io::Result<Vec<u8>> {
    use crate::spalte::{ebenen_schreiben, schreiben};
    let mut pos = Vec::new();
    let (mut r, mut a, mut code) = (Vec::new(), Vec::new(), Vec::new());
    let mut l = 0u32;
    for z in zs {
        if z.felder.len() != nf {
            return Err(fehler("table: wrong number of fields"));
        }
        vput(&mut pos, (z.pos - l) as u64);
        l = z.pos;
        let c = if snv { snv_code(&z.r#ref, &z.alt) } else { 0 };
        code.push(c);
        if c == 0 {
            text(&mut r, &z.r#ref)?;
            text(&mut a, &z.alt)?;
        }
    }
    let mut o = Vec::new();
    ebenen_schreiben(&mut o, &pos)?;
    if snv {
        // Leerer Strom als Kennung (ein Block hat immer Zeilen, der REF-Strom
        // ist im alten Aufbau also nie leer), dann ein Byte je Zeile.
        schreiben(&mut o, &[])?;
        schreiben(&mut o, &code)?;
    }
    schreiben(&mut o, &r)?;
    schreiben(&mut o, &a)?;
    for k in 0..nf {
        let mut art = 1u8;
        let mut listen: Option<Vec<Vec<u32>>> = zs.iter().map(|z| rs_liste(&z.felder[k], b"rs")).collect();
        if listen.is_none() {
            art = 2;
            listen = zs.iter().map(|z| rs_liste(&z.felder[k], b"")).collect();
        }
        match listen {
            Some(ls) => {
                o.push(art);
                let (mut anz, mut flag, mut neu) = (Vec::new(), Vec::new(), [Vec::new(), Vec::new(), Vec::new(), Vec::new()]);
                let (mut prev, mut prev2) = (0u32, 0u32);
                for ids in ls {
                    vput(&mut anz, ids.len() as u64);
                    for id in ids {
                        if id == prev {
                            flag.push(0);
                        } else if id == prev2 {
                            flag.push(1);
                        } else {
                            flag.push(2);
                            for (q, b) in id.to_be_bytes().into_iter().enumerate() {
                                neu[q].push(b);
                            }
                        }
                        if id != prev {
                            prev2 = prev;
                        }
                        prev = id;
                    }
                }
                ebenen_schreiben(&mut o, &anz)?;
                schreiben(&mut o, &flag)?;
                for q in &neu {
                    schreiben(&mut o, q)?;
                }
            }
            None => {
                o.push(0);
                let mut t = Vec::new();
                for z in zs {
                    text(&mut t, &z.felder[k])?;
                }
                schreiben(&mut o, &t)?;
            }
        }
    }
    Ok(o)
}

const BASEN: [u8; 4] = *b"ACGT";

/// SNVs mit A/C/G/T als ein Byte (1 + 4·REF + ALT), alles andere 0 (Text).
fn snv_code(r: &[u8], a: &[u8]) -> u8 {
    let b = |x: u8| BASEN.iter().position(|&y| y == x);
    match (r, a) {
        ([x], [y]) if x != y => match (b(*x), b(*y)) {
            (Some(i), Some(j)) => 1 + 4 * i as u8 + j as u8,
            _ => 0,
        },
        _ => 0,
    }
}

/// Schalter ANNO_TAB_SNV=0: REF/ALT wieder als Text (Aufbau vorher).
fn snv_an() -> bool {
    std::env::var("ANNO_TAB_SNV").map(|v| v != "0").unwrap_or(true)
}

/// Ein Feld beim Lesen: Text mit Zeilenumbrüchen oder rsID-Liste (je Block
/// nur wenige, die Größe spielt keine Rolle).
#[allow(clippy::large_enum_variant)]
enum Feld {
    Text(Vec<u8>, usize),
    Rs { anz: crate::spalte::Strom, flag: Vec<u8>, kf: usize, neu: [Vec<u8>; 4], kn: usize, prev: usize, prev2: usize, praefix: bool },
}

impl Feld {
    /// Nächster Wert; nur mit `will` wird er angelegt.
    fn weiter(&mut self, will: bool) -> io::Result<Vec<u8>> {
        match self {
            Feld::Text(t, i) => {
                let rest = t.get(*i..).ok_or_else(|| fehler("table: column too short"))?;
                let l = rest.iter().position(|&c| c == b'\n').ok_or_else(|| fehler("table: column too short"))?;
                let v = if will { rest[..l].to_vec() } else { Vec::new() };
                *i += l + 1;
                Ok(v)
            }
            Feld::Rs { anz, flag, kf, neu, kn, prev, prev2, praefix } => {
                let n = anz.v()?;
                let mut v = Vec::new();
                // prev/prev2 sind Stellen in `neu` (usize::MAX = ID 0): die
                // Kennung allein bestimmt, wie sie sich ändern (0: gleich wie
                // vorige, 1: vorletzte, 2: neu und ungleich beiden), der Wert
                // wird nur für gewollte Zeilen gelesen.
                for j in 0..n {
                    let f = *flag.get(*kf).ok_or_else(|| fehler("table: rsID missing"))?;
                    *kf += 1;
                    match f {
                        0 => {}
                        1 => std::mem::swap(prev, prev2),
                        2 => {
                            if *kn >= neu[0].len() {
                                return Err(fehler("table: rsID missing"));
                            }
                            *prev2 = *prev;
                            *prev = *kn;
                            *kn += 1;
                        }
                        _ => return Err(fehler("table: invalid rsID")),
                    }
                    if will {
                        let id = if *prev == usize::MAX { 0 } else { u32::from_be_bytes([neu[0][*prev], neu[1][*prev], neu[2][*prev], neu[3][*prev]]) };
                        if j > 0 {
                            v.push(b';');
                        }
                        if *praefix {
                            v.extend(b"rs");
                        }
                        v.extend(id.to_string().as_bytes());
                    }
                }
                Ok(v)
            }
        }
    }
}

type Felder = (crate::spalte::Strom, Option<Vec<u8>>, Vec<Feld>);

fn felder1(b: &[u8], nf: usize) -> io::Result<Felder> {
    let mut i = 0;
    let pos = crate::spalte::Strom::flach(spalte_lesen(b, &mut i)?);
    let fs = (0..2 + nf).map(|_| Ok(Feld::Text(spalte_lesen(b, &mut i)?, 0))).collect::<io::Result<_>>()?;
    Ok((pos, None, fs))
}

fn felder2(b: &[u8], nf: usize) -> io::Result<Felder> {
    use crate::spalte::{ebenen_strom, lesen};
    let mut i = 0;
    let pos = ebenen_strom(b, &mut i)?;
    let mut r = lesen(b, &mut i)?;
    let mut code = None;
    if r.is_empty() {
        code = Some(lesen(b, &mut i)?);
        r = lesen(b, &mut i)?;
    }
    let mut fs = vec![Feld::Text(r, 0), Feld::Text(lesen(b, &mut i)?, 0)];
    for _ in 0..nf {
        let art = *b.get(i).ok_or_else(|| fehler("table: block truncated"))?;
        i += 1;
        fs.push(match art {
            0 => Feld::Text(lesen(b, &mut i)?, 0),
            1 | 2 => {
                let anz = ebenen_strom(b, &mut i)?;
                let flag = lesen(b, &mut i)?;
                let neu = [lesen(b, &mut i)?, lesen(b, &mut i)?, lesen(b, &mut i)?, lesen(b, &mut i)?];
                if neu.iter().any(|q| q.len() != neu[0].len()) {
                    return Err(fehler("table: rsID streams differ in length"));
                }
                Feld::Rs { anz, flag, kf: 0, neu, kn: 0, prev: usize::MAX, prev2: usize::MAX, praefix: art == 1 }
            }
            _ => return Err(fehler("table: unknown field type")),
        });
    }
    if i != b.len() {
        return Err(fehler("table: block too long"));
    }
    Ok((pos, code, fs))
}

/// Zeilen eines Blocks (Format 1 oder 2); mit `nur` (aufsteigende Positionen)
/// nur die Zeilen an diesen Positionen.
pub fn block_auszug(b: &[u8], v2: bool, n: usize, nf: usize, nur: Option<&[u32]>) -> io::Result<Vec<Zeile>> {
    let (mut ps, code, mut fs) = if v2 { felder2(b, nf)? } else { felder1(b, nf)? };
    if code.as_ref().is_some_and(|c| c.len() != n) {
        return Err(fehler("table: SNV stream does not match"));
    }
    let mut zs = Vec::with_capacity(if nur.is_some() { 0 } else { n });
    let (mut pos, mut ni) = (0u32, 0usize);
    for k in 0..n {
        let c = code.as_ref().map_or(0, |c| c[k]);
        pos += ps.v()? as u32;
        let will = match nur {
            None => true,
            Some(f) => {
                while ni < f.len() && f[ni] < pos {
                    ni += 1;
                }
                ni < f.len() && f[ni] == pos
            }
        };
        // Bei SNV-Code stehen REF und ALT nicht im Text.
        let ab = if c == 0 { 0 } else { 2 };
        if !will {
            for f in fs[ab..].iter_mut() {
                f.weiter(false)?;
            }
            continue;
        }
        let (r#ref, alt) = if c == 0 {
            (fs[0].weiter(true)?, fs[1].weiter(true)?)
        } else if c <= 16 {
            (vec![BASEN[((c - 1) / 4) as usize]], vec![BASEN[((c - 1) % 4) as usize]])
        } else {
            return Err(fehler("table: invalid SNV code"));
        };
        let felder = fs[2..].iter_mut().map(|f| f.weiter(true)).collect::<io::Result<Vec<_>>>()?;
        zs.push(Zeile { pos, r#ref, alt, felder });
    }
    Ok(zs)
}

pub fn block_dekodieren2(b: &[u8], n: usize, nf: usize) -> io::Result<Vec<Zeile>> {
    block_auszug(b, true, n, nf, None)
}

pub fn block_dekodieren(b: &[u8], n: usize, nf: usize) -> io::Result<Vec<Zeile>> {
    let mut i = 0;
    let sp: Vec<Vec<u8>> = (0..3 + nf).map(|_| spalte_lesen(b, &mut i)).collect::<io::Result<_>>()?;
    let mut tx: Vec<std::slice::Split<'_, u8, _>> = sp[1..].iter().map(|s| s.split(|&c| c == b'\n')).collect();
    let mut zs = Vec::with_capacity(n);
    let (mut j, mut pos) = (0usize, 0u32);
    for _ in 0..n {
        pos += vget(&sp[0], &mut j)? as u32;
        let mut w = tx.iter_mut().map(|t| t.next().map(|x| x.to_vec()).ok_or_else(|| fehler("table: column too short")));
        let r#ref = w.next().unwrap()?;
        let alt = w.next().unwrap()?;
        let felder = w.collect::<io::Result<Vec<_>>>()?;
        zs.push(Zeile { pos, r#ref, alt, felder });
    }
    Ok(zs)
}

pub struct Schreiber<W: Write> {
    w: W,
    pos: u64,
    felder: Vec<String>,
    pub bloecke: Vec<BlockInfo>,
    chrom: String,
    puffer: Vec<Zeile>,
    /// Volle Blöcke, die gemeinsam (gleichzeitig) gepackt werden; die Datei ist
    /// bei jeder Thread-Zahl dieselbe.
    warte: Vec<(String, Vec<Zeile>)>,
    threads: usize,
    v2: bool,
    /// jeden gepackten Block zurücklesen und vergleichen
    pruefen: bool,
}

impl<W: Write> Schreiber<W> {
    pub fn mit_pruefung(mut self) -> Self {
        self.pruefen = true;
        self
    }
    /// Blöcke auf so vielen Threads packen (LZMA2 Stufe 9 ist der teure Schritt).
    pub fn mit_threads(mut self, t: usize) -> Self {
        self.threads = t.max(1);
        self
    }
    /// Format 2, außer bei `ANNO_FORMAT2=0` (dann byte-gleich wie vorher).
    pub fn new(w: W, felder: &[&str]) -> io::Result<Self> {
        Self::mit_format(w, felder, crate::paket::format2_an())
    }
    pub fn mit_format(mut w: W, felder: &[&str], v2: bool) -> io::Result<Self> {
        w.write_all(if v2 { MAGIC2 } else { MAGIC })?;
        Ok(Schreiber { w, pos: 8, felder: felder.iter().map(|s| s.to_string()).collect(), bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new(), warte: Vec::new(), threads: 1, v2, pruefen: false })
    }
    pub fn add(&mut self, chrom: &str, z: Zeile) -> io::Result<()> {
        if chrom != self.chrom {
            self.leeren()?;
            if self.bloecke.iter().any(|b| b.chrom == chrom) {
                return Err(fehler("table: chromosome occurs twice"));
            }
            self.chrom = chrom.to_string();
        } else if let Some(l) = self.puffer.last() {
            if z.pos < l.pos {
                return Err(fehler("table: input not sorted by position"));
            }
        } else if let Some((c, w)) = self.warte.last() {
            if c == chrom && z.pos < w.last().map_or(0, |x| x.pos) {
                return Err(fehler("table: input not sorted by position"));
            }
        } else if let Some(b) = self.bloecke.last() {
            if b.chrom == chrom && z.pos < b.letzte {
                return Err(fehler("table: input not sorted by position"));
            }
        }
        self.puffer.push(z);
        if self.puffer.len() == BLOCK {
            self.leeren()?;
        }
        Ok(())
    }
    fn leeren(&mut self) -> io::Result<()> {
        if !self.puffer.is_empty() {
            self.warte.push((self.chrom.clone(), std::mem::take(&mut self.puffer)));
        }
        if self.warte.len() >= self.threads {
            self.schreiben()?;
        }
        Ok(())
    }
    fn schreiben(&mut self) -> io::Result<()> {
        let nf = self.felder.len();
        let warte = std::mem::take(&mut self.warte);
        let (v2, pruefen) = (self.v2, self.pruefen);
        let packen = move |zs: &[Zeile]| {
            let b = if v2 { block_kodieren2(zs, nf)? } else { block_kodieren(zs, nf)? };
            if pruefen && block_auszug(&b, v2, zs.len(), nf, None)? != zs {
                return Err(fehler("table: packed block differs"));
            }
            Ok(b)
        };
        let gepackt: Vec<io::Result<Vec<u8>>> = std::thread::scope(|sc| {
            let h: Vec<_> = warte.iter().map(|(_, zs)| sc.spawn(move || packen(zs))).collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        for ((chrom, zs), b) in warte.into_iter().zip(gepackt) {
            let b = b?;
            self.w.write_all(&b)?;
            self.bloecke.push(BlockInfo { chrom, erste: zs[0].pos, letzte: zs.last().unwrap().pos, n: zs.len() as u32, beginn: self.pos, laenge: b.len() as u64 });
            self.pos += b.len() as u64;
        }
        Ok(())
    }
    pub fn finish(mut self) -> io::Result<W> {
        self.leeren()?;
        self.schreiben()?;
        verzeichnis_schreiben(&mut self.w, &self.felder, &self.bloecke, self.pos)?;
        self.w.flush()?;
        Ok(self.w)
    }
}

fn verzeichnis_schreiben<W: Write>(w: &mut W, felder: &[String], bloecke: &[BlockInfo], pos: u64) -> io::Result<()> {
    let mut v = Vec::new();
    vput(&mut v, felder.len() as u64);
    for f in felder {
        vput(&mut v, f.len() as u64);
        v.extend(f.as_bytes());
    }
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

/// Wie `paket::Ausgabe` für Tabellen.
struct Ausgabe {
    w: std::io::BufWriter<File>,
    pos: u64,
    bloecke: Vec<BlockInfo>,
    chrom: String,
    puffer: Vec<Zeile>,
    groesse: usize,
    nf: usize,
    bereit: Vec<(String, Vec<Zeile>)>,
    n: u64,
}

impl Ausgabe {
    fn neu(pfad: &str, groesse: usize, nf: usize) -> io::Result<Ausgabe> {
        let mut w = std::io::BufWriter::with_capacity(1 << 22, File::create(pfad)?);
        w.write_all(MAGIC2)?;
        Ok(Ausgabe { w, pos: MAGIC2.len() as u64, bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new(), groesse, nf, bereit: Vec::new(), n: 0 })
    }
    fn add(&mut self, chrom: &str, z: Zeile) {
        if chrom != self.chrom {
            self.abschliessen();
            self.chrom = chrom.to_string();
        }
        self.puffer.push(z);
        if self.puffer.len() >= self.groesse {
            self.abschliessen();
        }
    }
    fn abschliessen(&mut self) {
        if !self.puffer.is_empty() {
            self.bereit.push((self.chrom.clone(), std::mem::take(&mut self.puffer)));
        }
    }
    fn schreiben(&mut self, threads: usize) -> io::Result<()> {
        let bl = std::mem::take(&mut self.bereit);
        let nf = self.nf;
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
                                    let d = block_kodieren2(&bl[q].1, nf)?;
                                    if block_dekodieren2(&d, bl[q].1.len(), nf)? != bl[q].1 {
                                        return Err(fehler("table: split block differs"));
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
            let (c, zs) = &bl[q];
            self.w.write_all(&d)?;
            self.bloecke.push(BlockInfo { chrom: c.clone(), erste: zs[0].pos, letzte: zs.last().unwrap().pos, n: zs.len() as u32, beginn: self.pos, laenge: d.len() as u64 });
            self.pos += d.len() as u64;
            self.n += zs.len() as u64;
        }
        Ok(())
    }
    fn fertig(mut self, felder: &[String], threads: usize) -> io::Result<u64> {
        self.abschliessen();
        self.schreiben(threads)?;
        verzeichnis_schreiben(&mut self.w, felder, &self.bloecke, self.pos)?;
        self.w.flush()?;
        Ok(self.n)
    }
}

/// Schlüssel einer Variante für die Zweiteilung (64-Bit-Prüfsumme; fällt eine
/// seltene Variante zufällig auf den Schlüssel einer häufigen, landet sie im
/// häufigen Teil: das Suchergebnis bleibt dasselbe, weil alle Zeilen eines
/// Schlüssels im selben Teil stehen).
fn schluessel(pos: u32, r: &[u8], a: &[u8]) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    (pos, r, a).hash(&mut h);
    h.finish()
}

/// Teilt eine Tabelle (rsIDs) nach den Varianten im häufigen Teil eines
/// zweigeteilten gnomAD-Pakets: Zeilen, deren Variante dort steht, in `aus`
/// (Blöcke zu 65.536), alle anderen in `<aus>.selten` (Blöcke zu `klein`).
/// Jeder Block wird nach dem Packen geprüft. Gibt (häufig, selten) zurück.
pub fn zweiteilen(ein: &str, aus: &str, gnomad_haeufig: &str, klein: usize, threads: usize) -> io::Result<(u64, u64)> {
    let t = Tabelle::open(ein)?;
    if t.selten.is_some() {
        return Err(fehler("table: input is already split"));
    }
    let gp = crate::paket::Paket::open(gnomad_haeufig)?;
    let (v2, nf) = (t.v2, t.felder.len());
    let mut f = File::open(ein)?;
    let sp = crate::paket::selten_pfad(aus);
    let (ta, ts) = (format!("{aus}.tmp"), format!("{sp}.tmp"));
    let mut oh = Ausgabe::neu(&ta, BLOCK, nf)?;
    let mut os = Ausgabe::neu(&ts, klein, nf)?;
    let th = threads.max(1);
    let mut chrom = String::new();
    let mut menge: std::collections::HashSet<u64> = Default::default();
    for teil in t.bloecke.chunks(th * 4) {
        let mut roh = Vec::with_capacity(teil.len());
        for b in teil {
            let mut d = vec![0u8; b.laenge as usize];
            f.seek(SeekFrom::Start(b.beginn))?;
            f.read_exact(&mut d)?;
            roh.push(d);
        }
        let k = th.min(teil.len());
        let mut zs: Vec<(usize, io::Result<Vec<Zeile>>)> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..k)
                .map(|j| {
                    let roh = &roh;
                    sc.spawn(move || (j..teil.len()).step_by(k).map(|q| (q, block_auszug(&roh[q], v2, teil[q].n as usize, nf, None))).collect::<Vec<_>>())
                })
                .collect();
            h.into_iter().flat_map(|x| x.join().unwrap()).collect()
        });
        zs.sort_by_key(|x| x.0);
        for (q, r) in zs {
            let c = &teil[q].chrom;
            if *c != chrom {
                chrom = c.clone();
                menge = crate::paket::schluessel_menge(&gp, &chrom, th)?;
            }
            for z in r? {
                if menge.contains(&schluessel(z.pos, &z.r#ref, &z.alt)) {
                    oh.add(c, z);
                } else {
                    os.add(c, z);
                }
            }
        }
        oh.schreiben(th)?;
        os.schreiben(th)?;
    }
    let nh = oh.fertig(&t.felder, th)?;
    let ns = os.fertig(&t.felder, th)?;
    std::fs::rename(&ts, &sp)?;
    std::fs::rename(&ta, aus)?;
    Ok((nh, ns))
}

pub(crate) fn schluessel_pub(pos: u32, r: &[u8], a: &[u8]) -> u64 {
    schluessel(pos, r, a)
}

/// Packt eine Tabelle (Format 1 oder 2) ins Format 2 um; jeder Block wird
/// nach dem Packen zurückgelesen und mit dem alten verglichen. Gibt die Anzahl
/// Zeilen zurück.
pub fn umpacken(ein: &str, aus: &str, threads: usize) -> io::Result<u64> {
    let t = Tabelle::open(ein)?;
    let (v2, nf) = (t.v2, t.felder.len());
    let mut f = File::open(ein)?;
    let tmp = format!("{aus}.tmp");
    let mut w = std::io::BufWriter::with_capacity(1 << 22, File::create(&tmp)?);
    w.write_all(MAGIC2)?;
    let (mut pos, mut n) = (8u64, 0u64);
    let mut neu = Vec::with_capacity(t.bloecke.len());
    let th = threads.max(1);
    for teil in t.bloecke.chunks(th * 4) {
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
                                    let zs = block_auszug(&roh[q], v2, teil[q].n as usize, nf, None)?;
                                    let d2 = block_kodieren2(&zs, nf)?;
                                    if block_auszug(&d2, true, zs.len(), nf, None)? != zs {
                                        return Err(fehler("table: repacked block differs"));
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
    verzeichnis_schreiben(&mut w, &t.felder, &neu, pos)?;
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, aus)?;
    Ok(n)
}

pub struct Tabelle {
    f: File,
    pub felder: Vec<String>,
    pub bloecke: Vec<BlockInfo>,
    bereiche: std::collections::HashMap<String, (usize, usize)>,
    cache: Option<(usize, Vec<Zeile>)>,
    /// Vorgeladene Blöcke: gesuchte Positionen und nur deren Zeilen.
    vorrat: std::collections::HashMap<usize, (Vec<u32>, Vec<Zeile>)>,
    pub v2: bool,
    /// Ganz entpackte breite Blöcke (z. B. ClinVar, ein Block über viele Mb),
    /// von allen Threads gemeinsam genutzt; die zuletzt gebrauchten zuerst.
    breit: std::sync::Mutex<Vec<(usize, std::sync::Arc<Vec<Zeile>>)>>,
    /// Wie `breit`, aber je Block eine Zelle, die nur ein Thread füllt
    /// (`ANNO_BREIT_EINMAL`).
    breit_zellen: std::sync::Mutex<Vec<(usize, BreitZelle)>>,
    /// Seltener Teil (Datei `<pfad>.selten`, siehe `zweiteilen`): Zeilen,
    /// deren Variante nicht im häufigen Teil steht.
    pub selten: Option<Box<Tabelle>>,
}

/// Blöcke über mehr als so viele Basen werden ganz entpackt und geteilt:
/// ein ClinVar-Block (rund 50 Mb) wurde sonst von jedem Arbeitsblock (20.000
/// Zeilen, bei HG002 rund 15 Mb) neu entpackt (HG002 ganz: 41 s Rechenzeit).
const BREIT: u32 = 5_000_000;
type BreitZelle = std::sync::Arc<std::sync::OnceLock<Result<std::sync::Arc<Vec<Zeile>>, String>>>;

/// Schalter ANNO_BREIT_EINMAL=0: einen breiten Block entpacken alle Threads,
/// die ihn gleichzeitig brauchen (wie vorher). Mit Pipeline greifen die
/// Arbeitsblöcke fast gleichzeitig auf denselben ClinVar-Block zu.
fn schalter_breit_einmal() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_BREIT_EINMAL").map(|v| v != "0").unwrap_or(true))
}

/// So viele breite Blöcke bleiben entpackt.
const BREIT_HALTEN: usize = 8;

/// Nachschlagen aller Zeilen zu einer Variante (Tabelle selbst oder `Sicht`).
pub trait Suche {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>>;
}

impl Suche for Tabelle {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        Tabelle::suche(self, chrom, pos, r, a)
    }
}

/// Wie `paket::Sicht`: nur lesend, für mehrere Threads.
pub struct Sicht<'a> {
    tb: &'a Tabelle,
    vorrat: std::collections::HashMap<usize, (Vec<u32>, Vec<Zeile>)>,
    breit: std::collections::HashMap<usize, std::sync::Arc<Vec<Zeile>>>,
}

impl Tabelle {
    pub fn sicht(&self, stellen: &[(&str, u32)]) -> io::Result<Sicht<'_>> {
        let mut je: Vec<(usize, u32)> = stellen.iter().flat_map(|(c, p)| self.bloecke_bei(c, *p).map(move |i| (i, *p))).collect();
        je.sort_unstable();
        je.dedup();
        let mut vorrat = std::collections::HashMap::new();
        let mut breit = std::collections::HashMap::new();
        let mut k = 0;
        while k < je.len() {
            let i = je[k].0;
            let nur: Vec<u32> = je[k..].iter().take_while(|x| x.0 == i).map(|x| x.1).collect();
            k += nur.len();
            let b = &self.bloecke[i];
            if b.letzte - b.erste > BREIT {
                breit.insert(i, self.breit_holen(i)?);
                continue;
            }
            let d = crate::paket::lesen_bei(&self.f, b.beginn, b.laenge as usize)?;
            let zs = block_auszug(&d, self.v2, b.n as usize, self.felder.len(), Some(&nur))?;
            vorrat.insert(i, (nur, zs));
        }
        Ok(Sicht { tb: self, vorrat, breit })
    }

    fn breit_holen(&self, i: usize) -> io::Result<std::sync::Arc<Vec<Zeile>>> {
        if schalter_breit_einmal() {
            let zelle = {
                let mut g = self.breit_zellen.lock().unwrap();
                match g.iter().position(|x| x.0 == i) {
                    Some(k) => {
                        let e = g.remove(k);
                        let z = e.1.clone();
                        g.insert(0, e);
                        z
                    }
                    None => {
                        let z: BreitZelle = Default::default();
                        g.insert(0, (i, z.clone()));
                        g.truncate(BREIT_HALTEN);
                        z
                    }
                }
            };
            // Außerhalb der Sperre; weitere Threads warten in get_or_init.
            let r = zelle.get_or_init(|| {
                let b = &self.bloecke[i];
                crate::paket::lesen_bei(&self.f, b.beginn, b.laenge as usize)
                    .and_then(|d| block_auszug(&d, self.v2, b.n as usize, self.felder.len(), None))
                    .map(std::sync::Arc::new)
                    .map_err(|e| e.to_string())
            });
            return r.clone().map_err(|e| crate::paket::fehler(&e));
        }
        {
            let mut g = self.breit.lock().unwrap();
            if let Some(k) = g.iter().position(|x| x.0 == i) {
                let e = g.remove(k);
                let a = e.1.clone();
                g.insert(0, e);
                return Ok(a);
            }
        }
        // Außerhalb der Sperre entpacken; holen zwei Threads denselben Block,
        // entpacken beide (selten, gleiches Ergebnis).
        let b = &self.bloecke[i];
        let d = crate::paket::lesen_bei(&self.f, b.beginn, b.laenge as usize)?;
        let a = std::sync::Arc::new(block_auszug(&d, self.v2, b.n as usize, self.felder.len(), None)?);
        let mut g = self.breit.lock().unwrap();
        if !g.iter().any(|x| x.0 == i) {
            g.insert(0, (i, a.clone()));
            g.truncate(BREIT_HALTEN);
        }
        Ok(a)
    }
}

impl Suche for Sicht<'_> {
    fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        let mut out = Vec::new();
        for i in self.tb.bloecke_bei(chrom, pos) {
            let voll;
            let zs = match (self.vorrat.get(&i), self.breit.get(&i)) {
                (_, Some(a)) => &a[..],
                (Some((nur, zs)), _) if nur.binary_search(&pos).is_ok() => &zs[..],
                _ => {
                    let b = &self.tb.bloecke[i];
                    let d = crate::paket::lesen_bei(&self.tb.f, b.beginn, b.laenge as usize)?;
                    voll = block_auszug(&d, self.tb.v2, b.n as usize, self.tb.felder.len(), None)?;
                    &voll[..]
                }
            };
            let s = zs.partition_point(|z| z.pos < pos);
            for z in &zs[s..] {
                if z.pos != pos {
                    break;
                }
                if z.r#ref == r && z.alt == a {
                    out.push(z.clone());
                }
            }
        }
        if out.is_empty() {
            if let Some(s) = &self.tb.selten {
                return s.einzeln(chrom, pos, r, a);
            }
        }
        Ok(out)
    }
}

/// Ein entpackter Block mit seiner Nummer.
type Entpackt = (usize, Vec<Zeile>);

impl Tabelle {
    fn bloecke_bei(&self, chrom: &str, pos: u32) -> std::ops::Range<usize> {
        let Some(&(a0, a1)) = self.bereiche.get(chrom) else { return 0..0 };
        let erster = a0 + self.bloecke[a0..=a1].partition_point(|b| b.letzte < pos);
        let n = self.bloecke[erster..=a1.max(erster.saturating_sub(1))].iter().take_while(|b| b.erste <= pos).count();
        erster..erster + n
    }

    /// Entpackt alle Blöcke für diese Positionen gleichzeitig und behält nur
    /// die Zeilen an diesen Positionen (wie `Paket::vorladen`).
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
        let (nf, v2) = (self.felder.len(), self.v2);
        let bl = &self.bloecke;
        let t = threads.max(1).min(roh.len().max(1));
        let teile: Vec<io::Result<Vec<Entpackt>>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..t)
                .map(|k| {
                    let roh = &roh;
                    sc.spawn(move || roh.iter().skip(k).step_by(t).map(|(i, d, nur)| block_auszug(d, v2, bl[*i].n as usize, nf, Some(nur)).map(|zs| (*i, zs))).collect())
                })
                .collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        let mut nur: std::collections::HashMap<usize, Vec<u32>> = roh.into_iter().map(|(i, _, n)| (i, n)).collect();
        for teil in teile {
            for (i, zs) in teil? {
                self.vorrat.insert(i, (nur.remove(&i).unwrap_or_default(), zs));
            }
        }
        Ok(())
    }

    pub fn open(pfad: &str) -> io::Result<Tabelle> {
        let mut f = File::open(pfad)?;
        let mut m = [0u8; 8];
        f.read_exact(&mut m)?;
        if &m != MAGIC && &m != MAGIC2 {
            return Err(fehler("table: not AWGTAB1/AWGTAB2"));
        }
        let v2 = &m == MAGIC2;
        let len = f.seek(SeekFrom::End(0))?;
        if len < 32 {
            return Err(fehler("table: too short"));
        }
        f.seek(SeekFrom::End(-16))?;
        let mut t = [0u8; 16];
        f.read_exact(&mut t)?;
        if &t[8..] != ENDE {
            return Err(fehler("table: end missing (incomplete file?)"));
        }
        let vbeg = u64::from_le_bytes(t[..8].try_into().unwrap());
        if vbeg < 8 || vbeg > len - 16 {
            return Err(fehler("table: directory out of range"));
        }
        f.seek(SeekFrom::Start(vbeg))?;
        let mut v = vec![0u8; (len - 16 - vbeg) as usize];
        f.read_exact(&mut v)?;
        let mut i = 0;
        let name = |i: &mut usize| -> io::Result<String> {
            let l = vget(&v, i)? as usize;
            let s = String::from_utf8_lossy(v.get(*i..*i + l).ok_or_else(|| fehler("table: directory truncated"))?).into_owned();
            *i += l;
            Ok(s)
        };
        let nf = vget(&v, &mut i)? as usize;
        let felder = (0..nf).map(|_| name(&mut i)).collect::<io::Result<Vec<_>>>()?;
        let n = vget(&v, &mut i)? as usize;
        let mut bloecke = Vec::with_capacity(n);
        for _ in 0..n {
            let chrom = name(&mut i)?;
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
                return Err(fehler("table: blocks of a chromosome not contiguous"));
            }
            e.1 = i;
            if i > e.0 && bloecke[i - 1].letzte > b.erste {
                return Err(fehler("table: blocks not sorted by position"));
            }
        }
        let sp = crate::paket::selten_pfad(pfad);
        let selten = if crate::paket::schalter_selten() && std::path::Path::new(&sp).exists() { Some(Box::new(Tabelle::open(&sp)?)) } else { None };
        if selten.as_ref().is_some_and(|t| t.felder != felder) {
            return Err(fehler("table: rare part has other fields"));
        }
        Ok(Tabelle { f, felder, bloecke, bereiche, cache: None, vorrat: Default::default(), v2, breit: Default::default(), breit_zellen: Default::default(), selten })
    }

    pub fn block(&mut self, i: usize) -> io::Result<&[Zeile]> {
        if self.cache.as_ref().map(|c| c.0) != Some(i) {
            let b = &self.bloecke[i];
            let mut d = vec![0u8; b.laenge as usize];
            self.f.seek(SeekFrom::Start(b.beginn))?;
            self.f.read_exact(&mut d)?;
            let zs = block_auszug(&d, self.v2, b.n as usize, self.felder.len(), None)?;
            self.cache = Some((i, zs));
        }
        Ok(&self.cache.as_ref().unwrap().1)
    }

    /// Alle Zeilen mit genau dieser Position, REF und ALT (in Dateireihenfolge).
    pub fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        let out = self.suche_hier(chrom, pos, r, a)?;
        match (&self.selten, out.is_empty()) {
            (Some(s), true) => s.einzeln(chrom, pos, r, a),
            _ => Ok(out),
        }
    }

    /// Nur lesend, je möglichem Block ein Auszug an dieser Position (für den
    /// seltenen Teil mit kleinen Blöcken).
    pub fn einzeln(&self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        let mut out = Vec::new();
        for i in self.bloecke_bei(chrom, pos) {
            let b = &self.bloecke[i];
            let d = crate::paket::lesen_bei(&self.f, b.beginn, b.laenge as usize)?;
            for z in block_auszug(&d, self.v2, b.n as usize, self.felder.len(), Some(&[pos]))? {
                if z.pos == pos && z.r#ref == r && z.alt == a {
                    out.push(z);
                }
            }
        }
        Ok(out)
    }

    fn suche_hier(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        let mut out = Vec::new();
        for i in self.bloecke_bei(chrom, pos) {
            let zs = match self.vorrat.get(&i) {
                Some((nur, zs)) if nur.binary_search(&pos).is_ok() => &zs[..],
                _ => self.block(i)?,
            };
            let s = zs.partition_point(|z| z.pos < pos);
            for z in &zs[s..] {
                if z.pos != pos {
                    break;
                }
                if z.r#ref == r && z.alt == a {
                    out.push(z.clone());
                }
            }
        }
        Ok(out)
    }
}

/// Eine Zeile der ClinVar-VCF als Tabellenzeile (Chromosom mit "chr", REF/ALT
/// minimal wie gnomAD); None für Zeilen ohne ALT und Contigs außerhalb chr1-22, X, Y, M.
pub fn clinvar_zeile(l: &[u8]) -> Option<(String, Zeile)> {
    let t: Vec<&[u8]> = l.splitn(9, |&c| c == b'\t').collect();
    if t.len() < 8 || t[4] == b"." {
        return None;
    }
    let c = std::str::from_utf8(t[0]).ok()?;
    let c = match c {
        "MT" => "chrM".to_string(),
        _ if c.len() <= 2 => format!("chr{c}"),
        _ => return None,
    };
    let pos: u32 = std::str::from_utf8(t[1]).ok()?.parse().ok()?;
    let (p, r, a) = crate::paket::minimal(pos, &t[3].to_ascii_uppercase(), &t[4].to_ascii_uppercase());
    Some((c, Zeile { pos: p, r#ref: r, alt: a, felder: vec![t[2].to_vec(), t[7].to_vec()] }))
}

pub fn clinvar_packen(inp: &str, out: &str) -> io::Result<u64> {
    clinvar_schreiben(inp, out, None)
}

/// ClinVar gleich in Format 2 packen, auf `threads` Threads, jeder Block zurückgelesen und
/// verglichen: dieselbe Datei wie `clinvar_packen` und danach `umpacken`, das jeden Block
/// zweimal packt. Im Speicher liegt immer nur ein Chromosom.
pub fn clinvar_packen_direkt(inp: &str, out: &str, threads: usize) -> io::Result<u64> {
    clinvar_schreiben(inp, out, Some(threads))
}

fn clinvar_schreiben(inp: &str, out: &str, direkt: Option<usize>) -> io::Result<u64> {
    let mut r = crate::annotate::vcf_oeffnen(std::path::Path::new(inp), 3)?;
    let tmp = format!("{out}.tmp");
    let w = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
    let mut s = match direkt {
        Some(t) => Schreiber::mit_format(w, &["ID", "INFO"], true)?.mit_threads(t).mit_pruefung(),
        None => Schreiber::new(w, &["ID", "INFO"])?,
    };
    let mut n = 0u64;
    let mut ablegen = |je: &mut Vec<(String, Vec<Zeile>)>| -> io::Result<()> {
        for (c, mut zs) in je.drain(..) {
            // Kürzen auf die minimale Form kann die Position nach hinten schieben.
            zs.sort_by_key(|z| z.pos);
            for z in zs {
                s.add(&c, z)?;
                n += 1;
            }
        }
        Ok(())
    };
    let mut je: Vec<(String, Vec<Zeile>)> = Vec::new();
    let mut line = Vec::new();
    while r.read_line(&mut line)? {
        let Some((c, z)) = clinvar_zeile(&line) else { continue };
        if je.last().map(|x| &x.0) != Some(&c) {
            if direkt.is_some() {
                ablegen(&mut je)?;
            }
            je.push((c, Vec::new()));
        }
        je.last_mut().unwrap().1.push(z);
    }
    ablegen(&mut je)?;
    s.finish()?;
    std::fs::rename(&tmp, out)?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rundweg() {
        for v2 in [false, true] {
            rundweg_format(v2);
        }
        // rsID-Listen als Zahlen, gemischt mit Text, gleiches Ergebnis.
        let werte: [&[u8]; 9] = [b"rs1", b"rs1", b"", b"rs4000000000;rs7", b"rs7", b"rs4000000000", b"rs99;rs1;rs99", b"rs0", b"rs12"];
        let zs: Vec<Zeile> = (0..5000u32).map(|k| Zeile { pos: k, r#ref: b"A".to_vec(), alt: b"C".to_vec(), felder: vec![werte[(k * k % 9) as usize].to_vec(), b"x".to_vec()] }).collect();
        assert_eq!(block_dekodieren2(&block_kodieren2(&zs, 2).unwrap(), zs.len(), 2).unwrap(), zs);
        let mut zs2 = zs.clone();
        zs2[17].felder[0] = b"rs012".to_vec();
        assert_eq!(block_dekodieren2(&block_kodieren2(&zs2, 2).unwrap(), zs2.len(), 2).unwrap(), zs2);
        let blank: Vec<Zeile> = zs.iter().map(|z| Zeile { felder: vec![z.felder[0].iter().copied().filter(|c| !c.is_ascii_alphabetic()).collect(), z.felder[1].clone()], ..z.clone() }).collect();
        assert_eq!(block_dekodieren2(&block_kodieren2(&blank, 2).unwrap(), blank.len(), 2).unwrap(), blank);
        assert_eq!(block_kodieren2(&blank, 2).unwrap().len(), block_kodieren2(&zs, 2).unwrap().len());
        let nur = [3u32, 17, 4999];
        let a = block_auszug(&block_kodieren2(&zs2, 2).unwrap(), true, zs2.len(), 2, Some(&nur)).unwrap();
        assert_eq!(a, vec![zs2[3].clone(), zs2[17].clone(), zs2[4999].clone()]);
        // SNV-Code und alter Aufbau (ANNO_TAB_SNV=0) gemischt mit Indels und
        // Sonderfällen (N, gleiche Basen, Kleinbuchstaben, leeres Allel).
        let al: [(&[u8], &[u8]); 8] = [(b"A", b"C"), (b"T", b"G"), (b"AC", b"A"), (b"N", b"A"), (b"A", b"A"), (b"a", b"c"), (b"G", b""), (b"C", b"T")];
        let zs3: Vec<Zeile> = (0..3000u32).map(|k| { let (r, a) = al[(k * 7 % 8) as usize]; Zeile { pos: k / 3, r#ref: r.to_vec(), alt: a.to_vec(), felder: vec![format!("rs{k}").into_bytes()] } }).collect();
        for snv in [false, true] {
            let b = block_kodieren2_mit(&zs3, 1, snv).unwrap();
            assert_eq!(block_dekodieren2(&b, zs3.len(), 1).unwrap(), zs3);
            let nur = [0u32, 500, 999];
            let soll: Vec<Zeile> = zs3.iter().filter(|z| nur.contains(&z.pos)).cloned().collect();
            assert_eq!(block_auszug(&b, true, zs3.len(), 1, Some(&nur)).unwrap(), soll);
        }
    }

    fn rundweg_format(v2: bool) {
        let mut s = Schreiber::mit_format(Vec::new(), &["ID", "INFO"], v2).unwrap();
        let mut soll = Vec::new();
        for k in 0..70_000u32 {
            let z = Zeile { pos: 100 + k / 2, r#ref: b"A".to_vec(), alt: if k % 2 == 0 { b"C".to_vec() } else { b"GT".to_vec() }, felder: vec![k.to_string().into_bytes(), format!("CLNSIG=Benign;X={}", k % 7).into_bytes()] };
            s.add("chr1", z.clone()).unwrap();
            soll.push(z);
        }
        s.add("chr2", Zeile { pos: 5, r#ref: b"T".to_vec(), alt: b"A".to_vec(), felder: vec![b"1".to_vec(), Vec::new()] }).unwrap();
        let b = s.finish().unwrap();
        // Gleichzeitig gepackt: dieselbe Datei.
        let mut s4 = Schreiber::mit_format(Vec::new(), &["ID", "INFO"], v2).unwrap().mit_threads(4);
        for z in &soll {
            s4.add("chr1", z.clone()).unwrap();
        }
        s4.add("chr2", Zeile { pos: 5, r#ref: b"T".to_vec(), alt: b"A".to_vec(), felder: vec![b"1".to_vec(), Vec::new()] }).unwrap();
        assert_eq!(s4.finish().unwrap(), b);
        let p = std::env::temp_dir().join(format!("awgtab_{}_{v2}.awt", std::process::id()));
        std::fs::write(&p, &b).unwrap();
        let mut t = Tabelle::open(p.to_str().unwrap()).unwrap();
        assert_eq!(t.v2, v2);
        assert_eq!(t.felder, ["ID", "INFO"]);
        assert_eq!(t.bloecke.len(), 3);
        // Position an der Blockgrenze (65 536 / 2 = 32 768 + 100).
        let g = 100 + 32_767;
        assert_eq!(t.suche("chr1", g, b"A", b"GT").unwrap(), vec![soll[65_535].clone()]);
        assert_eq!(t.suche("chr1", g + 1, b"A", b"C").unwrap(), vec![soll[65_536].clone()]);
        assert!(t.suche("chr1", g, b"A", b"T").unwrap().is_empty());
        assert_eq!(t.suche("chr2", 5, b"T", b"A").unwrap()[0].felder[1], b"");
        assert!(t.suche("chr3", 5, b"T", b"A").unwrap().is_empty());
        std::fs::remove_file(p).ok();
    }
}
