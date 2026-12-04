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

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"AWGPAK1\n";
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
pub(crate) fn vget(b: &[u8], i: &mut usize) -> io::Result<u64> {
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

pub(crate) fn packen(b: &[u8]) -> io::Result<Vec<u8>> {
    let mut o = lzma_rust2::Lzma2Options::with_preset(9);
    o.lzma_options.dict_size = DICT;
    let mut w = lzma_rust2::Lzma2Writer::new(Vec::new(), o);
    w.write_all(b)?;
    w.finish()
}
pub(crate) fn entpacken(b: &[u8], roh: usize) -> io::Result<Vec<u8>> {
    let mut r = lzma_rust2::Lzma2Reader::new(b, DICT, None);
    let mut o = Vec::with_capacity(roh);
    r.read_to_end(&mut o)?;
    if o.len() != roh {
        return Err(fehler("Paket: Spalte hat falsche Länge"));
    }
    Ok(o)
}

/// Kodiert einen Block (alle Einträge desselben Chromosoms, nach Position sortiert).
pub fn block_kodieren(es: &[Eintrag]) -> io::Result<Vec<u8>> {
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

pub fn block_dekodieren(b: &[u8]) -> io::Result<Vec<Eintrag>> {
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
    let dict: Vec<String> = String::from_utf8_lossy(&sp[4]).split('\n').map(|s| s.to_string()).collect();
    let mut k = [0usize; NSP];
    let mut out = Vec::with_capacity(n);
    let (mut lpos, mut lan) = (0i64, 0i64);
    let mut ratio = [0.0f64; 8];
    for _ in 0..n {
        let mut e = Eintrag::default();
        lpos += unzz(vget(&sp[0], &mut k[0])?);
        e.pos = lpos as u32;
        let c = *sp[1].get(k[1]).ok_or_else(|| fehler("Paket: Allel fehlt"))?;
        k[1] += 1;
        if c == 0 {
            for z in [&mut e.r#ref, &mut e.alt] {
                let l = vget(&sp[2], &mut k[2])? as usize;
                z.extend(sp[2].get(k[2]..k[2] + l).ok_or_else(|| fehler("Paket: Allel abgeschnitten"))?);
                k[2] += l;
            }
        } else {
            e.r#ref = vec![BASEN[((c - 1) / 4) as usize]];
            e.alt = vec![BASEN[((c - 1) % 4) as usize]];
        }
        let id = vget(&sp[3], &mut k[3])? as usize;
        e.filter = dict.get(id).cloned().ok_or_else(|| fehler("Paket: Filter fehlt"))?;
        e.ac = vget(&sp[5], &mut k[5])?;
        lan += unzz(vget(&sp[6], &mut k[6])?);
        e.an = lan as u64;
        e.nhomalt = vget(&sp[7], &mut k[7])?;
        for g in 0..8 {
            e.gac[g] = vget(&sp[8], &mut k[8])?;
            if e.gac[g] > 0 {
                let p = (e.an as f64 * ratio[g]).round() as i64;
                e.gan[g] = (p + unzz(vget(&sp[9], &mut k[9])?)) as u64;
                if e.an > 0 {
                    ratio[g] = e.gan[g] as f64 / e.an as f64;
                }
            }
        }
        let f = vget(&sp[10], &mut k[10])?;
        if f > 0 {
            e.faf = (faf_vorhersage(&e) - unzz(f - 1)) as u64;
        }
        let g = *sp[11].get(k[11]).ok_or_else(|| fehler("Paket: grpmax fehlt"))?;
        k[11] += 1;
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
}

impl<W: Write> Schreiber<W> {
    pub fn new(mut w: W) -> io::Result<Self> {
        w.write_all(MAGIC)?;
        Ok(Schreiber { w, pos: MAGIC.len() as u64, bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new() })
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
        let b = block_kodieren(&self.puffer)?;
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
    vorrat: std::collections::HashMap<usize, Vec<Eintrag>>,
}

impl Paket {
    pub fn open(pfad: &str) -> io::Result<Paket> {
        let mut f = File::open(pfad)?;
        let mut m = [0u8; 8];
        f.read_exact(&mut m)?;
        if &m != MAGIC {
            return Err(fehler("Paket: kein AWGPAK1"));
        }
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
        Ok(Paket { f, bloecke, bereiche, cache: None, vorrat: Default::default() })
    }

    /// Blöcke, in denen eine Position stehen kann.
    fn bloecke_bei(&self, chrom: &str, pos: u32) -> std::ops::Range<usize> {
        let Some(&(a0, a1)) = self.bereiche.get(chrom) else { return 0..0 };
        let erster = a0 + self.bloecke[a0..=a1].partition_point(|b| b.letzte < pos);
        let n = self.bloecke[erster..=a1.max(erster.saturating_sub(1))].iter().take_while(|b| b.erste <= pos).count();
        erster..erster + n
    }

    /// Entpackt alle Blöcke für diese Positionen gleichzeitig (LZMA2 ist der
    /// teure Schritt: ein Thread schafft nur rund einen Block je 50 ms). Blöcke
    /// aus früheren Aufrufen, die nicht mehr gebraucht werden, fallen weg.
    pub fn vorladen(&mut self, stellen: &[(&str, u32)], threads: usize) -> io::Result<()> {
        let mut idx: Vec<usize> = stellen.iter().flat_map(|(c, p)| self.bloecke_bei(c, *p)).collect();
        idx.sort_unstable();
        idx.dedup();
        self.vorrat.retain(|i, _| idx.binary_search(i).is_ok());
        let neu: Vec<usize> = idx.into_iter().filter(|i| !self.vorrat.contains_key(i) && self.cache.as_ref().map(|c| c.0) != Some(*i)).collect();
        let mut roh = Vec::with_capacity(neu.len());
        for &i in &neu {
            let b = &self.bloecke[i];
            let mut d = vec![0u8; b.laenge as usize];
            self.f.seek(SeekFrom::Start(b.beginn))?;
            self.f.read_exact(&mut d)?;
            roh.push((i, d));
        }
        let t = threads.max(1).min(roh.len().max(1));
        let teile: Vec<io::Result<Vec<Entpackt>>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..t)
                .map(|k| {
                    let roh = &roh;
                    sc.spawn(move || roh.iter().skip(k).step_by(t).map(|(i, d)| block_dekodieren(d).map(|es| (*i, es))).collect())
                })
                .collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        for teil in teile {
            for (i, es) in teil? {
                if es.len() != self.bloecke[i].n as usize {
                    return Err(fehler("Paket: Block hat falsche Anzahl"));
                }
                self.vorrat.insert(i, es);
            }
        }
        Ok(())
    }

    pub fn block(&mut self, i: usize) -> io::Result<&[Eintrag]> {
        if self.vorrat.contains_key(&i) {
            return Ok(&self.vorrat[&i]);
        }
        if self.cache.as_ref().map(|c| c.0) != Some(i) {
            let b = &self.bloecke[i];
            let mut d = vec![0u8; b.laenge as usize];
            self.f.seek(SeekFrom::Start(b.beginn))?;
            self.f.read_exact(&mut d)?;
            let es = block_dekodieren(&d)?;
            if es.len() != b.n as usize {
                return Err(fehler("Paket: Block hat falsche Anzahl"));
            }
            self.cache = Some((i, es));
        }
        Ok(&self.cache.as_ref().unwrap().1)
    }

    /// Sucht eine Variante (REF/ALT minimal und links ausgerichtet wie in gnomAD).
    pub fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Option<Eintrag>> {
        // Blöcke eines Chromosoms liegen hintereinander und sind nach Position sortiert;
        // eine Position kann an einer Blockgrenze in zwei Blöcken stehen.
        for i in self.bloecke_bei(chrom, pos) {
            let es = self.block(i)?;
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
        let mut s = Schreiber::new(Vec::new()).unwrap();
        s.add(&c, e.clone()).unwrap();
        let v = s.finish().unwrap();
        let p = std::env::temp_dir().join(format!("awgp-test-{}.agp", std::process::id()));
        std::fs::write(&p, &v).unwrap();
        let mut pk = Paket::open(p.to_str().unwrap()).unwrap();
        assert_eq!(pk.suche("chr21", 5030319, b"C", b"T").unwrap(), Some(e));
        assert_eq!(pk.suche("chr21", 5030319, b"C", b"G").unwrap(), None);
        assert_eq!(pk.suche("chr22", 5030319, b"C", b"T").unwrap(), None);
        std::fs::remove_file(p).ok();
    }
}
