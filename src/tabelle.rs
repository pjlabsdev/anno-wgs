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
    let d = b.get(*i..*i + l).ok_or_else(|| fehler("Tabelle: Block abgeschnitten"))?;
    *i += l;
    entpacken(d, roh)
}

fn text(o: &mut Vec<u8>, x: &[u8]) -> io::Result<()> {
    if x.contains(&b'\n') {
        return Err(fehler("Tabelle: Wert enthält Zeilenumbruch"));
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
            return Err(fehler("Tabelle: falsche Anzahl Felder"));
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

pub fn block_dekodieren(b: &[u8], n: usize, nf: usize) -> io::Result<Vec<Zeile>> {
    let mut i = 0;
    let sp: Vec<Vec<u8>> = (0..3 + nf).map(|_| spalte_lesen(b, &mut i)).collect::<io::Result<_>>()?;
    let mut tx: Vec<std::slice::Split<'_, u8, _>> = sp[1..].iter().map(|s| s.split(|&c| c == b'\n')).collect();
    let mut zs = Vec::with_capacity(n);
    let (mut j, mut pos) = (0usize, 0u32);
    for _ in 0..n {
        pos += vget(&sp[0], &mut j)? as u32;
        let mut w = tx.iter_mut().map(|t| t.next().map(|x| x.to_vec()).ok_or_else(|| fehler("Tabelle: Spalte zu kurz")));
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
}

impl<W: Write> Schreiber<W> {
    /// Blöcke auf so vielen Threads packen (LZMA2 Stufe 9 ist der teure Schritt).
    pub fn mit_threads(mut self, t: usize) -> Self {
        self.threads = t.max(1);
        self
    }
    pub fn new(mut w: W, felder: &[&str]) -> io::Result<Self> {
        w.write_all(MAGIC)?;
        Ok(Schreiber { w, pos: 8, felder: felder.iter().map(|s| s.to_string()).collect(), bloecke: Vec::new(), chrom: String::new(), puffer: Vec::new(), warte: Vec::new(), threads: 1 })
    }
    pub fn add(&mut self, chrom: &str, z: Zeile) -> io::Result<()> {
        if chrom != self.chrom {
            self.leeren()?;
            if self.bloecke.iter().any(|b| b.chrom == chrom) {
                return Err(fehler("Tabelle: Chromosom kommt zweimal vor"));
            }
            self.chrom = chrom.to_string();
        } else if let Some(l) = self.puffer.last() {
            if z.pos < l.pos {
                return Err(fehler("Tabelle: Eingabe nicht nach Position sortiert"));
            }
        } else if let Some((c, w)) = self.warte.last() {
            if c == chrom && z.pos < w.last().map_or(0, |x| x.pos) {
                return Err(fehler("Tabelle: Eingabe nicht nach Position sortiert"));
            }
        } else if let Some(b) = self.bloecke.last() {
            if b.chrom == chrom && z.pos < b.letzte {
                return Err(fehler("Tabelle: Eingabe nicht nach Position sortiert"));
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
        let gepackt: Vec<io::Result<Vec<u8>>> = std::thread::scope(|sc| {
            let h: Vec<_> = warte.iter().map(|(_, zs)| sc.spawn(move || block_kodieren(zs, nf))).collect();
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
        let mut v = Vec::new();
        vput(&mut v, self.felder.len() as u64);
        for f in &self.felder {
            vput(&mut v, f.len() as u64);
            v.extend(f.as_bytes());
        }
        vput(&mut v, self.bloecke.len() as u64);
        for b in &self.bloecke {
            vput(&mut v, b.chrom.len() as u64);
            v.extend(b.chrom.as_bytes());
            for x in [b.erste as u64, b.letzte as u64, b.n as u64, b.beginn, b.laenge] {
                vput(&mut v, x);
            }
        }
        self.w.write_all(&v)?;
        self.w.write_all(&self.pos.to_le_bytes())?;
        self.w.write_all(ENDE)?;
        self.w.flush()?;
        Ok(self.w)
    }
}

pub struct Tabelle {
    f: File,
    pub felder: Vec<String>,
    pub bloecke: Vec<BlockInfo>,
    bereiche: std::collections::HashMap<String, (usize, usize)>,
    cache: Option<(usize, Vec<Zeile>)>,
    vorrat: std::collections::HashMap<usize, Vec<Zeile>>,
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

    /// Entpackt alle Blöcke für diese Positionen gleichzeitig (wie `Paket::vorladen`).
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
            roh.push((i, d, b.n as usize));
        }
        let nf = self.felder.len();
        let t = threads.max(1).min(roh.len().max(1));
        let teile: Vec<io::Result<Vec<Entpackt>>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..t)
                .map(|k| {
                    let roh = &roh;
                    sc.spawn(move || roh.iter().skip(k).step_by(t).map(|(i, d, n)| block_dekodieren(d, *n, nf).map(|zs| (*i, zs))).collect())
                })
                .collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        for teil in teile {
            for (i, zs) in teil? {
                self.vorrat.insert(i, zs);
            }
        }
        Ok(())
    }

    pub fn open(pfad: &str) -> io::Result<Tabelle> {
        let mut f = File::open(pfad)?;
        let mut m = [0u8; 8];
        f.read_exact(&mut m)?;
        if &m != MAGIC {
            return Err(fehler("Tabelle: kein AWGTAB1"));
        }
        let len = f.seek(SeekFrom::End(0))?;
        if len < 32 {
            return Err(fehler("Tabelle: zu kurz"));
        }
        f.seek(SeekFrom::End(-16))?;
        let mut t = [0u8; 16];
        f.read_exact(&mut t)?;
        if &t[8..] != ENDE {
            return Err(fehler("Tabelle: Ende fehlt (unvollständige Datei?)"));
        }
        let vbeg = u64::from_le_bytes(t[..8].try_into().unwrap());
        if vbeg < 8 || vbeg > len - 16 {
            return Err(fehler("Tabelle: Verzeichnis außerhalb"));
        }
        f.seek(SeekFrom::Start(vbeg))?;
        let mut v = vec![0u8; (len - 16 - vbeg) as usize];
        f.read_exact(&mut v)?;
        let mut i = 0;
        let name = |i: &mut usize| -> io::Result<String> {
            let l = vget(&v, i)? as usize;
            let s = String::from_utf8_lossy(v.get(*i..*i + l).ok_or_else(|| fehler("Tabelle: Verzeichnis abgeschnitten"))?).into_owned();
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
                return Err(fehler("Tabelle: Blöcke eines Chromosoms nicht zusammenhängend"));
            }
            e.1 = i;
            if i > e.0 && bloecke[i - 1].letzte > b.erste {
                return Err(fehler("Tabelle: Blöcke nicht nach Position sortiert"));
            }
        }
        Ok(Tabelle { f, felder, bloecke, bereiche, cache: None, vorrat: Default::default() })
    }

    pub fn block(&mut self, i: usize) -> io::Result<&[Zeile]> {
        if self.vorrat.contains_key(&i) {
            return Ok(&self.vorrat[&i]);
        }
        if self.cache.as_ref().map(|c| c.0) != Some(i) {
            let b = &self.bloecke[i];
            let mut d = vec![0u8; b.laenge as usize];
            self.f.seek(SeekFrom::Start(b.beginn))?;
            self.f.read_exact(&mut d)?;
            let zs = block_dekodieren(&d, b.n as usize, self.felder.len())?;
            self.cache = Some((i, zs));
        }
        Ok(&self.cache.as_ref().unwrap().1)
    }

    /// Alle Zeilen mit genau dieser Position, REF und ALT (in Dateireihenfolge).
    pub fn suche(&mut self, chrom: &str, pos: u32, r: &[u8], a: &[u8]) -> io::Result<Vec<Zeile>> {
        let mut out = Vec::new();
        for i in self.bloecke_bei(chrom, pos) {
            let zs = self.block(i)?;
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
    let mut r = gc_io::vcf::Reader::open(inp, 3)?;
    let mut je: Vec<(String, Vec<Zeile>)> = Vec::new();
    let mut line = Vec::new();
    while r.read_line(&mut line)? {
        let Some((c, z)) = clinvar_zeile(&line) else { continue };
        if je.last().map(|x| &x.0) != Some(&c) {
            je.push((c, Vec::new()));
        }
        je.last_mut().unwrap().1.push(z);
    }
    let tmp = format!("{out}.tmp");
    let mut s = Schreiber::new(std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?), &["ID", "INFO"])?;
    let mut n = 0u64;
    for (c, mut zs) in je {
        // Kürzen auf die minimale Form kann die Position nach hinten schieben.
        zs.sort_by_key(|z| z.pos);
        for z in zs {
            s.add(&c, z)?;
            n += 1;
        }
    }
    s.finish()?;
    std::fs::rename(&tmp, out)?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rundweg() {
        let mut s = Schreiber::new(Vec::new(), &["ID", "INFO"]).unwrap();
        let mut soll = Vec::new();
        for k in 0..70_000u32 {
            let z = Zeile { pos: 100 + k / 2, r#ref: b"A".to_vec(), alt: if k % 2 == 0 { b"C".to_vec() } else { b"GT".to_vec() }, felder: vec![k.to_string().into_bytes(), format!("CLNSIG=Benign;X={}", k % 7).into_bytes()] };
            s.add("chr1", z.clone()).unwrap();
            soll.push(z);
        }
        s.add("chr2", Zeile { pos: 5, r#ref: b"T".to_vec(), alt: b"A".to_vec(), felder: vec![b"1".to_vec(), Vec::new()] }).unwrap();
        let b = s.finish().unwrap();
        // Gleichzeitig gepackt: dieselbe Datei.
        let mut s4 = Schreiber::new(Vec::new(), &["ID", "INFO"]).unwrap().mit_threads(4);
        for z in &soll {
            s4.add("chr1", z.clone()).unwrap();
        }
        s4.add("chr2", Zeile { pos: 5, r#ref: b"T".to_vec(), alt: b"A".to_vec(), felder: vec![b"1".to_vec(), Vec::new()] }).unwrap();
        assert_eq!(s4.finish().unwrap(), b);
        let p = std::env::temp_dir().join(format!("awgtab_{}.awt", std::process::id()));
        std::fs::write(&p, &b).unwrap();
        let mut t = Tabelle::open(p.to_str().unwrap()).unwrap();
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
