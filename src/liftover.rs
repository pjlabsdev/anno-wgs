//! Liftover GRCh37 → GRCh38 für die Nachschlage-Pakete (gnomAD, ClinVar, dbSNP
//! liegen nur auf GRCh38). Folgen und HGVS bleiben auf GRCh37; nur der Schlüssel
//! (Chromosom, Position, REF, ALT) für die Pakete wird übertragen.
//!
//! Kettendatei im UCSC-Format (`grch37_to_grch38.over.chain.gz`). Eine Variante
//! wird nur übertragen, wenn ihr ganzer Bereich (bei Indels samt Ankerbase) in
//! genau einem ungelückten Block liegt und kein anderer Block auf ein
//! Hauptchromosom dieselbe Stelle abdeckt; sonst bleibt sie ohne Treffer (im
//! Protokoll gezählt). Blöcke auf ALT-Contigs zählen nur, wenn kein Block auf
//! ein Hauptchromosom passt; da die Pakete nur Hauptchromosomen haben, bleiben
//! sie dann ohne Treffer.
//!
//! Indels werden wie in gnomAD links ausgerichtet geschlüsselt. Auf dem
//! Plusstrang wird dafür in GRCh37 nach links geschoben, auf dem Minusstrang
//! nach rechts (das wird nach dem Umdrehen links); die Ankerbase kommt aus der
//! GRCh37-Sequenz neben der Variante. Weicht die GRCh38-Sequenz im Block an der
//! Stelle ab (seltene Fehlerkorrekturen zwischen den Builds), findet der
//! Schlüssel einfach keinen Eintrag: ein Treffer ist nie falsch, höchstens fehlt er.

use std::collections::HashMap;
use std::io::{self, BufRead};

#[derive(Clone, Debug)]
struct Block {
    /// Beginn in GRCh37, 0-basiert.
    q0: u64,
    laenge: u64,
    ziel: u32,
    /// Beginn in GRCh38 auf dem Zielstrang, 0-basiert.
    t0: u64,
    minus: bool,
    t_groesse: u64,
}

pub struct Kette {
    /// Je GRCh37-Chromosom (ohne "chr") die Blöcke, nach q0 sortiert.
    bloecke: HashMap<String, Vec<Block>>,
    ziele: Vec<String>,
    /// Je Chromosom und Fach von 2^FACH Basen die Blöcke, die es berühren. Ein laufendes
    /// Maximum der Blockenden war zu langsam: lange Blöcke anderer Ketten zwingen dann über
    /// Tausende Blöcke (HG002 GRCh37: rund 50 µs je Allel).
    faecher: HashMap<String, Vec<Vec<u32>>>,
}

/// Fachgröße der Suche: 2^16 Basen.
const FACH: u32 = 16;

/// Name ohne "chr", MT für das Mitochondrium.
pub fn kurz(c: &str) -> &str {
    let k = c.strip_prefix("chr").unwrap_or(c);
    if k == "M" {
        "MT"
    } else {
        k
    }
}

fn haupt(c: &str) -> bool {
    let k = kurz(c);
    matches!(k, "X" | "Y" | "MT") || k.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n))
}

/// Ergebnis eines Liftovers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Lift {
    /// (GRCh38-Chromosom, Position, REF, ALT) in der Form von `paket::minimal`.
    Ja(String, u32, Vec<u8>, Vec<u8>),
    /// keine Kette an der Stelle
    Fehlt,
    /// über eine Blockgrenze oder mehrdeutig
    Grenze,
    /// nur auf ALT-Contig
    Alt,
}

fn revkomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

impl Kette {
    pub fn lesen(pfad: &str) -> io::Result<Kette> {
        let f = std::fs::File::open(pfad)?;
        let r: Box<dyn BufRead> = if pfad.ends_with(".gz") { Box::new(io::BufReader::new(flate2::read::MultiGzDecoder::new(f))) } else { Box::new(io::BufReader::new(f)) };
        Self::aus(r)
    }

    pub fn aus(r: impl BufRead) -> io::Result<Kette> {
        let fehler = |m: &str| io::Error::new(io::ErrorKind::InvalidData, format!("chain file: {m}"));
        let mut bloecke: HashMap<String, Vec<Block>> = HashMap::new();
        let mut ziele: Vec<String> = Vec::new();
        let mut zi: HashMap<String, u32> = HashMap::new();
        // laufende Kette: (Quelle, Ziel-Index, Zielgröße, minus, q, t)
        let mut cur: Option<(String, u32, u64, bool, u64, u64)> = None;
        for l in r.lines() {
            let l = l?;
            let t: Vec<&str> = l.split_whitespace().collect();
            if t.is_empty() {
                cur = None;
                continue;
            }
            if t[0] == "chain" {
                if t.len() < 12 {
                    return Err(fehler("header line too short"));
                }
                let zahl = |s: &str| s.parse::<u64>().map_err(|_| fehler("not a number"));
                if t[4] != "+" {
                    return Err(fehler("source strand must be +"));
                }
                let ziel = t[7].to_string();
                let n = ziele.len() as u32;
                let i = *zi.entry(ziel.clone()).or_insert_with(|| {
                    ziele.push(ziel.clone());
                    n
                });
                cur = Some((kurz(t[2]).to_string(), i, zahl(t[8])?, t[9] == "-", zahl(t[5])?, zahl(t[10])?));
                continue;
            }
            let Some((q, ziel, tg, minus, qp, tp)) = cur.as_mut() else { return Err(fehler("block without header")) };
            let groesse: u64 = t[0].parse().map_err(|_| fehler("block size"))?;
            bloecke.entry(q.clone()).or_default().push(Block { q0: *qp, laenge: groesse, ziel: *ziel, t0: *tp, minus: *minus, t_groesse: *tg });
            if t.len() >= 3 {
                let dq: u64 = t[1].parse().map_err(|_| fehler("gap"))?;
                let dt: u64 = t[2].parse().map_err(|_| fehler("gap"))?;
                *qp += groesse + dq;
                *tp += groesse + dt;
            } else {
                cur = None;
            }
        }
        let mut faecher = HashMap::new();
        for (c, v) in bloecke.iter_mut() {
            v.sort_by_key(|b| b.q0);
            let mut f: Vec<Vec<u32>> = Vec::new();
            for (i, b) in v.iter().enumerate() {
                if b.laenge == 0 {
                    continue;
                }
                let (von, bis) = ((b.q0 >> FACH) as usize, ((b.q0 + b.laenge - 1) >> FACH) as usize);
                if f.len() <= bis {
                    f.resize(bis + 1, Vec::new());
                }
                for x in &mut f[von..=bis] {
                    x.push(i as u32);
                }
            }
            faecher.insert(c.clone(), f);
        }
        Ok(Kette { bloecke, ziele, faecher })
    }

    /// Alle Blöcke, die den 0-basierten Bereich [a, e) ganz oder teilweise abdecken.
    fn treffer(&self, chrom: &str, a: u64, e: u64) -> Vec<&Block> {
        let k = kurz(chrom);
        let (Some(v), Some(f)) = (self.bloecke.get(k), self.faecher.get(k)) else { return vec![] };
        if e <= a {
            return vec![];
        }
        let (von, bis) = ((a >> FACH) as usize, ((e - 1) >> FACH) as usize);
        let mut idx: Vec<u32> = f.get(von..=bis.min(f.len().saturating_sub(1))).unwrap_or(&[]).iter().flatten().copied().collect();
        if von != bis {
            idx.sort_unstable();
            idx.dedup();
        }
        idx.iter().map(|&i| &v[i as usize]).filter(|b| b.q0 < e && b.q0 + b.laenge > a).collect()
    }

    /// Langsame Vergleichssuche für Tests.
    #[cfg(test)]
    fn treffer_alle(&self, chrom: &str, a: u64, e: u64) -> Vec<&Block> {
        let Some(v) = self.bloecke.get(kurz(chrom)) else { return vec![] };
        v.iter().filter(|b| b.q0 < e && b.q0 + b.laenge > a).collect()
    }

    /// Den Block, der [a, e) ganz enthält, nach den Regeln oben.
    fn block(&self, chrom: &str, a: u64, e: u64) -> Result<&Block, Lift> {
        let alle = self.treffer(chrom, a, e);
        if alle.is_empty() {
            return Err(Lift::Fehlt);
        }
        let h: Vec<&&Block> = alle.iter().filter(|b| haupt(&self.ziele[b.ziel as usize])).collect();
        if h.is_empty() {
            return Err(Lift::Alt);
        }
        if h.len() > 1 || h[0].q0 > a || h[0].q0 + h[0].laenge < e {
            return Err(Lift::Grenze);
        }
        Ok(h[0])
    }

    /// Position (0-basiert) im Block auf GRCh38 (Plusstrang-Koordinate).
    fn abbilden(b: &Block, q: u64) -> u64 {
        let o = q - b.q0;
        if b.minus {
            b.t_groesse - 1 - (b.t0 + o)
        } else {
            b.t0 + o
        }
    }

    /// Variante (1-basiert, VCF-Form) von GRCh37 nach GRCh38; `seq` ist das
    /// GRCh37-Chromosom (Großbuchstaben).
    pub fn variante(&self, chrom: &str, pos: u32, r: &[u8], a: &[u8], seq: &[u8]) -> Lift {
        match self.variante_roh(chrom, pos, r, a, seq) {
            Lift::Ja(c, p, r, a) if c == "chrY" => {
                // pseudoautosomale Bereiche: GRCh38-Daten (gnomAD, ClinVar) führen sie
                // auf chrX (ClinVar-Prüfung: 3 Fälle)
                let (p, c) = if (10_001..=2_781_479).contains(&p) {
                    (p, "chrX")
                } else if (56_887_903..=57_217_415).contains(&p) {
                    (p - 56_887_903 + 155_701_383, "chrX")
                } else {
                    (p, "chrY")
                };
                Lift::Ja(c.into(), p, r, a)
            }
            l => l,
        }
    }

    fn variante_roh(&self, chrom: &str, pos: u32, r: &[u8], a: &[u8], seq: &[u8]) -> Lift {
        let (mut p, mut r, mut a) = crate::paket::minimal(pos, r, a);
        let indel = r.len() != a.len();
        // vorläufiger Block für den Strang
        let minus = match self.block(chrom, (p - 1) as u64, (p - 1) as u64 + r.len() as u64) {
            Ok(b) => b.minus,
            Err(e) => return e,
        };
        if indel && r[0] == a[0] {
            // Ankerbase vorn: der veränderte Teil steht hinter ihr
            let (kurz_, lang) = if r.len() < a.len() { (&r, &a) } else { (&a, &r) };
            let mut stueck: Vec<u8> = lang[kurz_.len()..].to_vec();
            let del = r.len() > a.len();
            let mut q = p as usize + 1; // 1-basiert: erste Base nach dem Anker
            // Der ganze Wiederholungsbereich, in dem die Lücke wandern kann, muss in
            // einem lückenlosen Block liegen. Sonst hat GRCh38 dort eine andere
            // Wiederholungszahl und die Variante hieße dort anders (ClinVar-Prüfung:
            // 15 Fälle wie chr2:73613031 GGA-Wiederholung).
            if !wiederholung_pruefen() {
            } else if let Some((lo, hi)) = schiebebereich(seq, q, &stueck, del) {
                if let Err(e) = self.block(chrom, lo, hi) {
                    return e;
                }
            } else {
                return Lift::Grenze;
            }
            if minus {
                // nach rechts schieben, solange die Base hinter dem Stück gleich seinem ersten ist
                loop {
                    let nach = if del { q - 1 + stueck.len() } else { q - 1 };
                    match seq.get(nach) {
                        Some(&x) if x == stueck[0] => {
                            stueck.rotate_left(1);
                            q += 1;
                        }
                        _ => break,
                    }
                }
                // Darstellung mit rechter Flanke statt Anker: Bereich q..q+len-1 (+ Flanke)
                let flanke_pos = if del { q - 1 + stueck.len() } else { q - 1 };
                let Some(&fl) = seq.get(flanke_pos) else { return Lift::Grenze };
                let (r37, a37): (Vec<u8>, Vec<u8>) = if del { ([&stueck[..], &[fl]].concat(), vec![fl]) } else { (vec![fl], [&stueck[..], &[fl]].concat()) };
                let beginn = (q - 1) as u64; // 0-basiert
                let ende = beginn + r37.len() as u64;
                let b = match self.block(chrom, beginn, ende) {
                    Ok(b) => b,
                    Err(e) => return e,
                };
                let p38 = Self::abbilden(b, ende - 1) + 1;
                let (rr, aa) = (revkomp(&r37), revkomp(&a37));
                let (p, rr, aa) = crate::paket::minimal(p38 as u32, &rr, &aa);
                return Lift::Ja(self.ziele[b.ziel as usize].clone(), p, rr, aa);
            } else {
                // nach links schieben (VCF ist meist schon links ausgerichtet)
                loop {
                    let vor = q - 2; // 0-basiert: Base vor dem Stück = Anker
                    let letztes = *stueck.last().unwrap();
                    if q < 2 || seq.get(vor) != Some(&letztes) {
                        break;
                    }
                    stueck.rotate_right(1);
                    q -= 1;
                }
                let anker = match seq.get(q - 2) {
                    Some(&x) => x,
                    None => return Lift::Grenze,
                };
                p = (q - 1) as u32;
                if del {
                    r = [&[anker][..], &stueck[..]].concat();
                    a = vec![anker];
                } else {
                    r = vec![anker];
                    a = [&[anker][..], &stueck[..]].concat();
                }
            }
        }
        let beginn = (p - 1) as u64;
        let ende = beginn + r.len() as u64;
        let b = match self.block(chrom, beginn, ende) {
            Ok(b) => b,
            Err(e) => return e,
        };
        if b.minus {
            // SNV/MNV (gleich lang) oder Indel ohne Anker: umdrehen
            let p38 = Self::abbilden(b, ende - 1) + 1;
            let (p, rr, aa) = crate::paket::minimal(p38 as u32, &revkomp(&r), &revkomp(&a));
            Lift::Ja(self.ziele[b.ziel as usize].clone(), p, rr, aa)
        } else {
            let p38 = Self::abbilden(b, beginn) + 1;
            Lift::Ja(self.ziele[b.ziel as usize].clone(), p38 as u32, r, a)
        }
    }
}

/// ANNO_LIFT_WIEDERHOLUNG=0: Wiederholungsbereich von Indels nicht prüfen.
fn wiederholung_pruefen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_LIFT_WIEDERHOLUNG").map(|v| v != "0").unwrap_or(true))
}

/// 0-basierter Bereich [lo, hi) von der Ankerbase der ganz links stehenden bis
/// zur Flankenbase der ganz rechts stehenden Schreibweise eines Indels.
/// `q` ist 1-basiert die erste Base nach dem Anker.
fn schiebebereich(seq: &[u8], q: usize, stueck: &[u8], del: bool) -> Option<(u64, u64)> {
    let n = stueck.len();
    // nach links
    let mut st = stueck.to_vec();
    let mut l = q;
    while l >= 2 && seq.get(l - 2) == st.last() {
        st.rotate_right(1);
        l -= 1;
    }
    // nach rechts
    let mut st = stueck.to_vec();
    let mut r = q;
    loop {
        let nach = if del { r - 1 + n } else { r - 1 };
        match seq.get(nach) {
            Some(&x) if x == st[0] => {
                st.rotate_left(1);
                r += 1;
            }
            _ => break,
        }
    }
    if l < 2 {
        return None;
    }
    let lo = (l - 2) as u64;
    let hi = (r - 1 + if del { n } else { 0 } + 1) as u64;
    if hi as usize > seq.len() {
        return None;
    }
    Some((lo, hi))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Quelle "1" 0..100 Plus nach chr1 1000..1100; "2" 0..50 Minus nach chr2 (Größe 500) 100..150;
    // "3" 0..20 nach chr3, Lücke 5/0, 25..45 nach chr3 20..40.
    const KETTE: &str = "chain 1 1 200 + 0 100 chr1 5000 + 1000 1100 1\n100\n\nchain 1 2 200 + 0 50 chr2 500 - 100 150 2\n50\n\nchain 1 3 100 + 0 45 chr3 100 + 0 40 3\n20 5 0\n20\n\n";

    fn k() -> Kette {
        Kette::aus(KETTE.as_bytes()).unwrap()
    }

    #[test]
    fn snv_plus_und_minus() {
        let s = vec![b'A'; 100];
        assert_eq!(k().variante("1", 11, b"A", b"G", &s), Lift::Ja("chr1".into(), 1011, b"A".to_vec(), b"G".to_vec()));
        // Minus: 0-basiert 10 -> 500-1-(100+10) = 389 -> 1-basiert 390, Basen umgedreht
        assert_eq!(k().variante("chr2", 11, b"A", b"G", &s), Lift::Ja("chr2".into(), 390, b"T".to_vec(), b"C".to_vec()));
        assert_eq!(k().variante("4", 11, b"A", b"G", &s), Lift::Fehlt);
        // in der Lücke von "3" (0-basiert 20..25) und über die Grenze
        assert_eq!(k().variante("3", 22, b"A", b"G", &s), Lift::Fehlt);
        assert_eq!(k().variante("3", 20, b"AAAAAAA", b"A", &s), Lift::Grenze);
    }

    #[test]
    fn faecher_wie_alle() {
        // Blöcke über Fachgrenzen (2^16) hinweg, eine lange Kette über viele Fächer
        let t = "chain 1 1 300000 + 0 300000 chr1 300000 + 0 300000 1\n70000 10 10\n100000 0 5\n129990\n\nchain 1 1 300000 + 65000 66000 chr5 1000 + 0 1000 2\n1000\n\n";
        let k = Kette::aus(t.as_bytes()).unwrap();
        for (a, e) in [(0, 1), (65_535, 65_537), (69_999, 70_001), (70_005, 70_011), (65_500, 66_100), (131_071, 131_073), (299_999, 300_000), (300_000, 300_001)] {
            let x: Vec<_> = k.treffer("1", a, e).iter().map(|b| (b.q0, b.ziel)).collect();
            let mut y: Vec<_> = k.treffer_alle("1", a, e).iter().map(|b| (b.q0, b.ziel)).collect();
            let mut x2 = x.clone();
            x2.sort();
            y.sort();
            assert_eq!(x2, y, "{a}..{e}");
        }
    }

    #[test]
    fn wiederholung_ueber_luecke() {
        // "3": Block 0..20, dann Lücke. Eine A-Insertion in einem A-Lauf, der bis
        // in die Lücke reicht, ist nicht sicher übertragbar.
        let mut s = vec![b'C'; 45];
        for x in s.iter_mut().take(24).skip(15) {
            *x = b'A';
        }
        assert_eq!(k().variante("3", 10, b"C", b"CA", &s), Lift::Ja("chr3".into(), 10, b"C".to_vec(), b"CA".to_vec()));
        assert_eq!(k().variante("3", 15, b"C", b"CA", &s), Lift::Grenze);
    }

    #[test]
    fn indel_links_ausgerichtet() {
        // GRCh37 "1": ...C ATATAT G... ; Deletion eines AT, rechts angegeben, wird links geschoben
        let mut s = vec![b'G'; 100];
        s[19] = b'C';
        s[20..26].copy_from_slice(b"ATATAT");
        // links ausgerichtet: pos 20 (C) CAT -> C; rechts angegeben: pos 24 (T) TAT -> T
        let l = k().variante("1", 20, b"CAT", b"C", &s);
        assert_eq!(l, Lift::Ja("chr1".into(), 1020, b"CAT".to_vec(), b"C".to_vec()));
        let r = k().variante("1", 24, b"TAT", b"T", &s);
        assert_eq!(r, l, "rechts angegebene Deletion muss gleich geschlüsselt werden");
    }

    #[test]
    fn indel_minus_strang() {
        // "2" auf Minus: GRCh37 0..50 -> GRCh38 349..399 (umgekehrt). Sequenz G...C ATAT G...
        let mut s = vec![b'G'; 50];
        s[9] = b'C';
        s[10..14].copy_from_slice(b"ATAT");
        // Deletion AT nach dem C (links ausgerichtet in GRCh37: pos 10 "CAT"->"C")
        let l = k().variante("2", 10, b"CAT", b"C", &s);
        // in GRCh37 nach rechts geschoben: gelöscht idx 12..14 "AT", Flanke idx 14 'G'
        // 37 [12,15) "ATG" -> 38 revkomp "CAT" an 0-basiert 500-1-(100+14)=385 -> 1-basiert 386
        assert_eq!(l, Lift::Ja("chr2".into(), 386, b"CAT".to_vec(), b"C".to_vec()));
    }
}
