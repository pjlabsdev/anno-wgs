//! Unabhängige Prüfung von HGVSc, HGVSp und Folge, ohne VEP als Maßstab.
//!
//! Die Variante wird am Genom in das gespleißte Transkript eingesetzt und das Ergebnis neu
//! übersetzt. Danach wird die Angabe von anno-wgs gelesen wie von einem fremden Programm: auf
//! das Referenztranskript oder Referenzprotein angewendet, muss sie genau dieselbe Sequenz
//! ergeben. Codontabelle, Koordinaten und Lesen der Namen sind hier eigens geschrieben und
//! benutzen nichts aus `csq` und `hgvs`.
//!
//! Benutzt von `anno-wgs-validate protein` und `tests/protein.rs`.

use crate::csq::{TxOut, Var};
use crate::tx::Tx;

const KERN: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const MITO: &[u8; 64] = b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG";
const NAMEN: [(&str, u8); 22] = [
    ("Ala", b'A'), ("Arg", b'R'), ("Asn", b'N'), ("Asp", b'D'), ("Cys", b'C'), ("Gln", b'Q'), ("Glu", b'E'), ("Gly", b'G'),
    ("His", b'H'), ("Ile", b'I'), ("Leu", b'L'), ("Lys", b'K'), ("Met", b'M'), ("Phe", b'F'), ("Pro", b'P'), ("Ser", b'S'),
    ("Thr", b'T'), ("Trp", b'W'), ("Tyr", b'Y'), ("Val", b'V'), ("Ter", b'*'), ("Sec", b'U'),
];

fn ziffer(b: u8) -> Option<usize> {
    b"TCAG".iter().position(|x| *x == b)
}

fn gegenstrang(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => *x }).collect()
}

fn gemeinsam(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

/// Dreibuchstaben-Folge in Einbuchstaben-Code.
fn eins(s: &str) -> Option<Vec<u8>> {
    s.as_bytes().chunks(3).map(|c| NAMEN.iter().find(|n| n.0.as_bytes() == c).map(|n| n.1)).collect()
}

/// Führende Zahl und Rest.
fn zahl(s: &str) -> Option<(usize, &str)> {
    let n = s.bytes().take_while(u8::is_ascii_digit).count();
    Some((s.get(..n)?.parse().ok()?, &s[n..]))
}

/// Aminosäure mit Stelle, etwa `Ser178`.
fn stelle(s: &str) -> Option<(u8, usize, &str)> {
    let a = eins(s.get(..3)?)?[0];
    let (p, rest) = zahl(&s[3..])?;
    (p > 0).then_some((a, p, rest))
}

/// Ergebnis einer Prüfung: `art` für die Zählung, `fehler` mit Erklärung, wenn falsch.
#[derive(Debug, PartialEq)]
pub struct Befund {
    pub art: &'static str,
    pub fehler: Option<String>,
}

pub struct Pruefer<'a> {
    tx: &'a Tx,
    /// Beginn und Ende des CDS mit Stoppcodon im gespleißten Transkript, ab 0, Ende ausschließlich.
    cs: usize,
    ce: usize,
    /// Ende des CDS in der Datenbank; ohne Stoppcodon, wenn es als unvollständig gilt.
    ce_db: usize,
    stopp: bool,
    sec: Vec<usize>,
    prot: Vec<u8>,
}

impl<'a> Pruefer<'a> {
    /// None: nicht kodierend, oder das CDS beginnt unvollständig (Leseraster nicht sicher).
    pub fn new(tx: &'a Tx) -> Option<Pruefer<'a>> {
        let (lo, hi) = tx.coding?;
        if tx.cds_start_nf || tx.start_phase > 0 || tx.protein_id.is_empty() {
            return None;
        }
        let ort = |g: i64| {
            let mut vor = 0;
            for &(s, e) in &tx.exons {
                if s <= g && g <= e {
                    return Some(vor + if tx.strand > 0 { g - s } else { e - g });
                }
                vor += e - s + 1;
            }
            None
        };
        let (a, b) = (ort(lo)?, ort(hi)?);
        let (cs, mut ce) = (a.min(b) as usize, a.max(b) as usize + 1);
        // GENCODE nennt für manche Transkripte weder ein Startcodon noch einen unvollständigen
        // Anfang (TTC28 ENST00000612946 beginnt mit GCC): Was dort der Start ist, bleibt offen.
        if tx.table != 2 && !tx.non_atg_start && tx.spliced.get(cs..cs + 3) != Some(b"ATG") {
            return None;
        }
        let mut p = Pruefer { tx, cs, ce, ce_db: ce, stopp: false, sec: tx.seleno.iter().map(|x| *x as usize - 1).collect(), prot: Vec::new() };
        let ende = |x: usize| tx.spliced.get(x - 3..x).is_some_and(|c| p.aa(c) == b'*');
        let ganz = (ce - cs) % 3 == 0;
        let mut stopp = ganz && ce >= cs + 3 && ende(ce);
        if ganz && !stopp && ende(ce + 3) {
            ce += 3;
            stopp = true;
        }
        (p.ce, p.stopp) = (ce, stopp);
        p.prot = p.uebersetze(&tx.spliced[cs..], &p.sec);
        (!p.prot.is_empty()).then_some(p)
    }

    fn aa(&self, c: &[u8]) -> u8 {
        let t = if self.tx.table == 2 { MITO } else { KERN };
        match (ziffer(c[0]), ziffer(c[1]), ziffer(c[2])) {
            (Some(a), Some(b), Some(c)) => t[16 * a + 4 * b + c],
            _ => b'X',
        }
    }

    /// Bis einschließlich zum ersten Stopp; das erste Codon ist der Start.
    fn uebersetze(&self, s: &[u8], sec: &[usize]) -> Vec<u8> {
        let mut o = Vec::new();
        for (i, c) in s.as_chunks::<3>().0.iter().enumerate() {
            let a = match self.aa(c) {
                b'*' if sec.contains(&i) => b'U',
                _ if i == 0 => b'M',
                a => a,
            };
            o.push(a);
            if a == b'*' {
                break;
            }
        }
        o
    }

    /// Variante in das Transkript einsetzen: Sequenz, Beginn der Änderung im Transkript.
    fn einsetzen(&self, v: &Var) -> Option<(Vec<u8>, usize)> {
        let tx = self.tx;
        let (von, bis) = if v.r.is_empty() { (v.start - 1, v.start) } else { (v.start, v.end) };
        let mut vor = 0;
        for &(s, e) in &tx.exons {
            // Eine Einfügung genau an der Spleißgrenze lässt sich keinem Exon sicher zuordnen.
            if s <= von && bis <= e {
                let o = (vor + if tx.strand > 0 { v.start - s } else { e - v.end }) as usize;
                let (r, a) = if tx.strand > 0 { (v.r.clone(), v.a.clone()) } else { (gegenstrang(&v.r), gegenstrang(&v.a)) };
                if tx.spliced.get(o..o + r.len()) != Some(&r[..]) {
                    return None;
                }
                return Some(([&tx.spliced[..o], &a, &tx.spliced[o + r.len()..]].concat(), o));
            }
            vor += e - s + 1;
        }
        None
    }

    /// Variante, die über ein Transkriptende reicht: Ein Name muss mit den Basen neben dem
    /// Transkript dieselbe Sequenz ergeben, und er darf nicht fehlen, wenn eine Deletion sich
    /// gleichwertig ins Transkript legen lässt. None: liegt nicht über einem Ende.
    pub fn pruefe_rand(&self, chrom: &[u8], v: &Var, o: &TxOut) -> Option<Befund> {
        let tx = self.tx;
        let (von, bis) = if v.r.is_empty() { (v.start - 1, v.start) } else { (v.start, v.end) };
        let (links, rechts) = (von < tx.start && bis >= tx.start, bis > tx.end && von <= tx.end);
        let (a, b) = (tx.exons.iter().map(|e| e.0).min()?, tx.exons.iter().map(|e| e.1).max()?);
        // Nur ein Ende, und auf der anderen Seite noch im selben Exon.
        let (e0, e1) = *tx.exons.iter().find(|e| if links { e.0 == a } else { e.1 == b })?;
        if links == rechts || (links && bis > e1) || (rechts && von < e0) {
            return None;
        }
        let rand = 300;
        let vor = chrom.get((tx.start - 1 - rand) as usize..tx.start as usize - 1)?;
        let nach = chrom.get(tx.end as usize..(tx.end + rand) as usize)?;
        let innen = if tx.strand > 0 { tx.spliced.clone() } else { gegenstrang(&tx.spliced) };
        let ganz = |m: &[u8]| [vor, m, nach].concat();
        let mut soll = ganz(&innen);
        let i = if links { rand + v.start - tx.start } else { soll.len() as i64 - rand - (tx.end - v.start + 1) };
        let (i, l) = (usize::try_from(i).ok()?, v.r.len());
        if soll.get(i..i + l)? != &v.r[..] {
            return None;
        }
        soll.splice(i..i + l, v.a.iter().copied());
        let gedreht = |m: Vec<u8>| if tx.strand > 0 { m } else { gegenstrang(&m) };
        let fehler = match o.hgvsc.as_ref().and_then(|h| h.split_once(':')) {
            Some((_, h)) => match self.lies_c(&h[2..])? {
                Some(m) if ganz(&gedreht(m.clone())) == soll => None,
                _ => Some("ergibt eine andere Sequenz".into()),
            },
            None => {
                // Nur im selben Exon: über eine Spleißstelle hinweg ist nichts gleichwertig.
                let el = (e1 - e0 + 1) as usize;
                let geht = v.a.is_empty() && el >= l && (if links { 0..=l.min(el - l) } else { innen.len() - el.min(2 * l)..=innen.len() - l })
                    .any(|p| ganz(&[&innen[..p], &innen[p + l..]].concat()) == soll);
                geht.then(|| "fehlt".into())
            }
        };
        Some(Befund { art: "HGVSc über ein Transkriptende", fehler })
    }

    /// Alle Prüfungen für eine Variante, die ganz in einem Exon liegt.
    pub fn pruefe(&self, v: &Var, o: &TxOut) -> Vec<Befund> {
        let Some((mt, os)) = self.einsetzen(v) else { return Vec::new() };
        let mut aus = Vec::new();
        let mut melde = |art, ok: bool, text: &dyn Fn() -> String| aus.push(Befund { art, fehler: (!ok).then(text) });
        let name = |x: &Option<String>| x.as_ref().and_then(|h| h.split_once(':')).map(|h| h.1[2..].replace("%3D", "="));
        if let Some(h) = name(&o.hgvsc) {
            if let Some(w) = self.lies_c(&h) {
                melde("HGVSc", w == Some(mt.clone()), &|| "ergibt eine andere Sequenz".into());
                if let Some(x) = self.weiter_hinten(&h) {
                    melde("HGVSc, 3'-Regel", !x, &|| "lässt sich weiter nach 3' schieben".into());
                }
            }
        }
        if o.hgvsc.is_none() {
            melde("HGVSc", false, &|| "fehlt".into());
        }
        let (cs, ce) = (self.cs, self.ce);
        let ref_cds = &self.tx.spliced[cs..];
        let (l, k) = (v.r.len(), v.a.len());
        // Ganz im UTR: keine Aussage über das Protein.
        if os + l <= cs || os >= ce {
            return aus;
        }
        let folgen = &o.consequences;
        let hat = |x: &str| folgen.contains(&x);
        let hp = name(&o.hgvsp);
        // Gleichwertig zu einer Änderung nur im 5'-UTR?
        // Mitochondrien: ATA, ATC, ATG und ATT beginnen alle mit Met.
        // Liegt die Änderung zum Teil im 5'-UTR, zählt, ob alles bis zum Startcodon gleich bleibt.
        let vor_gleich = mt.get(..cs) == self.tx.spliced.get(..cs);
        let start_da = vor_gleich && (mt.get(cs..cs + 3) == ref_cds.get(..3) || (self.tx.table == 2 && ref_cds.starts_with(b"AT") && mt[cs..].starts_with(b"AT") && mt.len() > cs + 2));
        let nur_utr = !start_da && os < cs + 3 && mt.len() >= ref_cds.len() && mt.ends_with(ref_cds);
        let start_da = nur_utr || start_da;
        if nur_utr || !start_da {
            let soll = if nur_utr { "Met1=" } else { "Met1?" };
            let andere = self.tx.table == 2 || self.tx.non_atg_start;
            if !(andere && start_da != hat("start_lost")) {
                melde("Folge am Start", hat("start_lost") != start_da, &|| format!("start_lost {}", if start_da { "zu viel" } else { "fehlt" }));
            }
            if l != 1 || k != 1 {
                if let Some(h) = hp.filter(|_| !andere) {
                    melde("HGVSp am Start", h == soll, &|| format!("erwartet {soll}"));
                }
            }
            return aus;
        }
        melde("Folge am Start", !hat("start_lost"), &|| "start_lost zu viel".into());
        if !self.sec.is_empty() && l != k {
            return aus;
        }
        let mp = self.uebersetze(&mt[cs..], &self.sec);
        let rp = &self.prot;
        if mp.contains(&b'X') || rp.contains(&b'X') {
            return aus;
        }
        if let Some(h) = &hp {
            if let Some(ok) = self.lies_p(h, &mp) {
                let n = gemeinsam(rp, &mp);
                let ab = |p: &[u8]| String::from_utf8_lossy(&p[n.min(p.len())..(n + 5).min(p.len())]).into_owned();
                let text = || format!("ab {}: {} wird {}, {} bis zum Ende", n + 1, ab(rp), ab(&mp), mp.len() - n);
                // Stopp mitten im Referenzprotein: Das Protein der Datenbank ist hier ein anderes.
                melde(if self.normal() { "HGVSp" } else { "HGVSp, CDS ohne einfachen Stopp" }, ok, &text);
            }
        }
        if !self.normal() || !self.sec.is_empty() {
            return aus;
        }
        let d = k as i64 - l as i64;
        let raster = d % 3 != 0;
        let (ml, rl) = (mp.len() as i64, rp.len() as i64);
        let stopp_beruehrt = os + l > ce - 3;
        let mut falsch = Vec::new();
        if mp == *rp {
            falsch.extend(["stop_gained", "stop_lost", "missense_variant"].into_iter().filter(|x| hat(x)).map(|x| format!("{x} zu viel, Protein gleich")));
        } else if !raster && !stopp_beruehrt {
            // Alle Aminosäuren da und nur der Stopp verschoben: Verlängerung, kein neuer Stopp.
            let soll = ml < rl + d / 3 && gemeinsam(rp, &mp) + 1 < rp.len();
            if soll != hat("stop_gained") {
                falsch.push(format!("stop_gained {}", if soll { "fehlt" } else { "zu viel" }));
            }
            if hat("synonymous_variant") {
                falsch.push("synonymous_variant, Protein geändert".into());
            }
        }
        if stopp_beruehrt && mp != *rp {
            // Neuer Stopp vor dem alten, sonst nichts verändert: stop_gained genügt.
            let nur_kuerzer = ml < rl && gemeinsam(rp, &mp) + 1 == mp.len();
            let weg = !nur_kuerzer && ((!raster && ml > rl.max(rl + d / 3)) || (raster && ml > rl) || mp.last() != Some(&b'*') || (!raster && k == 0 && ml > rl + d / 3));
            if weg && !hat("stop_lost") {
                falsch.push("stop_lost fehlt".into());
            }
            if weg && hat("stop_retained_variant") {
                falsch.push("stop_retained_variant zu viel".into());
            }
        }
        let nennt = |x: &&str| {
            x.starts_with("stop_") || x.starts_with("inframe_") || x.starts_with("splice_acc") || x.starts_with("splice_don")
                || matches!(*x, "frameshift_variant" | "missense_variant" | "protein_altering_variant" | "coding_sequence_variant" | "incomplete_terminal_codon_variant")
        };
        if mp != *rp && !folgen.iter().any(nennt) {
            falsch.push("keine Folge am Protein genannt".into());
        }
        melde("Folge am Protein", falsch.is_empty(), &|| falsch.join(", "));
        aus
    }

    /// Protein mit genau einem Stopp, am Ende des CDS.
    fn normal(&self) -> bool {
        self.stopp && self.prot.len() * 3 == self.ce - self.cs
    }

    /// HGVSc auf das Transkript anwenden. None: nicht prüfbar (Intron, Wiederholung).
    /// Some(None): in sich falsch.
    fn lies_c(&self, h: &str) -> Option<Option<Vec<u8>>> {
        let s = &self.tx.spliced;
        // Stelle in cDNA-Schreibweise -> Index ab 0, Rest.
        let ort = |h: &'_ str| -> Option<(i64, usize)> {
            let (vz, r) = match h.as_bytes().first()? {
                b'*' => (self.ce_db as i64 - 1, 1),
                b'-' => (self.cs as i64, 1),
                _ => (self.cs as i64 - 1, 0),
            };
            let (n, _) = zahl(&h[r..])?;
            let lang = r + h[r..].bytes().take_while(u8::is_ascii_digit).count();
            Some((if h.starts_with('-') { vz - n as i64 } else { vz + n as i64 }, lang))
        };
        let (i, n) = ort(h)?;
        let mut rest = &h[n..];
        if rest.starts_with(['+', '-']) {
            return None;
        }
        let mut j = i;
        if let Some(x) = rest.strip_prefix('_') {
            let (b, n) = ort(x)?;
            j = b;
            rest = &x[n..];
            if rest.starts_with(['+', '-']) {
                return None;
            }
        }
        if i < 0 || j < i || j as usize >= s.len() {
            return Some(None);
        }
        let (i, j) = (i as usize, j as usize);
        // Ein Bereich über zwei Exons meint am Genom auch das Intron dazwischen (PEG10: 2 Basen).
        let mut vor = 0;
        let exon = |k: usize, vor: &mut usize| self.tx.exons.iter().position(|e| { *vor += (e.1 - e.0 + 1) as usize; k < *vor });
        if exon(i, &mut vor) != exon(j, &mut { 0 }) && !rest.starts_with("ins") {
            return None;
        }
        let neu = |mitte: &[u8]| Some(Some([&s[..i], mitte, &s[j + 1..]].concat()));
        let stueck = &s[i..=j];
        match rest {
            "del" => neu(&[]),
            "dup" => neu(&[stueck, stueck].concat()),
            "inv" => neu(&gegenstrang(stueck)),
            "=" => neu(stueck),
            _ => {
                if let Some(x) = rest.strip_prefix("delins") {
                    return neu(x.as_bytes());
                }
                if let Some(x) = rest.strip_prefix("ins") {
                    return if j == i + 1 { neu(&[&s[i..=i], x.as_bytes(), &s[j..=j]].concat()) } else { Some(None) };
                }
                if let Some((a, b)) = rest.split_once('>') {
                    return if a.as_bytes() == stueck { neu(b.as_bytes()) } else { Some(None) };
                }
                // Wiederholungen (N[x]) sind nicht prüfbar.
                if rest.contains('[') { None } else { Some(None) }
            }
        }
    }

    /// Lässt sich eine Deletion, Verdopplung oder Einfügung im selben Exon noch um eine Base
    /// nach 3' schieben? None: andere Angabe.
    fn weiter_hinten(&self, h: &str) -> Option<bool> {
        let s = &self.tx.spliced;
        let zu = h.find(['d', 'i'])?;
        let (orte, rest) = h.split_at(zu);
        let index = |x: &str| -> Option<usize> {
            let n = x.trim_start_matches(['*', '-']).parse::<usize>().ok()?;
            Some(if x.starts_with('*') { self.ce_db - 1 + n } else if x.starts_with('-') { self.cs - n } else { self.cs + n - 1 })
        };
        let (a, b) = orte.split_once('_').unwrap_or((orte, orte));
        let (i, j) = (index(a)?, index(b)?);
        let mut vor = 0;
        let ende = self.tx.exons.iter().find_map(|e| { vor += (e.1 - e.0 + 1) as usize; (j < vor).then_some(vor) })?;
        match rest {
            "del" | "dup" => Some(j + 1 < ende && s[i] == s[j + 1]),
            // Rechts der Einfügestelle muss noch eine Base stehen, sonst gibt es dort keinen Nachbarn.
            _ => rest.strip_prefix("ins").map(|x| j + 1 < ende && s[j] == x.as_bytes()[0]),
        }
    }

    /// Ergibt der Proteinname das Protein `mp`? None: Name legt keines fest (`Met1?`).
    fn lies_p(&self, h: &str, mp: &[u8]) -> Option<bool> {
        let rp = &self.prot[..];
        if h == "Met1?" || h == "?" {
            return None;
        }
        let Some((a, p, mut rest)) = stelle(h) else { return Some(false) };
        let mut q = p;
        if rp.get(p - 1) != Some(&a) {
            return Some(false);
        }
        if let Some(x) = rest.strip_prefix('_') {
            let Some((b, y, r)) = stelle(x) else { return Some(false) };
            if y < p || rp.get(y - 1) != Some(&b) {
                return Some(false);
            }
            (q, rest) = (y, r);
        }
        let n = gemeinsam(rp, mp);
        if rest == "=" {
            return Some(mp == rp);
        }
        if rest == "fs" {
            return Some(n == p - 1 && mp.len() == n);
        }
        // Rasterverschiebung und Verlängerung: neue Aminosäure, dann Lage des neuen Stopps.
        for art in ["fsTer", "extTer"] {
            if let Some((aa, k)) = rest.split_once(art) {
                let neu = eins(aa).unwrap_or_default();
                let stopp = mp.last() == Some(&b'*');
                let lang = match k.parse::<usize>() {
                    Ok(k) => stopp && mp.len() == p - 1 + k,
                    _ => k == "?" && !stopp,
                };
                return Some(n == p - 1 && (art == "fsTer" || a == b'*') && lang && (neu.is_empty() && mp.len() == n || mp.get(n..n + 1) == Some(&neu)));
            }
        }
        let (weg, neu) = if rest == "del" {
            ((p, q), Vec::new())
        } else if rest == "dup" {
            ((q + 1, q), rp[p - 1..q].to_vec())
        } else if let Some(x) = rest.strip_prefix("delins") {
            ((p, q), eins(x)?)
        } else if let Some(x) = rest.strip_prefix("ins") {
            if q != p + 1 {
                return Some(false);
            }
            ((q, p), eins(x)?)
        } else {
            ((p, q), eins(rest).filter(|x| x.len() == 1 && p == q)?)
        };
        let mut w = [&rp[..weg.0 - 1], &neu, &rp[weg.1..]].concat();
        if let Some(i) = w.iter().position(|x| *x == b'*') {
            w.truncate(i + 1);
        }
        // Dazu so weit hinten wie möglich (3'-Regel) und ohne unveränderten Anfang.
        let hinten = match rest {
            "del" => n == p - 1,
            "dup" => n <= q,
            _ if rest.starts_with("ins") => n <= p,
            _ => n < p,
        };
        Some(w == mp && hinten)
    }
}

/// Kleiner Zufallsgenerator (xorshift64*), damit ein Lauf überall dieselben Varianten prüft.
pub struct Zufall(u64);

impl Zufall {
    pub fn new(saat: u64) -> Zufall {
        Zufall(saat.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    /// 0 bis n-1.
    pub fn bis(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        ((self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 33) % n as u64) as usize
    }

    fn aus<T: Copy>(&mut self, v: &[T]) -> T {
        v[self.bis(v.len())]
    }

    fn basen(&mut self, k: usize) -> Vec<u8> {
        (0..k).map(|_| self.aus(b"ACGT")).collect()
    }
}

/// Deletionen, Einfügungen und Ersetzungen rund um beide Enden eines Transkripts.
pub fn an_den_enden(seq: &[u8], t: &Tx) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
    let mut aus = Vec::new();
    for pos in (t.start - 9..=t.start + 3).chain(t.end - 9..=t.end + 1) {
        let i = pos as usize - 1;
        let r = vec![seq[i]];
        for k in [1, 2, 3, 5, 8, 13] {
            aus.push((pos, seq[i..=i + k].to_vec(), r.clone()));
            aus.push((pos, r.clone(), seq[i..=i + k].to_vec()));
        }
        aus.push((pos, r.clone(), [&r[..], b"CAG"].concat()));
        aus.push((pos, seq[i..i + 3].to_vec(), gegenstrang(&seq[i..i + 3])));
    }
    aus.retain(|x| x.1 != x.2 && !x.1.contains(&b'N') && !x.2.contains(&b'N'));
    aus
}

/// Simulierte Varianten in und an den CDS-Exons: 20 % SNV, 35 % Deletionen, 15 % zufällige
/// Einfügungen, 20 % Verdopplungen, 10 % MNV und Delins. Als VCF-Angaben (POS, REF, ALT),
/// sortiert und ohne Doppelte.
pub fn simuliere(seq: &[u8], txs: &[Tx], n: usize, saat: u64) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
    let mut iv: Vec<(i64, i64)> = Vec::new();
    for t in txs {
        if let Some((lo, hi)) = t.coding {
            iv.extend(t.exons.iter().map(|e| (e.0.max(lo), e.1.min(hi))).filter(|e| e.0 <= e.1));
        }
    }
    iv.sort();
    iv.dedup();
    // Lange Exons nicht über 2.000 Basen hinaus bevorzugen.
    let summe: Vec<usize> = iv.iter().scan(0, |a, e| { *a += (e.1 - e.0 + 1).min(2000) as usize; Some(*a) }).collect();
    let mut z = Zufall::new(saat);
    let mut aus = std::collections::BTreeSet::new();
    let ziel = n.min(summe.last().map_or(0, |x| x * 10));
    while aus.len() < ziel {
        let w = z.bis(summe[summe.len() - 1]);
        let (a, b) = iv[summe.partition_point(|x| *x <= w)];
        let p = a - 3 + z.bis((b - a + 7) as usize) as i64;
        let (art, i) = (z.bis(100), p as usize - 1);
        let (r, al) = match art {
            0..20 => (vec![seq[i]], z.basen(1)),
            20..55 => {
                let k = z.aus(&[1, 1, 1, 2, 3, 3, 4, 6, 6, 9, 12, 15]);
                (seq[i..=i + k].to_vec(), vec![seq[i]])
            }
            55..70 => {
                let k = z.aus(&[1, 1, 2, 3, 3, 6, 9]);
                (vec![seq[i]], [vec![seq[i]], z.basen(k)].concat())
            }
            70..90 => {
                let k = z.aus(&[1, 1, 2, 3, 3, 6, 9, 12]);
                (vec![seq[i]], seq[i..=i + k].to_vec())
            }
            _ => {
                let (k, m) = (2 + z.bis(4), 2 + z.bis(5));
                (seq[i..i + k].to_vec(), z.basen(m))
            }
        };
        if r == al || r.contains(&b'N') || al.contains(&b'N') || (art >= 90 && (r[0] == al[0] || r.last() == al.last())) {
            continue;
        }
        aus.insert((p, r, al));
    }
    aus.into_iter().collect()
}
