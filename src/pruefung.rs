//! Unabhängige Prüfung von HGVSc, HGVSp und Folge, ohne VEP als Maßstab.
//!
//! Die Variante wird am Genom in das gespleißte Transkript eingesetzt und das Ergebnis neu
//! übersetzt. Danach wird die Angabe von anno-wgs gelesen wie von einem fremden Programm: auf
//! das Referenztranskript oder Referenzprotein angewendet, muss sie genau dieselbe Sequenz
//! ergeben. Codontabelle, Koordinaten und Lesen der Namen sind hier eigens geschrieben und
//! benutzen nichts aus `csq` und `hgvs`.
//!
//! Benutzt von `anno-wgs-validate protein` und `tests/protein.rs`.

use crate::csq::{Regeln, TxOut, Var};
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

pub(crate) fn gegenstrang(s: &[u8]) -> Vec<u8> {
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
                b'*' if sec.contains(&i) && (*c == *b"TGA" || self.tx.table == 2) => b'U',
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

    /// Variante, die über ein Transkriptende oder eine Exongrenze reicht: Start- und Stoppcodon sind
    /// verloren, wenn jede gleichwertige Lage sie verändert. Liegt eine der Lagen ganz in einem Exon,
    /// entscheidet dort das Protein.
    pub fn pruefe_codons(&self, chrom: &[u8], v: &Var, o: &TxOut) -> Vec<Befund> {
        let tx = self.tx;
        let innen = |v: &Var| tx.exons.iter().any(|e| e.0 <= v.start && v.end <= e.1);
        if v.r.is_empty() || v.end < tx.start || v.start > tx.end || innen(v) {
            return Vec::new();
        }
        // Bei gleicher Länge zählen die Basen einzeln, sonst ist jedes berührte Codon verändert.
        let codon = |von: usize, v: &Var| -> Option<Vec<u8>> {
            (von..von + 3).map(|i| {
                let mut vor = 0;
                let &(s, e) = tx.exons.iter().find(|&&(s, e)| { vor += (e - s + 1) as usize; i < vor })?;
                let k = (vor - 1 - i) as i64;
                let g = if tx.strand > 0 { e - k } else { s + k };
                if g < v.start || g > v.end {
                    return Some(tx.spliced[i]);
                }
                let b = v.a.get((g - v.start) as usize).filter(|_| v.a.len() == v.r.len())?;
                Some(if tx.strand > 0 { *b } else { gegenstrang(&[*b])[0] })
            }).collect()
        };
        let mut lagen = vec![v.clone()];
        if v.a.is_empty() {
            for d in [1, -1] {
                let mut w = v.clone();
                loop {
                    let (raus, rein) = if d > 0 { (w.start, w.end + 1) } else { (w.end, w.start - 1) };
                    if chrom.get(raus as usize - 1) != chrom.get(rein as usize - 1) {
                        break;
                    }
                    (w.start, w.end) = (w.start + d, w.end + d);
                    lagen.push(w.clone());
                }
            }
        }
        // Nimmt eine der Lagen das ganze Transkript mit, ist transcript_ablation die Folge.
        if lagen.iter().any(|w| w.start <= tx.start && w.end >= tx.end) {
            return Vec::new();
        }
        if let Some(w) = lagen.iter().find(|w| innen(w)) {
            return self.pruefe(w, o);
        }
        let start_weg = lagen.iter().all(|w| codon(self.cs, w).is_none_or(|c| c != tx.spliced[self.cs..self.cs + 3] && !(tx.table == 2 && c.starts_with(b"AT") && tx.spliced[self.cs..].starts_with(b"AT"))));
        let stopp_weg = self.stopp && lagen.iter().all(|w| codon(self.ce - 3, w).is_none_or(|c| self.aa(&c) != b'*'));
        let hat = |x: &str| o.consequences.contains(&x);
        let mut falsch = Vec::new();
        if start_weg != hat("start_lost") || (start_weg && hat("start_retained_variant")) {
            falsch.push(format!("Start {}", if start_weg { "verloren" } else { "erhalten" }));
        }
        if stopp_weg != hat("stop_lost") || (stopp_weg && hat("stop_retained_variant")) {
            falsch.push(format!("Stopp {}", if stopp_weg { "verloren" } else { "erhalten" }));
        }
        vec![Befund { art: "Start und Stopp über eine Exongrenze", fehler: (!falsch.is_empty()).then(|| falsch.join(", ")) }]
    }

    /// Ein Transkript ohne Stoppcodon kann weder einen Stopp verlieren noch behalten. Ausgenommen
    /// sind CDS der Mitochondrien, deren Stopp erst der Poly-A-Schwanz ergänzt. Steht auf der
    /// Referenz ein Stopp mitten im CDS und trifft ihn die Variante, muss eine SNV `stop_lost` heißen,
    /// wenn er danach fehlt.
    pub fn pruefe_ohne_stopp(&self, v: &Var, o: &TxOut) -> Option<Befund> {
        let offen = !self.stopp && !(self.tx.table == 2 && !(self.ce - self.cs).is_multiple_of(3));
        if self.stopp_mitten() && offen {
            let (mt, os) = self.einsetzen(v).filter(|x| x.1 >= self.cs && x.1 < self.ce && v.r.len() == 1 && v.a.len() == 1)?;
            let c = self.cs + (os - self.cs) / 3 * 3;
            let (vor, nach) = (self.aa(self.tx.spliced.get(c..c + 3)?), self.aa(mt.get(c..c + 3)?));
            let soll = if vor != b'*' { None } else if nach == b'*' { Some("stop_retained_variant") } else { Some("stop_lost") };
            let ist = o.consequences.iter().find(|x| matches!(**x, "stop_lost" | "stop_retained_variant")).copied();
            return Some(Befund { art: "Stopp mitten im CDS, SNV", fehler: (soll != ist).then(|| format!("{ist:?} statt {soll:?}")) });
        }
        let nennt = o.consequences.iter().find(|x| matches!(**x, "stop_lost" | "stop_retained_variant"));
        offen.then(|| Befund { art: "Folge ohne Stoppcodon", fehler: nennt.map(|x| format!("{x}, aber kein Stoppcodon")) })
    }

    /// Das Protein der Referenz endet vor dem Ende des CDS. Ein Stopp, der erst mit den Basen hinter
    /// einem unvollständigen CDS entsteht (SRSF5 c.415), zählt nicht.
    fn stopp_mitten(&self) -> bool {
        self.prot.last() == Some(&b'*') && self.cs + self.prot.len() * 3 <= self.ce
    }

    /// Alle SNVs an einem Stopp mitten im CDS der Referenz.
    pub fn am_mittleren_stopp(&self) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
        let mut aus = Vec::new();
        if self.stopp || !self.stopp_mitten() {
            return aus;
        }
        let ende = self.cs + self.prot.len() * 3;
        for i in ende - 3..ende {
            let mut vor = 0;
            let Some(&(s, e)) = self.tx.exons.iter().find(|&&(s, e)| { vor += (e - s + 1) as usize; i < vor }) else { continue };
            let k = (vor - 1 - i) as i64;
            let (pos, plus) = if self.tx.strand > 0 { (e - k, true) } else { (s + k, false) };
            let dreh = |b: u8| if plus { b } else { gegenstrang(&[b])[0] };
            let r = self.tx.spliced[i];
            aus.extend(b"ACGT".iter().filter(|b| **b != r).map(|b| (pos, vec![dreh(r)], vec![dreh(*b)])));
        }
        aus
    }

    /// `inframe` und `frameshift` richten sich nach der Zahl der Basen, die im CDS dazukommen oder
    /// fehlen. Gilt für Varianten, die ganz im CDS eines Exons liegen. Eine Deletion mit
    /// `protein_altering_variant` ohne neuen Stopp ersetzt das Stoppcodon an seinem Platz.
    pub fn pruefe_raster(&self, v: &Var, o: &TxOut) -> Option<Befund> {
        let c = self.tx.coding?;
        let innen = v.start > c.0 && v.end < c.1 && self.tx.exons.iter().any(|e| e.0 < v.start && v.end < e.1);
        if !innen || v.r.len() == v.a.len() {
            return None;
        }
        let raster = !v.r.len().abs_diff(v.a.len()).is_multiple_of(3);
        let hat = |x: &str| o.consequences.contains(&x);
        let falsch = o.consequences.iter().find(|x| if raster { x.starts_with("inframe_") || (**x == "protein_altering_variant" && hat("stop_gained")) } else { **x == "frameshift_variant" });
        Some(Befund { art: "Folge und Länge", fehler: falsch.map(|x| format!("{x} passt nicht zur Länge")) })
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
        // In einer Wiederholung an der Spleißstelle nennt HGVS die Lage im Intron. Dann richtet sich
        // auch die Folge danach, und das Exon mit eingesetzter Variante ist nicht das Ergebnis.
        let im_intron = o.hgvsc.as_ref().is_some_and(|h| h.as_bytes().windows(2).any(|w| w[0].is_ascii_digit() && matches!(w[1], b'+' | b'-')));
        if im_intron && o.hgvsp.is_none() && o.consequences.iter().any(|x| matches!(*x, "intron_variant" | "splice_donor_variant" | "splice_acceptor_variant" | "splice_donor_region_variant" | "splice_region_variant")) {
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
        // Löscht auch die Lage am weitesten 3' das Startcodon und setzt erst das nächste Exon wieder ein
        // ATG dahin (c.-1_3del am Exonende), gilt der Start am Genom als verloren.
        let ueber_start = |h: &str| h.starts_with('-') && h.contains("del") && h.split_once('_').is_some_and(|x| x.1.starts_with(|c: char| c.is_ascii_digit()));
        if start_da && hat("start_lost") && name(&o.hgvsc).is_some_and(|h| ueber_start(&h)) {
            return aus;
        }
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
            // Gleiches Protein, vollständig bekannt: dann ist auch nichts eingefügt oder verschoben.
            if self.normal() {
                falsch.extend(folgen.iter().filter(|x| x.starts_with("inframe_") || matches!(**x, "frameshift_variant" | "protein_altering_variant" | "coding_sequence_variant")).map(|x| format!("{x} zu viel, Protein gleich")));
            }
        } else if raster && !stopp_beruehrt && self.normal() {
            falsch.extend(folgen.iter().filter(|x| x.starts_with("inframe_") || matches!(**x, "stop_retained_variant" | "synonymous_variant")).map(|x| format!("{x} zu viel, Raster verschoben")));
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

    /// Passt ein fremder Proteinname (ohne `p.`) zur Variante? None: nicht prüfbar.
    pub fn passt_p(&self, v: &Var, h: &str) -> Option<bool> {
        let (mt, os) = self.einsetzen(v)?;
        if os < self.cs + 3 || os >= self.ce || !self.normal() || (!self.sec.is_empty() && v.r.len() != v.a.len()) {
            return None;
        }
        self.lies_p(h, &self.uebersetze(&mt[self.cs..], &self.sec))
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

/// Eine Änderung am Plusstrang: Basen `von` bis `bis` (ab 1, bei einer Einfügung `bis = von - 1`)
/// werden durch `neu` ersetzt.
#[derive(Debug, PartialEq, Clone)]
pub struct Aenderung {
    pub von: i64,
    pub bis: i64,
    pub neu: Vec<u8>,
}

impl Aenderung {
    /// Ohne gemeinsamen Anfang und gemeinsames Ende. None: ändert nichts.
    pub fn knapp(&self, chrom: &[u8]) -> Option<Aenderung> {
        let alt = chrom.get(self.von as usize - 1..self.bis as usize)?;
        let n = gemeinsam(alt, &self.neu);
        let (a, b) = (&alt[n..], &self.neu[n..]);
        let m = a.iter().rev().zip(b.iter().rev()).take_while(|(x, y)| x == y).count();
        let k = Aenderung { von: self.von + n as i64, bis: self.bis - m as i64, neu: b[..b.len() - m].to_vec() };
        (k.bis >= k.von || !k.neu.is_empty()).then_some(k)
    }

    /// Dieselbe Sequenz? Verglichen wird im Bereich, den beide zusammen berühren.
    pub fn gleich(&self, andere: &Aenderung, chrom: &[u8]) -> bool {
        let (lo, hi) = (self.von.min(andere.von), self.bis.max(andere.bis).max(self.von.max(andere.von) - 1));
        let ganz = |x: &Aenderung| Some([chrom.get(lo as usize - 1..x.von as usize - 1)?, &x.neu, chrom.get(x.bis as usize..hi as usize)?].concat());
        ganz(self).is_some_and(|x| ganz(andere) == Some(x))
    }
}

/// Der Teil eines Namens hinter der Stelle: `del`, `dup`, `inv`, `insAC`, `delinsAC`, `A>C`, `AC[3]`,
/// auf dem Strang des Namens. `lies(i)` gibt die Base `i` Schritte hinter der ersten genannten.
/// Ergebnis: ersetzte Länge und neue Basen, bei `ins` hinter der ersten Base.
fn lies_art(rest: &str, l: usize, lies: &dyn Fn(usize) -> Option<u8>) -> Option<(usize, usize, Vec<u8>)> {
    let stueck: Vec<u8> = (0..l).map(lies).collect::<Option<_>>()?;
    let basen = |x: &str| (!x.is_empty() && x.bytes().all(|b| b"ACGT".contains(&b))).then(|| x.as_bytes().to_vec());
    match rest {
        "del" => Some((0, l, Vec::new())),
        "dup" => Some((0, l, [&stueck[..], &stueck].concat())),
        "inv" => Some((0, l, gegenstrang(&stueck))),
        _ => {
            if let Some(x) = rest.strip_prefix("delins") {
                return Some((0, l, basen(x)?));
            }
            if let Some(x) = rest.strip_prefix("ins") {
                return if l == 2 { Some((1, 0, basen(x)?)) } else { None };
            }
            if let Some((a, b)) = rest.split_once('>') {
                return if l == 1 && a.as_bytes() == stueck { Some((0, 1, basen(b)?)) } else { None };
            }
            // Wiederholung: alle Kopien ab der genannten Stelle, danach n Kopien. Die Einheit
            // steht da (`AC[3]`) oder ist der genannte Bereich (`[3]`).
            let (u, n) = rest.strip_suffix(']')?.split_once('[')?;
            let u = if u.is_empty() { stueck } else { basen(u)? };
            let mut k = 0;
            while (0..u.len()).all(|i| lies(k * u.len() + i) == Some(u[i])) {
                k += 1;
            }
            if k == 0 { None } else { Some((0, k * u.len(), u.repeat(n.parse().ok()?))) }
        }
    }
}

/// Genomischer Name (hinter `g.` oder `m.`) als Änderung am Plusstrang.
pub fn lies_g(chrom: &[u8], h: &str) -> Option<Aenderung> {
    let (a, mut rest) = zahl(h)?;
    let mut b = a;
    if let Some(x) = rest.strip_prefix('_') {
        (b, rest) = zahl(x)?;
    }
    if a == 0 || b < a {
        return None;
    }
    let (v, l, neu) = lies_art(rest, b - a + 1, &|i| chrom.get(a - 1 + i).copied())?;
    let von = (a + v) as i64;
    Some(Aenderung { von, bis: von + l as i64 - 1, neu })
}

/// Lage in einem Transkript, aus Exons und CDS neu berechnet, ohne `tx::map_range` und `hgvs`.
pub struct Lage<'a> {
    tx: &'a Tx,
    /// Je Exon in Leserichtung: erste und letzte Base am Genom, Basen davor im Transkript.
    exons: Vec<(i64, i64, i64)>,
    /// CDS im Transkript, ab 1, mit Stoppcodon wie in der Datenbank.
    cds: Option<(i64, i64)>,
}

impl<'a> Lage<'a> {
    pub fn new(tx: &'a Tx) -> Lage<'a> {
        let mut e = tx.exons.clone();
        e.sort();
        if tx.strand < 0 {
            e.reverse();
        }
        let mut vor = 0;
        let exons: Vec<_> = e.iter().map(|&(s, e)| {
            let x = if tx.strand > 0 { (s, e, vor) } else { (e, s, vor) };
            vor += e - s + 1;
            x
        }).collect();
        let mut l = Lage { tx, exons, cds: None };
        l.cds = tx.coding.and_then(|(a, b)| {
            let (a, b) = (l.im_exon(a)?, l.im_exon(b)?);
            Some((a.min(b), a.max(b)))
        });
        l
    }

    fn im_exon(&self, g: i64) -> Option<i64> {
        let s = self.tx.strand as i64;
        self.exons.iter().find(|e| (g - e.0) * s >= 0 && (e.1 - g) * s >= 0).map(|e| e.2 + (g - e.0) * s + 1)
    }

    /// Stelle `12`, `-5`, `*7`, `12+3`, `*7-2` am Genom. None: gibt es so nicht, etwa weil 12
    /// nicht am Exonrand liegt oder das andere Exon näher ist.
    fn stelle(&self, h: &str) -> Option<(i64, usize)> {
        let (vz, r) = match h.as_bytes().first()? {
            b'*' => (self.cds?.1, 1),
            b'-' => (self.cds?.0, 1),
            // Fehlt der Anfang des ersten Codons, zählen die fehlenden Basen mit, wie in der
            // Nummer der Aminosäuren: c.223 bis c.225 ist immer p.75.
            _ => (self.cds.map_or(0, |c| c.0 - 1 - self.tx.start_phase.max(0)), 0),
        };
        let (n, rest) = zahl(&h[r..])?;
        let n = n as i64;
        if r == 0 && self.cds.is_some() && n <= self.tx.start_phase {
            return None;
        }
        let c = if h.starts_with('-') { vz - n } else { vz + n };
        if n == 0 || c < 1 || (r == 0 && self.cds.is_some_and(|x| c > x.1)) {
            return None;
        }
        let i = self.exons.iter().rposition(|e| e.2 < c)?;
        let (s, (e0, e1, vor)) = (self.tx.strand as i64, self.exons[i]);
        let g = e0 + s * (c - vor - 1);
        if (e1 - g) * s < 0 {
            return None;
        }
        let Some(plus) = rest.bytes().next().filter(|b| b"+-".contains(b)).map(|b| b == b'+') else {
            return Some((g, h.len() - rest.len()));
        };
        let (k, ende) = zahl(&rest[1..])?;
        let k = k as i64;
        let (rand, intron) = if plus { (e1, (self.exons.get(i + 1)?.0 - e1) * s - 1) } else { (e0, (e0 - self.exons.get(i.checked_sub(1)?)?.1) * s - 1) };
        // Bei ungerader Länge gehört die mittlere Base zum Exon davor (`+`).
        if g != rand || k < 1 || k > (intron + i64::from(plus)) / 2 {
            return None;
        }
        Some((if plus { g + s * k } else { g - s * k }, h.len() - ende.len()))
    }

    /// Name hinter `c.` oder `n.` als Änderung am Plusstrang.
    pub fn lies(&self, chrom: &[u8], h: &str) -> Option<Aenderung> {
        let s = self.tx.strand as i64;
        let (a, n) = self.stelle(h)?;
        let (mut b, mut rest) = (a, &h[n..]);
        if let Some(x) = rest.strip_prefix('_') {
            let (y, n) = self.stelle(x)?;
            (b, rest) = (y, &x[n..]);
        }
        let l = (b - a) * s + 1;
        if l < 1 {
            return None;
        }
        let base = |i: usize| chrom.get((a + s * i as i64 - 1) as usize).map(|b| if s > 0 { *b } else { gegenstrang(&[*b])[0] });
        let (v, l, neu) = lies_art(rest, l as usize, &base)?;
        let (v, l) = (a + s * v as i64, l as i64);
        Some(if s > 0 { Aenderung { von: v, bis: v + l - 1, neu } } else { Aenderung { von: v - l + 1, bis: v, neu: gegenstrang(&neu) } })
    }

    /// Lage in Leserichtung: Exon oder Intron (ab 0), dort die wievielte Base vom Anfang und vom Ende.
    fn abschnitt(&self, g: i64) -> Option<(bool, usize, i64, i64)> {
        let s = self.tx.strand as i64;
        for (i, e) in self.exons.iter().enumerate() {
            if (g - e.0) * s < 0 {
                let vor = self.exons.get(i.checked_sub(1)?)?.1;
                return Some((false, i - 1, (g - vor) * s, (e.0 - g) * s));
            }
            if (e.1 - g) * s >= 0 {
                return Some((true, i, (g - e.0) * s + 1, (e.1 - g) * s + 1));
            }
        }
        None
    }

    /// Lagefolgen, Nummern und Positionen einer Ersetzung oder Deletion, dazu bei einer SNV Codon,
    /// Aminosäure und Folge am Protein. Alles aus Exons, CDS und Codontabelle neu bestimmt.
    pub fn pruefe_lage(&self, v: &Var, o: &TxOut) -> Vec<Befund> {
        let tx = self.tx;
        let mut aus = Vec::new();
        if v.end < tx.start - 5000 || v.start > tx.end + 5000 {
            return aus;
        }
        if v.r.is_empty() {
            return self.pruefe_einfuegung(v, o);
        }
        let mut melde = |art, soll: String, ist: String| aus.push(Befund { art, fehler: (soll != ist).then(|| format!("erwartet {soll}, ist {ist}")) });
        let folgen = &o.consequences;
        if v.end < tx.start || v.start > tx.end {
            let d = if v.end < tx.start { tx.start - v.end } else { v.start - tx.end };
            let vor = (v.end < tx.start) == (tx.strand > 0);
            melde("Folge neben dem Gen", format!("{} {d}", if vor { "upstream_gene_variant" } else { "downstream_gene_variant" }), format!("{} {}", folgen.join("&"), o.distance.unwrap_or(-1)));
            return aus;
        }
        if v.start < tx.start || v.end > tx.end {
            return aus;
        }
        let orte: Vec<_> = (v.start..=v.end).filter_map(|g| Some((g, self.abschnitt(g)?))).collect();
        // Introns bis 12 Basen gelten in Ensembl als Leserasterkorrektur, nicht als Intron.
        if self.exons.windows(2).any(|w| ((w[1].0 - w[0].1).abs() - 1) <= 12) {
            return aus;
        }
        // Bei gleich langen Allelen zählen nur die Basen, die sich ändern.
        let anders: Vec<_> = orte.iter().filter(|(g, _)| v.r.len() != v.a.len() || { let i = (g - v.start) as usize; v.r[i] != v.a[i] }).collect();
        let gibt = |f: &dyn Fn(bool, i64, i64) -> bool| anders.iter().any(|(_, x)| f(x.0, x.2, x.3));
        // Spleißstellen: Regeln der Sequence Ontology, d vom Anfang und a vom Ende des Introns. Von
        // Ober- und Unterbegriff steht nur der genauere da, und der Polypyrimidintrakt nur, wenn
        // die Variante kein Exon berührt.
        let (mut donor, mut acceptor) = (gibt(&|e, d, _| !e && d <= 2), gibt(&|e, _, a| !e && a <= 2));
        // Fehlt ein ganzes Exon, dürfen auch seine Spleißstellen als verloren gelten.
        if v.a.is_empty() && v.r.len() > 1 {
            for (i, _) in self.exons.iter().enumerate().filter(|(_, x)| v.start <= x.0.min(x.1) && v.end >= x.0.max(x.1)) {
                acceptor |= i > 0 && o.consequences.contains(&"splice_acceptor_variant");
                donor |= i + 1 < self.exons.len() && o.consequences.contains(&"splice_donor_variant");
            }
        }
        let fuenfte = gibt(&|e, d, _| !e && d == 5);
        let region = !fuenfte && gibt(&|e, d, _| !e && (3..=6).contains(&d));
        let letztes = self.exons.len() - 1;
        let spleiss: [(&str, bool); 6] = [
            ("splice_donor_variant", donor),
            ("splice_acceptor_variant", acceptor),
            ("splice_donor_5th_base_variant", fuenfte),
            ("splice_donor_region_variant", region),
            ("splice_polypyrimidine_tract_variant", gibt(&|e, _, a| !e && (3..=17).contains(&a)) && orte.iter().all(|x| !x.1.0)),
            ("splice_region_variant", !(donor || acceptor || fuenfte || region)
                && anders.iter().any(|(_, (e, i, d, a))| if *e { (*d <= 3 && *i > 0) || (*a <= 3 && *i < letztes) } else { (3..=8).contains(d) || (3..=8).contains(a) })),
        ];
        let text = |l: &mut dyn Iterator<Item = &str>| { let mut l: Vec<&str> = l.collect(); l.sort(); l.join("&") };
        melde("Spleißfolge",
            text(&mut spleiss.iter().filter(|x| x.1).map(|x| x.0)),
            text(&mut folgen.iter().copied().filter(|x| x.starts_with("splice_"))));
        let kodiert = self.cds.is_some();
        let c_ort = |g: i64| self.im_exon(g).zip(self.cds).map(|(p, (a, b))| if p < a { -1 } else if p > b { 1 } else { 0 });
        let im = |k: i64| orte.iter().any(|(g, _)| c_ort(*g) == Some(k));
        // Bleiben Start oder Stopp gleich, nennt anno-wgs zusätzlich den UTR, in dem die Änderung
        // gleichwertig liegt; ob das stimmt, prüft `Pruefer` am Protein.
        let erhalten = folgen.iter().any(|x| matches!(*x, "start_retained_variant" | "stop_retained_variant"));
        let gebiet = [
            ("5_prime_UTR_variant", kodiert && im(-1)),
            ("3_prime_UTR_variant", kodiert && im(1)),
            ("intron_variant", gibt(&|e, d, a| !e && d > 2 && a > 2)),
        ];
        melde("Folge in UTR und Intron",
            text(&mut gebiet.iter().filter(|x| x.1).map(|x| x.0)),
            text(&mut folgen.iter().copied().filter(|x| gebiet.iter().any(|y| y.0 == *x && (y.1 || !erhalten || y.0 == "intron_variant")))));
        // Nummern der berührten Exons und Introns.
        let nummern = |ex: bool, n: usize| {
            let l: Vec<usize> = orte.iter().filter(|(_, x)| x.0 == ex).map(|(_, x)| x.1 + 1).collect();
            match (l.iter().min(), l.iter().max()) {
                (Some(a), Some(b)) if a == b => format!("{a}/{n}"),
                (Some(a), Some(b)) => format!("{a}-{b}/{n}"),
                _ => String::new(),
            }
        };
        melde("EXON", nummern(true, self.exons.len()), o.exon.clone().unwrap_or_default());
        melde("INTRON", nummern(false, self.exons.len() - 1), o.intron.clone().unwrap_or_default());
        // Positionen; ein Ende im Intron ist ein Fragezeichen.
        let (g5, g3) = if tx.strand > 0 { (v.start, v.end) } else { (v.end, v.start) };
        let spanne = |a: Option<i64>, b: Option<i64>| match (a, b) {
            (None, None) => String::new(),
            (Some(a), Some(b)) if a == b => a.to_string(),
            (a, b) => format!("{}-{}", a.map_or("?".into(), |x| x.to_string()), b.map_or("?".into(), |x| x.to_string())),
        };
        let (a, b) = (self.im_exon(g5), self.im_exon(g3));
        if a.is_some() || b.is_some() {
            melde("cDNA_position", spanne(a, b), o.cdna_pos.clone().unwrap_or_default());
        }
        let Some((c0, c1)) = self.cds else { return aus };
        let ph = tx.start_phase.max(0);
        let im_cds = |p: Option<i64>| p.filter(|p| (c0..=c1).contains(p)).map(|p| p - c0 + 1 + ph);
        let (a, b) = (im_cds(a), im_cds(b));
        if a.is_some() || b.is_some() {
            melde("CDS_position", spanne(a, b), o.cds_pos.clone().unwrap_or_default());
            let p = |x: Option<i64>| x.map(|x| (x + 2) / 3);
            melde("Protein_position", spanne(p(a), p(b)), o.prot_pos.clone().unwrap_or_default());
        }
        let Some(c) = a.filter(|_| v.r.len() == 1 && v.a.len() == 1) else { return aus };
        // SNV im CDS: Codon aus der gespleißten Sequenz, fehlende Basen am Anfang als N.
        let i = ((c - 1) / 3) as usize;
        let cds = [&b"NN"[..ph as usize], &tx.spliced[c0 as usize - 1..c1 as usize]].concat();
        let (k, stelle) = (&cds[3 * i..cds.len().min(3 * i + 3)], ((c - 1) % 3) as usize);
        let neu = if tx.strand > 0 { v.a[0] } else { gegenstrang(&v.a)[0] };
        let mut m = k.to_vec();
        m[stelle] = neu;
        let gross = |k: &[u8]| -> String { k.iter().enumerate().map(|(j, b)| if j == stelle { *b as char } else { b.to_ascii_lowercase() as char }).collect() };
        melde("Codons", format!("{}/{}", gross(k), gross(&m)), o.codons.clone().unwrap_or_default());
        if k.len() < 3 || k.contains(&b'N') {
            return aus;
        }
        let tafel = if tx.table == 2 { MITO } else { KERN };
        let anfang = i == 0 && !tx.cds_start_nf;
        let aa = |c: &[u8]| {
            let z = |j: usize| ziffer(c[j]).unwrap_or(0);
            tafel[16 * z(0) + 4 * z(1) + z(2)]
        };
        let met = |c: &[u8]| anfang && tx.table == 2 && c.starts_with(b"AT");
        let mut ra = if met(k) || (anfang && tx.non_atg_start) { b'M' } else { aa(k) };
        let ma = if met(&m) { b'M' } else { aa(&m) };
        if tx.seleno.contains(&(i as i64 + 1)) {
            ra = b'U';
        }
        let soll = if ra == ma { (ra as char).to_string() } else { format!("{}/{}", ra as char, ma as char) };
        melde("Amino_acids", soll, o.amino_acids.clone().unwrap_or_default());
        if tx.non_atg_start && anfang || tx.seleno.contains(&(i as i64 + 1)) {
            return aus;
        }
        let soll = match (ra, ma) {
            (b'*', b'*') => "stop_retained_variant",
            (b'*', _) => "stop_lost",
            (_, b'*') if !(anfang && ra == b'M') => "stop_gained",
            // Mitochondrien: AGA und AGG sind Stopp, das Startcodon kann also beides werden.
            _ if anfang && ma == b'*' => "start_lost&stop_gained",
            _ if anfang && ra == b'M' => if ma == b'M' { "start_retained_variant" } else { "start_lost" },
            _ if ra == ma => "synonymous_variant",
            _ => "missense_variant",
        };
        let am_protein = ["stop_retained_variant", "stop_lost", "stop_gained", "start_retained_variant", "start_lost", "synonymous_variant", "missense_variant",
            "coding_sequence_variant", "incomplete_terminal_codon_variant", "protein_altering_variant", "frameshift_variant"];
        melde("Folge einer SNV am Protein", soll.into(), text(&mut folgen.iter().copied().filter(|x| am_protein.contains(x))));
        aus
    }

    /// `pruefe_lage` für ein Indel, das in einer Wiederholung an mehreren Stellen gleichwertig
    /// liegen kann: Es genügt, wenn alle Angaben zu einer dieser Lagen passen.
    pub fn pruefe_lage_gleichwertig(&self, chrom: &[u8], v: &Var, o: &TxOut) -> Vec<Befund> {
        // Ein ganzes verdoppeltes Exon beurteilt die Prüfung `sv` an der abgelesenen mRNA.
        if crate::sv::exon_verdoppelt(self.tx, v, chrom).is_some() {
            return vec![Befund { art: "ganzes Exon verdoppelt, geprüft mit sv", fehler: None }];
        }
        // Nennt die Ausgabe eine geschwächte Spleißstelle zusätzlich, gilt das für beide Teile einzeln.
        let spleiss = |b: &Befund| b.art.starts_with("Spleißfolge");
        if o.spleiss_dazu {
            let mut aus = self.gleichwertig(chrom, v, o, &spleiss);
            aus.extend(self.gleichwertig(chrom, v, o, &|b| !spleiss(b)));
            return aus;
        }
        self.gleichwertig(chrom, v, o, &|_| true)
    }

    fn gleichwertig(&self, chrom: &[u8], v: &Var, o: &TxOut, nur: &dyn Fn(&Befund) -> bool) -> Vec<Befund> {
        let pruefe = |v: &Var| self.pruefe_lage(v, o).into_iter().filter(|b| nur(b)).collect::<Vec<_>>();
        let hier = pruefe(v);
        if v.r.is_empty() == v.a.is_empty() || hier.iter().all(|b| b.fehler.is_none()) {
            return hier;
        }
        let soll = Aenderung { von: v.start, bis: v.end, neu: v.a.clone() };
        for richtung in [1, -1] {
            for k in 1.. {
                let (start, end) = (v.start + richtung * k, v.end + richtung * k);
                let stueck = |a: i64, b: i64| chrom.get(a as usize - 1..b as usize).map(<[u8]>::to_vec).unwrap_or_default();
                // Bei einer Einfügung stehen die neuen Basen, je nach Richtung, schon in der Nachbarschaft.
                let a = if v.a.is_empty() { Vec::new() } else {
                    let n = (richtung * k).rem_euclid(v.a.len() as i64) as usize;
                    [&v.a[n..], &v.a[..n]].concat()
                };
                let w = Var { start, end, r: if v.r.is_empty() { Vec::new() } else { stueck(start, end) }, a };
                if start < 2 || !soll.gleich(&Aenderung { von: start, bis: end, neu: w.a.clone() }, chrom) {
                    break;
                }
                let dort = pruefe(&w);
                if !dort.is_empty() && dort.iter().all(|b| b.fehler.is_none()) {
                    return dort;
                }
            }
        }
        hier
    }

    /// Wie `pruefe_lage` für eine Einfügung: Eine Spleißstelle ist getroffen, wenn sie zwischen
    /// zwei ihrer Basen liegt.
    fn pruefe_einfuegung(&self, v: &Var, o: &TxOut) -> Vec<Befund> {
        let tx = self.tx;
        let mut aus = Vec::new();
        let (l, r) = if tx.strand > 0 { (v.end, v.start) } else { (v.start, v.end) };
        let (Some(x), Some(y)) = (self.abschnitt(l), self.abschnitt(r)) else { return aus };
        if v.end < tx.start || v.start > tx.end || self.exons.windows(2).any(|w| ((w[1].0 - w[0].1).abs() - 1) <= 12) {
            return aus;
        }
        let mut melde = |art, soll: String, ist: String| aus.push(Befund { art, fehler: (soll != ist).then(|| format!("erwartet {soll}, ist {ist}")) });
        let beide = |f: &dyn Fn(bool, i64, i64) -> bool| f(x.0, x.2, x.3) && f(y.0, y.2, y.3);
        let (donor, acceptor) = (beide(&|e, d, _| !e && d <= 2), beide(&|e, _, a| !e && a <= 2));
        let region = beide(&|e, d, _| !e && (3..=6).contains(&d));
        let letztes = self.exons.len() - 1;
        // Am Rand: zwischen Exon und Intron, oder zwischen Spleißstelle und dem Rest des Introns.
        let rand = x.0 != y.0 || (!x.0 && (x.2 == 2 || y.3 == 2));
        let nah = beide(&|e, d, _| !e && (3..=8).contains(&d)) || beide(&|e, _, a| !e && (3..=8).contains(&a))
            || (x.0 && y.0 && ((y.2 <= 3 && x.1 > 0) || (x.3 <= 3 && x.1 < letztes)));
        let soll: Vec<&str> = [
            ("splice_acceptor_variant", acceptor),
            ("splice_donor_region_variant", region),
            ("splice_donor_variant", donor),
            // Am Rand des Trakts zählt mit, eine Nachbarbase darin genügt.
            ("splice_polypyrimidine_tract_variant", !x.0 && !y.0 && ((3..=17).contains(&x.3) || (3..=17).contains(&y.3))),
            ("splice_region_variant", !(donor || acceptor || region) && (rand || nah)),
        ].iter().filter(|x| x.1).map(|x| x.0).collect();
        let mut ist: Vec<&str> = o.consequences.iter().copied().filter(|x| x.starts_with("splice_")).collect();
        ist.sort();
        melde("Spleißfolge einer Einfügung", soll.join("&"), ist.join("&"));
        // Im UTR, wenn eine Nachbarbase in einem Exon außerhalb des CDS liegt und die andere auch
        // oder am Rand des CDS; neben einem Intron gehört die Einfügung zu keinem UTR.
        if let Some((c0, c1)) = self.cds {
            let p = [self.im_exon(l), self.im_exon(r)];
            let soll = x.0 && y.0 && p.iter().flatten().any(|p| *p < c0 || *p > c1);
            let erhalten = o.consequences.iter().any(|x| matches!(*x, "start_retained_variant" | "stop_retained_variant"));
            if x.0 == y.0 && (soll || !erhalten) {
                melde("UTR-Folge einer Einfügung", soll.to_string(), o.consequences.iter().any(|x| x.ends_with("UTR_variant")).to_string());
            }
        }
        melde("intron_variant einer Einfügung", (!x.0 && !y.0 && x.2 >= 2 && y.3 >= 2).to_string(), o.consequences.contains(&"intron_variant").to_string());
        if x.0 && y.0 {
            let (a, b) = (self.im_exon(l).unwrap_or(0), self.im_exon(r).unwrap_or(0));
            melde("EXON", format!("{}/{}", x.1 + 1, letztes + 1), o.exon.clone().unwrap_or_default());
            melde("cDNA_position", format!("{a}-{b}"), o.cdna_pos.clone().unwrap_or_default());
            if let Some((c0, _)) = self.cds.filter(|c| a >= c.0 && b <= c.1) {
                let c = |p: i64| p - c0 + 1 + tx.start_phase.max(0);
                melde("CDS_position", format!("{}-{}", c(a), c(b)), o.cds_pos.clone().unwrap_or_default());
            }
        } else if !x.0 && !y.0 {
            melde("INTRON", format!("{}/{letztes}", x.1 + 1), o.intron.clone().unwrap_or_default());
        }
        aus
    }

    /// HGVSc oder n.-Name einer Variante, auch in Introns, UTR und nicht kodierenden Transkripten.
    pub fn pruefe(&self, chrom: &[u8], v: &Var, name: Option<&str>) -> Vec<Befund> {
        let tx = self.tx;
        let soll = Aenderung { von: v.start, bis: v.end, neu: v.a.clone() };
        let innen = |a: &Aenderung| if a.bis < a.von { a.bis >= tx.start && a.von <= tx.end } else { a.von >= tx.start && a.bis <= tx.end };
        let Some(knapp) = soll.knapp(chrom).filter(innen) else { return Vec::new() };
        let ort = if self.im_exon(knapp.von.min(knapp.bis)).is_some() && self.im_exon(knapp.bis.max(knapp.von)).is_some() { 0 } else { 1 };
        let art = [["Name im Exon", "Name im Intron"], ["Name im Exon, Form", "Name im Intron, Form"]];
        let Some((_, h)) = name.and_then(|h| h.split_once(':')) else {
            return vec![Befund { art: art[0][ort], fehler: Some("fehlt".into()) }];
        };
        let (zeichen, h) = h.split_at(2);
        if zeichen != if self.cds.is_some() { "c." } else { "n." } {
            return vec![Befund { art: art[0][ort], fehler: Some("c. und n. vertauscht".into()) }];
        }
        let Some(x) = self.lies(chrom, h) else {
            return vec![Befund { art: art[0][ort], fehler: Some("nicht lesbar, oder die Stelle gibt es nicht".into()) }];
        };
        let fehler = (!x.gleich(&soll, chrom)).then(|| "ergibt eine andere Sequenz".to_string());
        let ok = fehler.is_none();
        let mut aus = vec![Befund { art: art[0][ort], fehler }];
        if ok {
            aus.push(Befund { art: art[1][ort], fehler: form(chrom, &x, h, tx.strand, tx.start, tx.end) });
        }
        aus
    }
}

/// Folgt der Name den Regeln der HGVS? Kleinste Änderung, so weit hinten wie möglich (innerhalb
/// von `lo` bis `hi`), und die Art in der Reihenfolge Ersetzung, Deletion, Umkehrung,
/// Verdopplung, Einfügung, Delins. Wiederholungen (`AC[3]`) gelten als eigene Schreibweise.
pub fn form(chrom: &[u8], x: &Aenderung, h: &str, strang: i8, lo: i64, hi: i64) -> Option<String> {
    if h.contains('[') {
        return None;
    }
    let k = x.knapp(chrom)?;
    let art = |y: &str| h.contains(y) && (y != "ins" || !h.contains("delins")) && (y != "del" || !h.contains("delins"));
    let alt = &chrom[k.von as usize - 1..k.bis as usize];
    let (l, n) = (alt.len(), k.neu.len());
    let soll = match (l, n) {
        (1, 1) => ">",
        (_, 0) => "del",
        (0, _) => {
            // Verdopplung in irgendeiner gleichwertigen Lage?
            let mut k = k.clone();
            let mut dup = false;
            for _ in 0..=n {
                let vor = |a: i64, b: i64| a >= lo && b <= hi && chrom.get(a as usize - 1..b as usize) == Some(&k.neu[..]);
                dup |= vor(k.von - n as i64, k.von - 1) || vor(k.von, k.von + n as i64 - 1);
                let b = if strang > 0 { chrom.get(k.bis as usize) } else { chrom.get(k.von as usize - 2) };
                if strang > 0 && b == k.neu.first() {
                    k.neu.rotate_left(1);
                    (k.von, k.bis) = (k.von + 1, k.bis + 1);
                } else if strang < 0 && b == k.neu.last() {
                    k.neu.rotate_right(1);
                    (k.von, k.bis) = (k.von - 1, k.bis - 1);
                } else {
                    break;
                }
            }
            if dup { "dup" } else { "ins" }
        }
        _ if l == n && gegenstrang(alt) == k.neu => "inv",
        _ => "delins",
    };
    if !art(soll) {
        return Some(format!("{soll} statt dessen"));
    }
    // Umkehrung und Delins: genau die geänderten Basen, sonst ist die Angabe zu lang.
    if matches!(soll, "delins" | "inv") && (k.von, k.bis) != (x.von, x.bis) {
        return Some("nennt unveränderte Basen".into());
    }
    if !matches!(soll, "del" | "dup" | "ins") {
        return None;
    }
    // Genannter Bereich: bei `dup` die Kopie, bei `ins` keine Base.
    let (von, bis, stueck) = match soll {
        "dup" => (x.von, x.bis, chrom[x.von as usize - 1..x.bis as usize].to_vec()),
        "del" => (x.von, x.bis, alt.to_vec()),
        _ => (x.von, x.bis, x.neu.clone()),
    };
    let weiter = if strang > 0 {
        let rand = bis + i64::from(soll == "ins");
        rand < hi && chrom.get(bis as usize) == stueck.first()
    } else {
        let rand = von - i64::from(soll == "ins");
        rand > lo && chrom.get(von as usize - 2) == stueck.last()
    };
    weiter.then(|| "lässt sich weiter nach 3' schieben".into())
}

/// Genomischer Name einer Variante (`NC_….g.` oder `m.`).
pub fn pruefe_g(chrom: &[u8], v: &Var, name: Option<&str>) -> Vec<Befund> {
    let soll = Aenderung { von: v.start, bis: v.end, neu: v.a.clone() };
    let Some(h) = name.and_then(|h| h.split_once(':')).map(|h| &h.1[2..]) else {
        return vec![Befund { art: "HGVSg", fehler: Some("fehlt".into()) }];
    };
    let Some(x) = lies_g(chrom, h) else {
        return vec![Befund { art: "HGVSg", fehler: Some("nicht lesbar".into()) }];
    };
    let ok = x.gleich(&soll, chrom);
    vec![
        Befund { art: "HGVSg", fehler: (!ok).then(|| "ergibt eine andere Sequenz".into()) },
        Befund { art: "HGVSg, Form", fehler: if ok { form(chrom, &x, h, 1, 1, chrom.len() as i64) } else { None } },
    ]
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

/// Deletionen und Ersetzungen vom Start- oder Stoppcodon über die nächste Grenze seines Exons
/// hinaus, auch knapp daneben, sodass das Codon ganz bleibt.
pub fn ueber_die_grenzen(seq: &[u8], t: &Tx) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
    let mut aus = Vec::new();
    let Some((c0, c1)) = t.coding else { return aus };
    for c in [c0, c1] {
        let Some(&(s, e)) = t.exons.iter().find(|e| e.0 <= c && c <= e.1) else { continue };
        for (rand, richtung) in [(s, -1i64), (e, 1)] {
            for weit in [1, 7, 30] {
                for innen in -4..=4i64 {
                    let (a, b) = if richtung < 0 { (rand - weit, c + innen) } else { (c + innen, rand + weit) };
                    if a < 3 || b < a || b - a > 5000 || b as usize >= seq.len() {
                        continue;
                    }
                    let r = seq[a as usize - 2..b as usize].to_vec();
                    aus.push((a - 1, r.clone(), r[..1].to_vec()));
                    aus.push((a - 1, r.clone(), [&r[..1], b"CT"].concat()));
                    if b - a < 60 {
                        aus.push((a - 1, r.clone(), [&r[..1], &gegenstrang(&r[1..])[..]].concat()));
                    }
                }
            }
        }
    }
    // Rund um Start- und Stoppcodon Deletionen und Verdopplungen von 1 bis 5 und 8 Basen.
    for c in [c0, c1] {
        for von in c - 6..=c + 6 {
            for l in [1, 2, 3, 4, 5, 8] {
                if von < 2 || (von + l) as usize > seq.len() {
                    continue;
                }
                let r = seq[von as usize - 2..(von - 1 + l) as usize].to_vec();
                aus.push((von - 1, r.clone(), r[..1].to_vec()));
                aus.push((von - 1, r[..1].to_vec(), r));
            }
        }
    }
    aus.retain(|x| x.1 != x.2 && !x.1.contains(&b'N') && !x.2.contains(&b'N'));
    aus
}

/// Alle Transkripte auf dem gedrehten Chromosom `gegen`, je Transkriptname.
pub(crate) fn gedreht(gegen: &[u8], gtf: &str, chrom: &str, txs: &[Tx]) -> std::collections::HashMap<String, Tx> {
    let n = gegen.len() as i64;
    let gedreht: String = gtf.lines().filter_map(|l| {
        let t: Vec<&str> = l.split('\t').collect();
        let (s, e): (i64, i64) = (t.get(3)?.parse().ok()?, t.get(4)?.parse().ok()?);
        (t[0] == chrom).then(|| format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", t[0], t[1], t[2], n - e + 1, n - s + 1, t[5], if t[6] == "+" { "-" } else { "+" }, t[7], t[8]))
    }).collect();
    static NR: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let nr = NR.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let datei = std::env::temp_dir().join(format!("anno-spiegel-{}-{nr}.gtf", std::process::id()));
    std::fs::write(&datei, gedreht).expect("Zwischendatei");
    let mut andere: std::collections::HashMap<String, Tx> = crate::tx::read_gtf(&datei, &[chrom.to_string()]).expect("GTF").into_iter().map(|r| r.build(gegen)).map(|t| (t.id.clone(), t)).collect();
    let _ = std::fs::remove_file(&datei);
    // Die Tabelle der reifen microRNA nennt feste Orte am Genom.
    for t in txs {
        if let Some(x) = andere.get_mut(&t.id) {
            x.reif = t.reif.iter().map(|&(s, e)| (n - e + 1, n - s + 1)).collect();
        }
    }
    andere
}

/// Spiegelprobe: Chromosom, Transkripte und Varianten auf den Gegenstrang gedreht müssen dieselben
/// Folgen und Namen ergeben. In der VCF liegt ein Indel immer links, also auf dem einen Strang am
/// Anfang und auf dem anderen am Ende einer Wiederholung; das Ergebnis darf daran nicht hängen.
/// `txs` nach Beginn sortiert. Zählt je Feld, wie viele Paare geprüft und verschieden sind.
pub fn spiegelprobe(seq: &[u8], gtf: &str, chrom: &str, txs: &[Tx], var: &[(i64, Vec<u8>, Vec<u8>)], regeln: Regeln, melde: &mut dyn FnMut(String)) -> std::collections::BTreeMap<&'static str, (u64, u64)> {
    use crate::lage::{ausgabe, links};
    let n = seq.len() as i64;
    let gegen = gegenstrang(seq);
    let andere = gedreht(&gegen, gtf, chrom, txs);
    let laengstes = txs.iter().map(|t| t.end - t.start).max().unwrap_or(0);
    let mut z = std::collections::BTreeMap::new();
    let mut ab = 0;
    for (pos, r, al) in var {
        let mut v = Var::from_vcf(*pos, r, al);
        v.knapp();
        links(&mut v, seq);
        let mut w = Var { start: n - v.end + 1, end: n - v.start + 1, r: gegenstrang(&v.r), a: gegenstrang(&v.a) };
        links(&mut w, &gegen);
        while txs.get(ab).is_some_and(|t| t.start + laengstes < *pos) {
            ab += 1;
        }
        for t in txs[ab..].iter().take_while(|t| t.start <= v.end + 1).filter(|t| t.end >= v.start - 1) {
            let (x, y) = (ausgabe(t, &v, regeln, seq), ausgabe(&andere[&t.id], &w, regeln, &gegen));
            let paare = [
                ("Consequence", x.consequences.join("&"), y.consequences.join("&")),
                ("HGVSc", x.hgvsc.unwrap_or_default(), y.hgvsc.unwrap_or_default()),
                ("HGVSp", x.hgvsp.unwrap_or_default(), y.hgvsp.unwrap_or_default()),
            ];
            for (feld, x, y) in paare {
                let e: &mut (u64, u64) = z.entry(feld).or_default();
                e.0 += 1;
                if x != y {
                    e.1 += 1;
                    melde(format!("{pos}\t{}\t{}\t{}\t{}\t{feld}\t{x}\t{y}", String::from_utf8_lossy(r), String::from_utf8_lossy(al), t.id_v(), t.strand));
                }
            }
        }
    }
    z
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

/// Simulierte Varianten in ganzen Transkripten: Exons mit UTR, 40 Basen Intron an jeder
/// Spleißstelle, 15 % irgendwo im Intron. Dazu lange Deletionen über Spleißstellen und Allele mit
/// unveränderten Basen am Ende, wie sie VCF-Zeilen mit mehreren Allelen enthalten.
pub fn simuliere_breit(seq: &[u8], txs: &[Tx], n: usize, saat: u64) -> Vec<(i64, Vec<u8>, Vec<u8>)> {
    let mut z = Zufall::new(saat);
    let mut aus = std::collections::BTreeSet::new();
    if txs.is_empty() {
        return Vec::new();
    }
    for _ in 0..n {
        let t = &txs[z.bis(txs.len())];
        let (a, b) = if z.bis(100) < 15 { (t.start, t.end) } else { t.exons[z.bis(t.exons.len())] };
        let p = (a - 40 + z.bis((b - a + 81) as usize) as i64).max(1);
        let i = p as usize - 1;
        let lang = z.aus(&[1, 1, 1, 2, 2, 3, 4, 5, 6, 8, 12, 20, 45]);
        if i + lang + 8 > seq.len() {
            continue;
        }
        let (mut r, mut al) = match z.bis(100) {
            0..25 => (vec![seq[i]], z.basen(1)),
            25..50 => (seq[i..=i + lang].to_vec(), vec![seq[i]]),
            50..60 => (vec![seq[i]], [vec![seq[i]], z.basen(lang.min(12))].concat()),
            60..80 => (vec![seq[i]], seq[i..=i + lang].to_vec()),
            80..85 => (seq[i..=i + lang].to_vec(), gegenstrang(&seq[i..=i + lang])),
            _ => {
                let (k, m) = (1 + z.bis(5), 1 + z.bis(5));
                (seq[i..i + k].to_vec(), z.basen(m))
            }
        };
        if z.bis(100) < 15 {
            let e = &seq[i + r.len()..i + r.len() + 1 + z.bis(4)];
            r.extend(e);
            al.extend(e);
        }
        if r != al && !r.contains(&b'N') && !al.contains(&b'N') {
            aus.insert((p, r, al));
        }
    }
    // Lange Deletionen und Verdopplungen, auch über ganze Exons: VEP schiebt nur 1000 Basen weit.
    for _ in 0..n / 200 {
        let t = &txs[z.bis(txs.len())];
        let e = t.exons[z.bis(t.exons.len())];
        let lang = 900 + z.bis(5000);
        let p = (e.1 - z.bis(lang) as i64).max(2);
        let Some(r) = seq.get(p as usize - 1..p as usize + lang).filter(|r| !r.contains(&b'N')) else { continue };
        aus.insert(if z.bis(2) == 0 { (p, r.to_vec(), r[..1].to_vec()) } else { (p, r[..1].to_vec(), r.to_vec()) });
    }
    aus.into_iter().collect()
}
