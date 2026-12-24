//! Gleichwertige Lagen eines Indels und welche davon die Folge an einer Spleißstelle bestimmt.
//!
//! In Wiederholungen beschreibt dieselbe geänderte Sequenz viele Deletionen oder Einfügungen. Die
//! VCF nennt die am weitesten links liegende. Berührt sie zufällig eine Spleißstelle, meldet VEP
//! deren Verlust, auch wenn Exon und Spleißstelle danach noch vollständig dastehen
//! (`CAG|GTGTGT` ohne das erste `GT` ist wieder `CAG|GTGT`).

use crate::csq::{Ctx, Regeln, TxOut, Var};
use crate::tx::Tx;

/// Wo eine Lage im Transkript liegt.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Ort {
    Exon(usize),
    /// Im Intron, und die Spleißstellen bleiben ganz: die ersten sechs Basen und die letzten zwei.
    Intron(usize),
    /// In den ersten oder letzten beiden Basen eines Introns, auch über die Grenze zum Exon hinweg.
    Spleiss,
    /// Dazwischen: dritte bis sechste Base, oder eine Einfügung genau an der Grenze.
    Rand,
    Aussen,
}

/// Schalter `ANNO_SPLEISS_LAGE=0`: Folge nur nach der Lage in der VCF, wie VEP.
fn schalter_lage() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_SPLEISS_LAGE").map(|x| x != "0").unwrap_or(true))
}

/// Alle Lagen einer Deletion oder Einfügung: wie viele Basen nach links und nach rechts
/// verschoben die Sequenz gleich bleibt.
fn spielraum(chrom: &[u8], v: &Var) -> (i64, i64) {
    let s = if v.r.is_empty() { &v.a } else { &v.r };
    let l = s.len();
    let basis = |i: i64| usize::try_from(i - 1).ok().and_then(|i| chrom.get(i)).copied();
    // Nach links: die Base davor muss gleich der letzten des (gedrehten) Stücks sein.
    let links = (0..).take_while(|&k| basis(v.start - 1 - k) == Some(s[l - 1 - k as usize % l])).count();
    let rechts = (0..).take_while(|&k| basis(v.end + 1 + k) == Some(s[k as usize % l])).count();
    (links as i64, rechts as i64)
}

/// Variante um `k` Basen nach rechts verschoben (negativ: nach links).
fn verschoben(v: &Var, k: i64) -> Var {
    let dreh = |s: &[u8]| {
        let mut s = s.to_vec();
        if !s.is_empty() {
            let n = k.rem_euclid(s.len() as i64) as usize;
            s.rotate_left(n);
        }
        s
    };
    Var { start: v.start + k, end: v.end + k, r: dreh(&v.r), a: dreh(&v.a) }
}

fn ort(tx: &Tx, von: i64, bis: i64) -> Ort {
    // Eine Einfügung (`bis` = `von` - 1) liegt dort, wo ihre beiden Nachbarbasen liegen.
    let einf = i64::from(bis < von);
    let (a, b) = if einf == 1 { (bis, von) } else { (von, bis) };
    if a < tx.start || b > tx.end {
        return Ort::Aussen;
    }
    if let Some(i) = tx.exons.iter().position(|e| e.0 <= a && b <= e.1) {
        return Ort::Exon(i);
    }
    for (i, &(s, e)) in tx.introns.iter().enumerate() {
        let (vorn, hinten) = if tx.strand > 0 { (6, 2) } else { (2, 6) };
        if a >= s + vorn - einf && b <= e - hinten + einf {
            return Ort::Intron(i);
        }
        let beide = |x: i64, y: i64| if einf == 1 { a >= x && b <= y } else { a <= y && b >= x };
        if beide(s, s + 1) || beide(e - 1, e) {
            return Ort::Spleiss;
        }
    }
    Ort::Rand
}

/// Die Lage, nach der sich Folge und Positionen richten, wenn es nicht die aus der VCF ist.
///
/// Es ist die Lage, die auch der HGVS-Name nennt: so weit hinten im Transkript wie möglich. Damit
/// passen Name, Position und Folge zusammen, und ein Gen auf dem Gegenstrang ergibt dasselbe. Nur
/// an Spleißstellen genügt das nicht:
///
/// 1. Liegt sie im Exon, gilt sie: Die Spleißstelle davor steht noch da.
/// 2. Sonst gilt die hinterste Lage, bei der die Spleißstellen ganz bleiben.
/// 3. Sonst ist die Spleißstelle verändert, wenn irgendeine Lage sie trifft.
///
/// Sechs Basen am Anfang des Introns, weil auch die dritte bis sechste zur Bindung nötig sind:
/// Von den ClinVar-Indels, die nur dort liegen, sind 117 pathogen und 14 gutartig, von denen
/// weiter hinten 3 und 113.
fn massgeblich(tx: &Tx, v: &Var, chrom: &[u8]) -> Option<Var> {
    // Über einen Leserastersprung (PEG10, Lücke von zwei Basen im CDS) hinweg sind zwei Lagen
    // am Genom gleich, in der mRNA aber nicht: Er begrenzt die Verschiebung.
    if v.r.is_empty() == v.a.is_empty() {
        return None;
    }
    let (mut l, mut r) = spielraum(chrom, v);
    if tx.has_frameshift_intron {
        let (von, bis) = (v.start.min(v.end), v.start.max(v.end));
        for &(s, e) in tx.introns.iter().filter(|i| i.1 - i.0 < 13) {
            if bis < s {
                r = r.min(s - 1 - bis);
            } else if von > e {
                l = l.min(von - e - 1);
            } else {
                return None;
            }
        }
    }
    if l == 0 && r == 0 {
        return None;
    }
    let bei = |k: i64| ort(tx, v.start + k, v.end + k);
    // Von der hintersten Lage nach vorn, wenn möglich ganz im Transkript.
    let alle = (0..=l + r).map(|k| if tx.strand > 0 { r - k } else { k - l });
    let mut lagen = alle.clone().filter(|&k| bei(k) != Ort::Aussen);
    let Some(letzte) = lagen.clone().next() else {
        // Keine Lage ganz im Transkript: Steht es bei einer Lage daneben noch vollständig da, gilt
        // die nächste davon, sonst die hinterste.
        let abstand = |k: i64| (tx.start - (v.end + k)).max(v.start + k - tx.end);
        let k = alle.clone().filter(|&k| abstand(k) > 0).min_by_key(|&k| abstand(k)).or_else(|| alle.clone().next())?;
        return (k != 0).then(|| verschoben(v, k));
    };
    let k = if matches!(bei(letzte), Ort::Exon(_) | Ort::Intron(_)) {
        letzte
    } else {
        lagen.clone().find(|&k| matches!(bei(k), Ort::Intron(_))).or_else(|| lagen.find(|&k| bei(k) == Ort::Spleiss)).unwrap_or(letzte)
    };
    (k != 0).then(|| verschoben(v, k))
}

/// Folge, Namen und Positionen einer Variante auf einem Transkript.
pub fn ausgabe(tx: &Tx, v: &Var, regeln: Regeln, chrom: &[u8]) -> TxOut {
    if regeln == Regeln::V116 && schalter_lage() {
        if let Some(w) = massgeblich(tx, v, chrom) {
            return Ctx::new(tx, &w, regeln).output(Some(chrom));
        }
    }
    Ctx::new(tx, v, regeln).output(Some(chrom))
}

/// So weit nach links wie möglich, wie in einer üblichen VCF.
pub fn links(v: &mut Var, chrom: &[u8]) {
    if v.r.is_empty() != v.a.is_empty() {
        let (l, _) = spielraum(chrom, v);
        if l > 0 {
            *v = verschoben(v, -l);
        }
    }
}
