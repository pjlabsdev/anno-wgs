//! Gleichwertige Lagen eines Indels und welche davon die Folge an einer Spleißstelle bestimmt.
//!
//! In Wiederholungen beschreibt dieselbe geänderte Sequenz viele Deletionen oder Einfügungen. Die
//! VCF nennt die am weitesten links liegende. Berührt sie zufällig eine Spleißstelle, meldet VEP
//! deren Verlust, auch wenn Exon und Spleißstelle danach noch vollständig dastehen
//! (`CAG|GTGTGT` ohne das erste `GT` ist wieder `CAG|GTGT`).

use crate::csq::{rank, Ctx, Regeln, TxOut, Var};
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
/// verschoben die Sequenz gleich bleibt. Unbekannte Basen (`N`) gelten als
/// verschieden, außer eine Einfügung wiederholt genau das Stück davor.
pub(crate) fn spielraum(chrom: &[u8], v: &Var) -> (i64, i64) {
    let s = if v.r.is_empty() { &v.a } else { &v.r };
    let l = s.len();
    let basis = |i: i64| usize::try_from(i - 1).ok().and_then(|i| chrom.get(i)).copied();
    let n_gilt = v.r.is_empty() && (v.start - 1 - l as i64) >= 0 && chrom.get((v.start - 1) as usize - l..(v.start - 1) as usize) == Some(&s[..]);
    // Nach links: die Base davor muss gleich der letzten des (gedrehten) Stücks sein.
    let links = (0..).take_while(|&k| basis(v.start - 1 - k) == Some(s[l - 1 - k as usize % l]) && (s[l - 1 - k as usize % l] != b'N' || n_gilt && (k as usize) < l)).count();
    let rechts = (0..).take_while(|&k| s[k as usize % l] != b'N' && basis(v.end + 1 + k) == Some(s[k as usize % l])).count();
    (links as i64, rechts as i64)
}

/// Variante um `k` Basen nach rechts verschoben (negativ: nach links).
pub(crate) fn verschoben(v: &Var, k: i64) -> Var {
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

/// Ergebnis von [`massgeblich`].
#[derive(Default)]
struct Wahl {
    /// Die Lage, wenn es nicht die aus der VCF ist.
    lage: Option<Var>,
    /// Lage, von der nur die Spleißfolge gilt.
    dazu: Option<Var>,
    /// Irgendeine der Lagen trifft eine Spleißstelle.
    spleiss: bool,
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
/// 4. Steht die Spleißstelle zwar noch da, aber geschwächt (`geschwaecht`), gilt sie als verändert.
///    Im Exon bleiben Name und Folge am Protein, die Spleißfolge kommt dazu.
///
/// Sechs Basen am Anfang des Introns, weil auch die dritte bis sechste zur Bindung nötig sind:
/// Von den ClinVar-Indels, die nur dort liegen, sind 117 pathogen und 14 gutartig, von denen
/// weiter hinten 3 und 113.
///
fn massgeblich(tx: &Tx, v: &Var, chrom: &[u8]) -> Wahl {
    // Über einen Leserastersprung (PEG10, Lücke von zwei Basen im CDS) hinweg sind zwei Lagen
    // am Genom gleich, in der mRNA aber nicht: Er begrenzt die Verschiebung.
    if v.r.is_empty() == v.a.is_empty() {
        return Wahl::default();
    }
    let (mut l, mut r) = spielraum(chrom, v);
    // Eine lange Verdopplung reicht über den Sprung hinweg; da zählt wieder das Genom.
    let sprung = tx.has_frameshift_intron && !(v.a.len() >= 30 && l + r >= v.a.len() as i64 && crate::hgvs::schalter_hgvs_weit());
    // Eine lange Deletion, die den Sprung in irgendeiner Lage trifft (EEF1A2, PANX2): Es gilt die hinterste
    // Lage, die ihn stehen lässt, und nur wenn es keine gibt, die hinterste überhaupt.
    let klein = |i: &&(i64, i64)| i.1 - i.0 < 13;
    let nimmt_mit = v.r.len() >= 13 && crate::hgvs::schalter_hgvs_weit() && tx.introns.iter().filter(klein).any(|i| v.start - l <= i.1 && v.end + r >= i.0);
    if sprung && nimmt_mit {
        let steht = |k: &i64| tx.introns.iter().filter(klein).all(|i| v.end + k < i.0 || v.start + k > i.1);
        let mut frei = (0..=l + r).map(|k| if tx.strand > 0 { r - k } else { k - l });
        if let Some(k) = frei.find(steht) {
            (l, r) = (-k, k);
        }
    }
    if sprung && !nimmt_mit {
        let (von, bis) = (v.start.min(v.end), v.start.max(v.end));
        for &(s, e) in tx.introns.iter().filter(|i| i.1 - i.0 < 13) {
            if bis < s {
                r = r.min(s - 1 - bis);
            } else if von > e {
                l = l.min(von - e - 1);
            } else {
                return Wahl::default();
            }
        }
    }
    if l == 0 && r == 0 {
        return Wahl::default();
    }
    let hin = |k: i64| (k != 0).then(|| verschoben(v, k));
    let bei = |k: i64| ort(tx, v.start + k, v.end + k);
    // Von der hintersten Lage nach vorn, wenn möglich ganz im Transkript.
    let alle = (0..=l + r).map(|k| if tx.strand > 0 { r - k } else { k - l });
    let mut lagen = alle.clone().filter(|&k| bei(k) != Ort::Aussen);
    let Some(letzte) = lagen.clone().next() else {
        // Keine Lage ganz im Transkript: Steht es bei einer Lage daneben noch vollständig da, gilt
        // die nächste davon, sonst die hinterste.
        let abstand = |k: i64| (tx.start - (v.end + k)).max(v.start + k - tx.end);
        let k = alle.clone().filter(|&k| abstand(k) > 0).min_by_key(|&k| abstand(k)).or_else(|| alle.clone().next()).unwrap_or(0);
        return Wahl { lage: hin(k), ..Wahl::default() };
    };
    let k = if matches!(bei(letzte), Ort::Exon(_) | Ort::Intron(_)) {
        letzte
    } else {
        lagen.clone().find(|&k| matches!(bei(k), Ort::Intron(_))).or_else(|| lagen.find(|&k| bei(k) == Ort::Spleiss)).unwrap_or(letzte)
    };
    if !sprung && matches!(bei(k), Ort::Exon(_) | Ort::Intron(_)) && geschwaecht(tx, v, chrom, (l, r), k) {
        if let Some(j) = alle.clone().find(|&k| bei(k) == Ort::Spleiss) {
            return match bei(k) {
                Ort::Exon(_) => Wahl { lage: hin(k), dazu: Some(verschoben(v, j)), spleiss: true },
                _ => Wahl { lage: hin(j), dazu: None, spleiss: true },
            };
        }
    }
    // Meist liegen alle Lagen im selben Exon oder Intron; dann ist nichts abzusuchen.
    let spleiss = !sprung && !matches!(ort(tx, v.start - l, v.end + r), Ort::Exon(_) | Ort::Intron(_)) && alle.clone().any(|k| bei(k) == Ort::Spleiss);
    Wahl { lage: hin(k), dazu: None, spleiss }
}

/// Die Spleißstelle steht bei der gewählten Lage `k` noch da, die Änderung trifft sie aber doch:
///
/// - Das ganze Exon fehlt.
/// - Eine Einfügung bringt vor dem Exon ein zweites `AG` mit; genommen wird meist das erste.
/// - Die Deletion nimmt den Pyrimidintrakt mit: in den 18 Basen vor dem `AG` mindestens vier
///   Pyrimidine weniger.
/// - Aus `CAG` oder `TAG` vor dem Exon wird `AAG` oder `GAG`.
/// - Mindestens 30 Basen des Exons samt Donor sind verdoppelt; dann passt auch der zweite Donor.
///
/// Gewählt an den ClinVar-Indels, deren Spleißstelle sonst als unverändert gälte: Von denen, die
/// hier hängen bleiben, sind die meisten pathogen, vom Rest die meisten gutartig
/// (`validation/results/lage_unabhaengig`).
fn geschwaecht(tx: &Tx, v: &Var, chrom: &[u8], (l, r): (i64, i64), k: i64) -> bool {
    let (von, bis) = (v.start - l, v.end + r);
    let plus = tx.strand > 0;
    let n = v.a.len().max(v.r.len()) as i64;
    let intron = matches!(ort(tx, v.start + k, v.end + k), Ort::Intron(_));
    for &(s, e) in &tx.introns {
        let trifft = |a: i64, b: i64| von <= b && bis >= a;
        let (akzeptor, donor) = if plus { ((e - 1, e), (s, s + 1)) } else { ((s, s + 1), (e - 1, e)) };
        if v.a.is_empty() && (trifft(akzeptor.0, akzeptor.1) || trifft(donor.0, donor.1)) && tx.exons.iter().any(|x| n > x.1 - x.0 && von <= x.0 && bis >= x.1) {
            return true;
        }
        if trifft(akzeptor.0, akzeptor.1) {
            // Bei der gewählten Lage im Intron, sonst bei der äußersten, die noch davor liegt.
            let j = if intron { k } else if plus { (e - v.end).min(r) } else { (s - v.start).max(-l) };
            let w = verschoben(v, j);
            if j < -l || j > r || if plus { w.end > e } else { w.start < s } {
                continue;
            }
            let hol = |a: i64, b: i64| chrom.get((a.max(1) - 1) as usize..b.max(0) as usize).unwrap_or(&[]);
            // Die letzten Basen des Introns vor und nach der Änderung, in Leserichtung.
            let (alt, neu) = if plus {
                (hol(e - 19, e).to_vec(), [hol(w.start - 22, w.start - 1), &w.a, hol(w.end + 1, e)].concat())
            } else {
                (crate::seq::revcomp(hol(s, s + 19)), crate::seq::revcomp(&[hol(s, w.start - 1), &w.a, hol(w.end + 1, w.end + 22)].concat()))
            };
            if alt.len() < 20 || neu.len() < 20 {
                continue;
            }
            let g = neu.len();
            let zweites = |m: usize| neu[g.saturating_sub(m + 2)..g - 1].windows(2).any(|x| x == b"AG");
            if !v.a.is_empty() && zweites(v.a.len()) {
                return true;
            }
            let py = |x: &[u8]| x.iter().filter(|b| matches!(b, b'C' | b'T')).count();
            let (a, b) = (&alt[..18], &neu[g - 20..g - 2]);
            if intron && (py(a) >= py(b) + 4 || (py(&a[17..]) == 1 && py(&b[17..]) == 0)) {
                return true;
            }
        }
        if intron && v.r.is_empty() && l + r >= n && trifft(donor.0, donor.1) {
            // Verdoppelt sind bei der hintersten Lage die `n` Basen davor.
            let im_exon = if plus { s - (v.start + r - n) } else { v.end - l + n - e };
            if im_exon >= 30 {
                return true;
            }
        }
    }
    false
}

/// Folge, Namen und Positionen einer Variante auf einem Transkript.
pub fn ausgabe(tx: &Tx, v: &Var, regeln: Regeln, chrom: &[u8]) -> TxOut {
    if regeln == Regeln::V116 && schalter_lage() {
        let w = massgeblich(tx, v, chrom);
        let mut o = Ctx::new(tx, w.lage.as_ref().unwrap_or(v), regeln).output(Some(chrom));
        if let Some(d) = &w.dazu {
            o.consequences.retain(|c| !c.starts_with("splice_"));
            o.consequences.extend(Ctx::new(tx, d, regeln).output(None).consequences.into_iter().filter(|c| c.starts_with("splice_")));
            o.consequences.sort_by_key(|c| rank(c));
            o.spleiss_dazu = true;
        }
        o.spleiss_lage = w.spleiss && !o.consequences.iter().any(|c| matches!(*c, "splice_acceptor_variant" | "splice_donor_variant" | "transcript_ablation"));
        if v.r.len() > 1 {
            crate::sv::exon_weg(tx, w.lage.as_ref().unwrap_or(v), &mut o);
        }
        if v.a.len() >= 30 && crate::sv::schalter_exon_doppelt() {
            if let Some((d, lr)) = crate::sv::exon_verdoppelt(tx, v, chrom) {
                crate::sv::exon_folge(tx, d, lr, &mut o);
                o.spleiss_lage = false;
            }
        }
        return o;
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
