//! Strukturvarianten: symbolische Allele (`<DEL>`, `<DUP>`, `<INS>`, `<INV>`, `<CNV>`) und
//! Bruchpunkte (`N[chr2:321681[`).
//!
//! Die Folge richtet sich danach, was mit dem Transkript geschieht. Eine Deletion mit genauen
//! Enden bekommt dasselbe wie dieselbe Deletion mit ausgeschriebener Sequenz. VEP rechnet
//! Strukturvarianten auf einem eigenen, gröberen Weg: Verlorene Spleißstellen nennt es nicht, und
//! ein Gen, das eine Inversion zerschneidet, hat dort die Wirkung MODIFIER.

use crate::csq::{overlap, rank, Ctx, Regeln, TxOut, Var, UP_DOWN};
use crate::seq::revcomp;
use crate::tx::Tx;

/// FLAGS-Wert, wenn der Caller die Enden nur ungefähr kennt (`INFO/IMPRECISE`).
pub const UNGENAU: &str = "imprecise";

/// Schalter `ANNO_SV=0`: Symbolische Allele und Bruchpunkte bleiben ohne CSQ.
pub fn schalter_sv() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_SV").map(|x| x != "0").unwrap_or(true))
}

/// Ab dieser Länge rechnet eine Deletion, die über das Transkript hinausreicht, nur mit dem Teil
/// am Transkript; das Ergebnis ist dasselbe.
const LANG: i64 = 1_000_000;

/// Schalter `ANNO_EXON_DOPPELT=0`: Eine ausgeschriebene Einfügung, die ein ganzes Exon verdoppelt,
/// bekommt die Folge der Stelle, an der sie steht (meist `intron_variant`), wie in VEP.
pub(crate) fn schalter_exon_doppelt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_EXON_DOPPELT").map(|x| x != "0").unwrap_or(true))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Art {
    Del,
    Dup,
    Ins,
    Inv,
    /// Kopienzahl geändert, Richtung unbekannt
    Cnv,
    Bnd,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Sv {
    pub art: Art,
    /// Betroffene Basen; bei Einfügung und Bruchpunkt liegt der Schnitt zwischen `end` und `start` = `end` + 1.
    pub start: i64,
    pub end: i64,
    /// Länge der Einfügung, wenn sie genau bekannt ist
    pub laenge: Option<i64>,
    pub ungenau: bool,
    /// Gegenstück eines Bruchpunkts: Chromosom und Position
    pub partner: Option<(String, i64)>,
    /// Name wie in VEP für die Felder Allele und VARIANT_CLASS
    pub name: &'static str,
}

fn info<'a>(info: &'a str, k: &str) -> Option<&'a str> {
    info.split(';').find_map(|f| f.strip_prefix(k)?.strip_prefix('='))
}

/// Allel `i` (ab 0) einer VCF-Zeile lesen; None, wenn es keine Strukturvariante ist oder Angaben
/// fehlen. `len` ist die Länge des Chromosoms.
pub fn lesen(pos: i64, alt: &str, i: usize, inf: &str, len: i64) -> Option<Sv> {
    let ungenau = inf.split(';').any(|f| f == "IMPRECISE");
    let sv = |art, start, end, name| Sv { art, start, end, laenge: None, ungenau, partner: None, name };
    if alt.contains(['[', ']']) {
        let nach = !alt.starts_with(['[', ']']);
        let k = alt.find(['[', ']'])?;
        let rest = &alt[k + 1..];
        let (c, p) = rest[..rest.find(['[', ']'])?].rsplit_once(':')?;
        let start = if nach { pos + 1 } else { pos };
        return Some(Sv { partner: Some((c.trim_matches(['<', '>']).to_string(), p.parse().ok()?)), ..sv(Art::Bnd, start, start - 1, "chromosome_breakpoint") });
    }
    // Einzelner Bruchpunkt: `G.` und `.G`
    if alt.len() > 1 && (alt.starts_with('.') || alt.ends_with('.')) {
        let start = if alt.ends_with('.') { pos + 1 } else { pos };
        return Some(sv(Art::Bnd, start, start - 1, "chromosome_breakpoint"));
    }
    let typ = alt.strip_prefix('<')?.strip_suffix('>')?.to_ascii_uppercase();
    let teile: Vec<&str> = typ.split(':').collect();
    let me = teile.get(1) == Some(&"ME");
    let kopien = typ.strip_prefix("CN").map(|x| x.trim_start_matches('=')).and_then(|x| x.parse::<u32>().ok());
    let (art, name) = match (teile[0], kopien) {
        ("DEL", _) if me => (Art::Del, "mobile_element_deletion"),
        ("DEL", _) | (_, Some(0)) => (Art::Del, "deletion"),
        ("DUP", _) if teile.get(1) == Some(&"TANDEM") => (Art::Dup, "tandem_duplication"),
        ("DUP", _) => (Art::Dup, "duplication"),
        // 1000 Genomes: <CN1> ist die Referenz, <CN2> eine zweite Kopie auf demselben Chromosom
        (_, Some(n)) if n >= 2 => (Art::Dup, "duplication"),
        ("INS", _) if me => (Art::Ins, "mobile_element_insertion"),
        ("INS", _) => (Art::Ins, "insertion"),
        ("INV", _) => (Art::Inv, "inversion"),
        ("CNV", _) => (Art::Cnv, "copy_number_variation"),
        _ => return None,
    };
    // Eine Angabe je Allel; END gilt für die ganze Zeile.
    let lang = info(inf, "SVLEN").and_then(|x| x.split(',').nth(i).or(x.split(',').next())).and_then(|x| x.parse::<i64>().ok()).map(i64::abs).filter(|&x| x > 0);
    if art == Art::Ins {
        let laenge = lang.filter(|_| !ungenau);
        return Some(Sv { laenge, ..sv(art, pos + 1, pos, name) });
    }
    let end = info(inf, "END").and_then(|x| x.parse::<i64>().ok()).filter(|&e| e > pos).or(lang.map(|l| pos + l))?;
    if pos < 0 || end > len {
        return None;
    }
    Some(sv(art, pos + 1, end, name))
}

/// Genaue Deletion, Verdopplung oder kurze Inversion als Variante mit Sequenz.
/// Bei einer Verdopplung steht die zweite Kopie direkt dahinter.
pub fn als_var(sv: &Sv, chrom: &[u8]) -> Option<Var> {
    if sv.ungenau || sv.start < 1 {
        return None;
    }
    let s = chrom.get(sv.start as usize - 1..sv.end.max(0) as usize)?;
    match sv.art {
        Art::Del => Some(Var { start: sv.start, end: sv.end, r: s.to_vec(), a: vec![] }),
        Art::Dup => Some(Var { start: sv.end + 1, end: sv.end, r: vec![], a: s.to_vec() }),
        Art::Inv => Some(Var { start: sv.start, end: sv.end, r: s.to_vec(), a: revcomp(s) }),
        _ => None,
    }
}

/// Um wie viele Basen sich eine Deletion oder Verdopplung nach links und rechts verschieben lässt, ohne
/// dass eine andere Sequenz entsteht.
pub(crate) fn spielraum(sv: &Sv, v: &Var, chrom: &[u8]) -> (i64, i64) {
    let (l, r) = crate::lage::spielraum(chrom, v);
    // Die Einfügung hinter dem Stück passt auch überall in das Stück hinein und davor.
    (if sv.art == Art::Dup { (l - v.a.len() as i64).max(0) } else { l }, r)
}

/// Liegen beide Enden im selben Exon oder im selben Intron, und ist dazwischen keine Grenze?
fn ein_stueck(tx: &Tx, a: i64, b: i64) -> bool {
    tx.exons.iter().chain(&tx.introns).any(|&(s, e)| s <= a && b <= e)
}

/// Folgen nur nach dem Ort: welche Teile des Transkripts die Basen `a` bis `b` berühren.
fn nach_ort(tx: &Tx, a: i64, b: i64) -> Vec<&'static str> {
    let mut v = Vec::new();
    if tx.introns.iter().any(|&(s, e)| s <= e && overlap(a, b, s, e)) {
        v.push("intron_variant");
    }
    let exon = |a: i64, b: i64| a <= b && tx.exons.iter().any(|&(s, e)| overlap(a, b, s, e));
    match tx.coding.filter(|_| tx.is_coding()) {
        Some((cs, ce)) => {
            let (vorn, hinten) = if tx.strand > 0 { ("5_prime_UTR_variant", "3_prime_UTR_variant") } else { ("3_prime_UTR_variant", "5_prime_UTR_variant") };
            for (t, x, y) in [(vorn, a, b.min(cs - 1)), ("coding_sequence_variant", a.max(cs), b.min(ce)), (hinten, a.max(ce + 1), b)] {
                if exon(x, y) {
                    v.push(t);
                }
            }
        }
        None if exon(a, b) => v.push("non_coding_transcript_exon_variant"),
        None => v.push("non_coding_transcript_variant"),
    }
    if tx.biotype == "nonsense_mediated_decay" {
        v.push("NMD_transcript_variant");
    }
    v
}

/// Von der ersten bis zur letzten Base, die für das Protein und das Spleißen nötig ist; None bei
/// nichtkodierenden Transkripten aus einem Exon.
fn kern(tx: &Tx) -> Option<(i64, i64)> {
    let (mut lo, mut hi) = tx.coding.filter(|_| tx.is_coding()).unwrap_or((i64::MAX, i64::MIN));
    for &(s, e) in tx.introns.iter().filter(|i| i.0 <= i.1) {
        (lo, hi) = (lo.min(s), hi.max(e));
    }
    (lo <= hi).then_some((lo, hi))
}

/// Was eine Verdopplung der Basen `a` bis `b` mit der mRNA macht. Abgelesen wird vom Beginn des
/// Transkripts an, also zuerst das erste Stück.
#[derive(PartialEq, Clone, Copy)]
enum Doppelt {
    /// Alles Nötige steht einmal ganz da und wird auch so gespleißt.
    Nichts,
    /// So viele kodierende Basen stehen zusätzlich in der mRNA.
    Cds(i64),
    /// Verändert, aber das Leseraster sagt nichts über das Protein.
    Unklar,
}

/// Steht hinten alles Nötige schon im ersten Stück? Mit Stoppcodon ist das Protein dann fertig; ohne
/// darf hinter dem ersten Stück kein weiteres Exon mehr folgen.
fn hinten_ganz(tx: &Tx, a: i64, b: i64) -> bool {
    let Some((lo, hi)) = kern(tx) else { return true };
    let am_ende = if tx.strand > 0 { b >= hi } else { a <= lo };
    (if tx.strand > 0 { b >= tx.end } else { a <= tx.start }) || am_ende && (tx.is_coding() && !tx.cds_end_nf || !tx.introns.iter().any(|&(s, e)| if tx.strand > 0 { e >= a } else { s <= b }))
}

fn doppelt(tx: &Tx, a: i64, b: i64) -> Doppelt {
    let plus = tx.strand > 0;
    // Endet das Stück genau am Ende eines Introns, steht der Akzeptor noch ganz da, und was folgt, ist
    // Exon; ebenso steht der Donor ganz da, wenn es genau am Anfang eines Introns beginnt.
    let exon = |p: i64| tx.exons.iter().position(|&(s, e)| s - 1 <= p && p <= e + 1);
    let (vorn, hinten) = if plus { (exon(a), exon(b)) } else { (exon(b), exon(a)) };
    let mut stueck = (a, b);
    match (vorn, hinten) {
        // Dem angeschnittenen Exon am Anfang der zweiten Kopie fehlt der Akzeptor: Es bleibt im Intron.
        (Some(j), None) => {
            let (s, e) = tx.exons[j];
            if plus { stueck.0 = e + 1 } else { stueck.1 = s - 1 }
        }
        (None, Some(_)) => return Doppelt::Unklar,
        (Some(j), Some(k)) => {
            // Mit nur einer Base der Spleißstelle fehlt sie, und eine Base Intron kommt mit in die mRNA.
            let ((s, e), (s2, e2)) = (tx.exons[j], tx.exons[k]);
            if if plus { a < s || b > e2 } else { b > e || a < s2 } {
                return Doppelt::Unklar;
            }
        }
        _ => {}
    }
    let (a2, b2) = stueck;
    if !tx.exons.iter().any(|&(s, e)| overlap(a2, b2, s, e)) {
        return Doppelt::Nichts;
    }
    match tx.coding.filter(|_| tx.is_coding()) {
        // Start- oder Stoppcodon mitverdoppelt
        Some((cs, ce)) if a2 <= cs || b2 >= ce => Doppelt::Unklar,
        Some(_) => Doppelt::Cds(tx.exons.iter().map(|&(s, e)| (e.min(b2) - s.max(a2) + 1).max(0)).sum()),
        None => Doppelt::Unklar,
    }
}

/// Verdopplung der Basen `a` bis `b`, beide im Transkript. `l` und `r`: So viele Basen nach links und
/// rechts verschoben beschreibt sie dieselbe Sequenz.
fn verdoppelt(tx: &Tx, a: i64, b: i64, (l, r): (i64, i64), ungenau: bool) -> Vec<&'static str> {
    let mut v = nach_ort(tx, a, b);
    // Für das Protein zählt die Sequenz: Es genügt eine Lage, bei der es fertig ist. Fürs Spleißen gilt
    // die Lage, bei der die meisten Spleißstellen ganz im Stück liegen, denn dann stehen sie wirklich da.
    let lagen = [-l, 0, r];
    let stellen = |k: i64| tx.introns.iter().flat_map(|&(s, e)| [s, e - 1]).filter(|&p| a + k <= p && b + k > p).count();
    let d = i64::from(tx.strand);
    let k = (-l.min(60)..=r.min(60)).max_by_key(|&k| (stellen(k), -k.abs(), k * d)).unwrap_or(0);
    let folge = doppelt(tx, a + k, b + k);
    // Beginnt das Stück genau mit dem Transkript, steht dahinter eine zweite, ganze Kopie.
    let vorn_ganz = if tx.strand > 0 { a <= tx.start } else { b >= tx.end };
    if vorn_ganz || lagen.iter().any(|k| hinten_ganz(tx, a + k, b + k)) || folge == Doppelt::Nichts {
        return v;
    }
    // Ohne kodierende Basen und ohne zweiten Donor wird nur ein Exon der UTR oder der nichtkodierenden RNA länger.
    let donor = |&&(s, e): &&(i64, i64)| if tx.strand > 0 { a - l <= s && b + r > s } else { a - l < e && b + r >= e };
    if !v.contains(&"coding_sequence_variant") && tx.introns.iter().find(donor).is_none() {
        return v;
    }
    match folge {
        Doppelt::Cds(n) if n > 0 && !ungenau => {
            v.retain(|x| *x != "coding_sequence_variant");
            v.push(if n % 3 == 0 { "inframe_insertion" } else { "frameshift_variant" });
        }
        _ => {}
    }
    v.push("feature_elongation");
    v
}

/// Nimmt eine ausgeschriebene Einfügung ein ganzes Exon samt beiden Spleißstellen als zweite Kopie
/// auf? Dann nennt `Some` die verdoppelten Basen und ihren Spielraum nach links und rechts.
///
/// Nur ganze Exons: Ist bloß eine Exongrenze doppelt, stehen zwei Spleißstellen nebeneinander, und welche
/// die Zelle nimmt, ist offen. In ClinVar (Dezember 2026) verlören dabei 59 krankmachende Varianten ihre
/// Einstufung HIGH und 11 gutartige.
pub(crate) fn exon_verdoppelt(tx: &Tx, v: &Var, chrom: &[u8]) -> Option<((i64, i64), (i64, i64))> {
    let n = v.a.len() as i64;
    if !v.r.is_empty() || n < 30 {
        return None;
    }
    let (l, r) = crate::lage::spielraum(chrom, v);
    if l + r < n {
        return None;
    }
    let (von, bis) = (v.start - l, v.end + r);
    // Alle Lagen beschreiben dieselbe Sequenz; es genügt eine, bei der das Exon ganz dazugehört und das
    // Stück im Transkript bleibt. Gewählt wird in Leserichtung die hinterste, damit beide Stränge gleich sind.
    let lage = |&(s, e): &(i64, i64)| {
        let ab = von.max(tx.start + 1).max(e + 3 - n);
        let bis = (bis - n + 1).min(tx.end - n).min(s - 2);
        (s > tx.start && e < tx.end && ab <= bis).then_some(if tx.strand > 0 { bis } else { ab })
    };
    let alle = tx.exons.iter().filter_map(lage);
    let a = if tx.strand > 0 { alle.max() } else { alle.min() }?;
    Some(((a, a + n - 1), (a - von, bis - (a + n - 1))))
}

/// Schalter `ANNO_EXON_WEG=0`: Nimmt eine Deletion ein ganzes Exon mit, lässt aber die beiden Basen
/// Intron daneben stehen, bleibt es wie in VEP bei der Folge am Exon.
fn schalter_exon_weg() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_EXON_WEG").map(|x| x != "0").unwrap_or(true))
}

/// Fehlt ein ganzes Exon, sind auch seine Spleißstellen ohne Wirkung, selbst wenn ihre Basen noch dastehen.
pub(crate) fn exon_weg(tx: &Tx, v: &Var, o: &mut TxOut) {
    let n = tx.exons.len();
    if n < 2 || !v.a.is_empty() || !schalter_exon_weg() || o.consequences.contains(&"transcript_ablation") {
        return;
    }
    for (i, &(s, e)) in tx.exons.iter().enumerate() {
        if v.start <= s && v.end >= e {
            o.consequences.extend((i > 0).then_some("splice_acceptor_variant"));
            o.consequences.extend((i + 1 < n).then_some("splice_donor_variant"));
            o.spleiss_lage = false;
        }
    }
    o.consequences = ordnen(std::mem::take(&mut o.consequences));
}

pub(crate) fn exon_folge(tx: &Tx, (a, b): (i64, i64), lr: (i64, i64), o: &mut TxOut) {
    o.consequences = ordnen(verdoppelt(tx, a, b, lr, false));
}

fn ordnen(mut v: Vec<&'static str>) -> Vec<&'static str> {
    v.sort_by_key(|t| rank(t));
    v.dedup();
    v
}

/// Folge, Exon, Intron und Positionen einer Strukturvariante auf einem Transkript. `v` ist
/// [`als_var`]. None, wenn das Transkript mehr als 5.000 Basen entfernt liegt.
pub fn ausgabe(tx: &Tx, sv: &Sv, v: Option<&Var>, chrom: &[u8], gleicher_kontig: impl Fn(&str) -> bool) -> Option<TxOut> {
    let schnitt = sv.end < sv.start;
    let (a, b) = if schnitt { (sv.end, sv.start) } else { (sv.start, sv.end) };
    let nur = |t: &'static str| TxOut { consequences: vec![t], ..Default::default() };
    // Ein Schnitt liegt im Transkript, wenn beide Nachbarbasen dazugehören.
    let aussen = if schnitt { a < tx.start || b > tx.end } else { b < tx.start || a > tx.end };
    if aussen {
        let (vor, d) = if sv.start <= tx.start { (true, tx.start - sv.end) } else { (false, sv.start - tx.end) };
        if d > UP_DOWN {
            return None;
        }
        let mut o = nur(if vor == (tx.strand > 0) { "upstream_gene_variant" } else { "downstream_gene_variant" });
        o.distance = Some(d);
        return Some(o);
    }
    let ganz = !schnitt && a <= tx.start && b >= tx.end;
    if ganz {
        let mut o = nur(match sv.art {
            Art::Del => "transcript_ablation",
            Art::Dup => "transcript_amplification",
            _ if tx.biotype == "nonsense_mediated_decay" => "NMD_transcript_variant",
            _ if tx.is_coding() => "coding_transcript_variant",
            _ => "non_coding_transcript_variant",
        });
        nummern(tx, a, b, &mut o);
        return Some(o);
    }
    let innen = a >= tx.start && b <= tx.end;
    let mut o = match (sv.art, v) {
        // Wie die ausgeschriebene Deletion
        (Art::Del, Some(v)) if innen || b - a < LANG => return Some(crate::lage::ausgabe(tx, v, Regeln::V116, chrom)),
        (Art::Dup, Some(v)) if innen => {
            let mut o = crate::lage::ausgabe(tx, v, Regeln::V116, chrom);
            if !ein_stueck(tx, a, b) {
                o.consequences = verdoppelt(tx, a, b, spielraum(sv, v, chrom), false);
                // Eine ganze Kopie steht noch da, daneben aber eine zweite Spleißstelle: Hinweis statt HIGH.
                o.spleiss_lage = !o.consequences.iter().any(|t| crate::annotate::impact(t) == "HIGH");
                nummern(tx, a, b, &mut o);
            }
            o
        }
        (Art::Inv, Some(v)) if innen && ein_stueck(tx, a, b) && b - a < 10_000 => return Some(crate::lage::ausgabe(tx, v, Regeln::V116, chrom)),
        (Art::Del, _) => {
            // Ragt über das Transkript hinaus (dann gibt es ohnehin keinen Namen) oder ungenaue Enden:
            // Folge der Deletion, bei ungenauen Enden ohne Namen, Positionen und Aussage zum Leseraster.
            let (a, b) = (a.max(tx.start - 10), b.min(tx.end + 10).min(chrom.len() as i64));
            let v = Var { start: a, end: b, r: chrom.get(a.max(1) as usize - 1..b as usize)?.to_vec(), a: vec![] };
            let mut o = Ctx::new(tx, &v, Regeln::V116).output(Some(chrom));
            exon_weg(tx, &v, &mut o);
            if !sv.ungenau {
                return Some(o);
            }
            for t in &mut o.consequences {
                if matches!(*t, "frameshift_variant" | "inframe_deletion" | "protein_altering_variant" | "stop_gained" | "incomplete_terminal_codon_variant") {
                    *t = "coding_sequence_variant";
                }
            }
            if o.consequences.contains(&"coding_sequence_variant") && !o.consequences.iter().any(|t| rank(t) <= 10) {
                o.consequences.push("feature_truncation");
            }
            TxOut { consequences: o.consequences, ..Default::default() }
        }
        (Art::Dup, _) if innen && nach_ort(tx, a, b).iter().any(|t| !matches!(*t, "intron_variant" | "NMD_transcript_variant" | "non_coding_transcript_variant")) => {
            TxOut { consequences: verdoppelt(tx, a, b, (0, 0), true), ..Default::default() }
        }
        // Ragt die Verdopplung über ein Ende hinaus, bleibt daneben eine ganze Kopie des Transkripts stehen.
        (Art::Dup | Art::Cnv, _) => TxOut { consequences: nach_ort(tx, a, b), ..Default::default() },
        (Art::Ins, _) => einfuegung(tx, sv),
        (Art::Inv | Art::Bnd, _) => {
            let mut f = nach_ort(tx, a, b);
            // Bleiben alle Exons in Reihenfolge und Richtung stehen? Nur, wenn beide Schnitte im selben Intron liegen.
            let im_intron = |a: i64, b: i64| tx.introns.iter().any(|&(s, e)| s <= a && b <= e);
            let heil = match (&sv.partner, sv.art) {
                (Some((c, p)), _) => gleicher_kontig(c) && tx.introns.iter().any(|&(s, e)| s <= a && b <= e && s <= *p && *p <= e),
                // Nur UTR oder nichtkodierende Basen eines Exons umgedreht: wie bei einer Deletion dort.
                (None, Art::Inv) => {
                    let ganzes_exon = tx.exons.iter().any(|&(s, e)| a <= s && e <= b);
                    im_intron(a, b) || !ganzes_exon && !f.contains(&"coding_sequence_variant") && kern(tx).is_none_or(|(lo, hi)| b < lo || a > hi || ein_stueck(tx, a, b))
                }
                _ => false,
            };
            if !heil {
                f.push("feature_truncation");
            } else if sv.art == Art::Inv {
                // Im Intron, aber mit den ersten oder letzten beiden Basen
                for &(s, e) in tx.introns.iter().filter(|i| i.0 <= a && b <= i.1) {
                    let (links, rechts) = if tx.strand > 0 { ("splice_donor_variant", "splice_acceptor_variant") } else { ("splice_acceptor_variant", "splice_donor_variant") };
                    f.extend((a <= s + 1).then_some(links));
                    f.extend((b >= e - 1).then_some(rechts));
                }
            }
            TxOut { consequences: f, ..Default::default() }
        }
    };
    o.consequences = ordnen(std::mem::take(&mut o.consequences));
    if o.exon.is_none() && o.intron.is_none() {
        nummern(tx, a, b, &mut o);
    }
    Some(o)
}

/// Einfügung mit unbekannter Sequenz: die Spleißstelle aus den Regeln für ausgeschriebene
/// Einfügungen, im CDS nur das, was die Länge hergibt.
fn einfuegung(tx: &Tx, sv: &Sv) -> TxOut {
    let v = Var { start: sv.start, end: sv.end, r: vec![], a: b"NNNN".to_vec() };
    let mut o = Ctx::new(tx, &v, Regeln::V116).output(None);
    let ort = nach_ort(tx, sv.end, sv.start);
    let im_cds = tx.coding.is_some_and(|(cs, ce)| tx.is_coding() && sv.end >= cs && sv.start <= ce) && tx.exons.iter().any(|&(s, e)| s <= sv.end && sv.start <= e);
    let mut f: Vec<&'static str> = o.consequences.iter().copied().filter(|t| t.starts_with("splice_")).collect();
    if im_cds {
        f.extend(["coding_sequence_variant", "feature_elongation"]);
        if sv.laenge.is_some_and(|l| l % 3 != 0) {
            f.push("frameshift_variant");
        }
        if ort.contains(&"NMD_transcript_variant") {
            f.push("NMD_transcript_variant");
        }
    } else {
        f.extend(ort.into_iter().filter(|t| *t != "coding_sequence_variant"));
    }
    if f.is_empty() || f == ["NMD_transcript_variant"] {
        f.extend(o.consequences.iter().copied());
    }
    o.consequences = f;
    (o.amino_acids, o.codons) = (None, None);
    o
}

/// EXON und INTRON (`2-4/9`) für die Basen `a` bis `b`.
fn nummern(tx: &Tx, a: i64, b: i64, o: &mut TxOut) {
    let z = |l: &[(i64, i64)]| {
        let mut k = l.iter().enumerate().filter(|(_, &(s, e))| overlap(a, b, s, e)).map(|x| x.0 + 1);
        let von = k.next()?;
        Some(match k.next_back() {
            Some(bis) => format!("{von}-{bis}/{}", l.len()),
            None => format!("{von}/{}", l.len()),
        })
    };
    o.exon = z(&tx.exons);
    o.intron = z(&tx.introns);
}

/// HGVSg: Deletion und Verdopplung wie ausgeschrieben, dazu die Inversion.
pub fn hgvsg(sv: &Sv, v: Option<&Var>, chrom: &[u8], acc: &str) -> Option<String> {
    match sv.art {
        Art::Del | Art::Dup => crate::hgvs::hgvsg(chrom, acc, v?),
        Art::Inv if !sv.ungenau => Some(format!("{acc}:g.{}_{}inv", sv.start, sv.end)),
        _ => None,
    }
}
