//! Prüfung der Strukturvarianten ohne VEP: Das veränderte Chromosom wird aus Stücken der Referenz
//! zusammengesetzt, die mRNA daraus abgelesen wie in der Zelle und übersetzt. Dann wird verglichen, ob
//! Protein und Spleißverbindungen noch dieselben sind.

use crate::pruefung::{gedreht, gegenstrang, Zufall};
use crate::sv::{als_var, ausgabe, Art, Sv};
use crate::tx::Tx;
use std::collections::BTreeMap;

/// Ein Stück der Referenz auf dem veränderten Chromosom: Basen von, bis, Richtung.
type Stueck = (i64, i64, i8);

/// `k` Basen verschoben: Eine Deletion oder Verdopplung in einer Wiederholung hat mehrere gleichwertige Lagen.
fn stuecke(sv: &Sv, k: i64, n: i64) -> Vec<Stueck> {
    let (s, e) = (sv.start + k, sv.end + k);
    match sv.art {
        Art::Del => vec![(1, s - 1, 1), (e + 1, n, 1)],
        Art::Dup => vec![(1, e, 1), (s, n, 1)],
        Art::Inv => vec![(1, s - 1, 1), (s, e, -1), (e + 1, n, 1)],
        // (0, 0, 0): fremde Sequenz
        Art::Ins => vec![(1, s - 1, 1), (0, 0, 0), (s, n, 1)],
        _ => vec![(1, s - 1, 1), (s, n, 1)],
    }
}

#[derive(PartialEq, Debug, Clone, Copy)]
enum Zustand {
    /// Dieselbe mRNA, bis auf fehlende UTR
    Heil,
    /// Protein gleich, mRNA aber anders oder anders gespleißt: beides vertretbar
    Offen,
    /// Protein geändert, Spleißverbindungen gleich
    Kodierend,
    /// Anders gespleißt, oder Anfang oder Ende des Transkripts fehlt
    Zerstoert,
}

/// Die mRNA auf dem veränderten Chromosom, wie die Zelle sie abliest: vom Beginn des Transkripts an,
/// am Donor hinaus, am nächsten Akzeptor wieder hinein, bis zum Ende des Transkripts. Als Stücke der
/// Referenz in Leserichtung (von > bis: Gegenrichtung) ab dem Anfang Nummer `ab`, dazu die Spleißverbindungen (Exonbase, Exonbase).
#[allow(clippy::type_complexity)]
fn mrna(tx: &Tx, st: &[Stueck], ab: usize) -> Option<(Vec<(i64, i64, i8)>, Vec<(i64, i64)>)> {
    let plus = tx.strand > 0;
    let mut st: Vec<Stueck> = st.to_vec();
    if !plus {
        st.reverse();
    }
    let mut ex = tx.exons.clone();
    ex.sort_unstable();
    // Fehlt nur ein Stück UTR ganz vorn oder ganz hinten, gilt die nächste Base, die im selben Exon noch dasteht.
    let steht = |p: &i64| st.iter().any(|x| x.2 > 0 && x.0 <= *p && *p <= x.1);
    let (e1, en) = (ex[0], ex[ex.len() - 1]);
    let (links, rechts) = ((e1.0..=e1.1).find(steht), (en.0..=en.1).rev().find(steht));
    let (anfang, ende) = if plus { (links?, rechts?) } else { (rechts?, links?) };
    if !plus {
        ex.reverse();
    }
    // Je Intron: letzte Base des Exons davor, erste Base des Exons danach, in Leserichtung.
    let paare: Vec<(i64, i64)> = ex.windows(2).map(|w| if plus { (w[0].1, w[1].0) } else { (w[0].0, w[1].1) }).collect();
    let d = i64::from(tx.strand);
    let mut anfaenge = 0;
    let (mut lies, mut im_exon, mut stuecke, mut naht, mut donor) = (false, true, Vec::new(), Vec::new(), 0);
    for (a, b, r) in st {
        if r == 0 {
            if lies && im_exon {
                stuecke.push((0, 0, 0));
            }
            continue;
        }
        let sinn = r > 0;
        // In Leserichtung des Transkripts von `von` nach `bis`
        let (von, bis) = if plus == sinn { (a, b) } else { (b, a) };
        if a > b {
            continue;
        }
        if !sinn {
            if lies && im_exon {
                stuecke.push((von, bis, -1));
            }
            continue;
        }
        let drin = |p: i64| (a..=b).contains(&p);
        let mut p = von;
        if !lies {
            if !drin(anfang) {
                continue;
            }
            anfaenge += 1;
            if anfaenge <= ab {
                continue;
            }
            (lies, p) = (true, anfang);
        }
        // Stellen dieses Stücks in Leserichtung: 0 Akzeptor, 1 Donor, 2 Ende
        let mut orte: Vec<(i64, u8)> = Vec::new();
        for &(x, y) in &paare {
            if drin(x + d) && drin(x + 2 * d) {
                orte.push((x, 1));
            }
            if drin(y - d) && drin(y - 2 * d) {
                orte.push((y, 0));
            }
        }
        if drin(ende) {
            orte.push((ende, 2));
        }
        orte.retain(|o| (o.0 - p) * d >= -1);
        orte.sort_by_key(|o| (o.0 * d, o.1));
        for (o, was) in orte {
            match (was, im_exon) {
                (0, false) => (im_exon, p) = (true, {
                    naht.push((donor, o));
                    o
                }),
                (1, true) => {
                    if (o - p) * d >= 0 {
                        stuecke.push((p, o, 1));
                    }
                    (im_exon, donor) = (false, o);
                }
                (2, true) => {
                    stuecke.push((p, o, 1));
                    return Some((stuecke, naht));
                }
                _ => {}
            }
        }
        if im_exon && (bis - p) * d >= 0 {
            stuecke.push((p, bis, 1));
        }
    }
    None
}

/// Protein ab dem ersten Startcodon der mRNA, bei offenem Anfang ab der ersten kodierenden Base.
fn protein(tx: &Tx, seq: &[u8], stuecke: &[(i64, i64, i8)]) -> Option<Vec<u8>> {
    let (cs, ce) = tx.coding.filter(|_| tx.is_coding())?;
    let start = if tx.strand > 0 { cs } else { ce };
    let mut cds: Option<Vec<u8>> = None;
    for &(von, bis, r) in stuecke {
        if r == 0 {
            if let Some(c) = &mut cds {
                c.extend([b'N'; 50]);
            }
            continue;
        }
        // Auf dem Gegenstrang des Transkripts steht das Komplement.
        let komp = (tx.strand < 0) == (r > 0);
        let hol = |p: i64| if komp { crate::seq::comp(seq[p as usize - 1]) } else { seq[p as usize - 1] };
        let mut p = von;
        if cds.is_none() {
            if r < 0 || !(von.min(bis)..=von.max(bis)).contains(&start) {
                continue;
            }
            (cds, p) = (Some(Vec::new()), start);
        }
        let c = cds.as_mut()?;
        let d = if bis >= p { 1 } else { -1 };
        // Ein langes Intron muss nicht ganz gelesen werden: Nach 3.000 Basen kam längst ein Stopp.
        c.extend((0..=(bis - p).abs().min(200_000)).map(|k| hol(p + k * d)));
    }
    let cds = cds?;
    let ph = tx.start_phase.max(0) as usize;
    let p = crate::seq::CodonTable(tx.table).translate(cds.get((3 - ph) % 3..)?);
    let n = p.iter().position(|&x| x == b'*').map_or(p.len(), |i| i + 1);
    Some(p[..n].to_vec())
}

/// Der beste Zustand über beide Anfänge: Ist der Anfang des Transkripts verdoppelt, genügt eine heile Kopie.
fn zustand(tx: &Tx, seq: &[u8], st: &[Stueck]) -> Zustand {
    [0, 1].into_iter().map(|ab| zustand_ab(tx, seq, st, ab)).min_by_key(|z| *z as u8).unwrap_or(Zustand::Zerstoert)
}

fn zustand_ab(tx: &Tx, seq: &[u8], st: &[Stueck], ab: usize) -> Zustand {
    let n = seq.len() as i64;
    let (alt, naht) = mrna(tx, &[(1, n, 1)], 0).expect("unverändertes Transkript");
    let neu = mrna(tx, st, ab);
    let gleich = neu.as_ref().is_some_and(|x| x.1 == naht);
    // Kommt nichts Fremdes dazu? Jedes Stück der neuen mRNA liegt in Leserichtung hinter dem vorigen und in einem Exon.
    let sauber = neu.as_ref().is_some_and(|x| {
        let d = i64::from(tx.strand);
        x.0.iter().all(|&(a, b, r)| r == 1 && tx.exons.iter().any(|&(s, e)| s <= a.min(b) && a.max(b) <= e)) && x.0.windows(2).all(|w| (w[1].0 - w[0].1) * d > 0)
    });
    if !tx.is_coding() {
        return match (gleich, sauber) {
            (true, true) => Zustand::Heil,
            (true, false) => Zustand::Offen,
            _ => Zustand::Zerstoert,
        };
    }
    let Some((neu, _)) = neu else { return Zustand::Zerstoert };
    match (protein(tx, seq, &alt) == protein(tx, seq, &neu), gleich) {
        (true, true) if sauber => Zustand::Heil,
        (true, _) => Zustand::Offen,
        (false, true) => Zustand::Kodierend,
        _ => Zustand::Zerstoert,
    }
}

/// Leseraster einer Verdopplung ganzer Exons aus den Vorkommen aller Exons samt Spleißstellen:
/// Länge der zusätzlich gespleißten kodierenden Basen. None, wenn ein Exon nur zum Teil doppelt ist.
fn zusaetzlich(tx: &Tx, st: &[Stueck]) -> Option<i64> {
    let (cs, ce) = tx.coding.filter(|_| tx.is_coding())?;
    let mut summe = 0;
    for &(a, b, _) in st {
        for &(s, e) in &tx.exons {
            if e < a || s > b {
                continue;
            }
            if s - 2 < a.max(3) && a > 1 || e + 2 > b {
                return None;
            }
            summe += (e.min(ce) - s.max(cs) + 1).max(0);
        }
    }
    let einmal: i64 = tx.exons.iter().map(|&(s, e)| (e.min(ce) - s.max(cs) + 1).max(0)).sum();
    Some(summe - einmal)
}

/// Ereignisse mit Enden an Exongrenzen, am CDS, an den Transkriptenden und zufällig dazwischen.
fn simuliere(txs: &[Tx], n: i64, anzahl: usize, z: &mut Zufall) -> Vec<Sv> {
    let mut aus = Vec::with_capacity(anzahl);
    while aus.len() < anzahl {
        let t = &txs[z.bis(txs.len())];
        let punkt = |z: &mut Zufall| {
            let e = t.exons[z.bis(t.exons.len())];
            let i = t.exons[z.bis(t.exons.len())];
            let rand = if z.bis(2) == 0 { e.0 } else { i.1 };
            match z.bis(10) {
                0..5 => rand + z.bis(17) as i64 - 8,
                5 => t.coding.map_or(rand, |c| if z.bis(2) == 0 { c.0 } else { c.1 }) + z.bis(9) as i64 - 4,
                6 => (if z.bis(2) == 0 { t.start } else { t.end }) + z.bis(9) as i64 - 4,
                7 => (if z.bis(2) == 0 { t.start } else { t.end }) + z.bis(16_001) as i64 - 8_000,
                _ => t.start + z.bis((t.end - t.start + 1) as usize) as i64,
            }
        };
        let (mut a, mut b) = (punkt(z), punkt(z));
        if a > b {
            (a, b) = (b, a);
        }
        if a < 10 || b + 10 > n {
            continue;
        }
        let (art, name) = [(Art::Del, "deletion"), (Art::Dup, "duplication"), (Art::Inv, "inversion"), (Art::Ins, "insertion"), (Art::Bnd, "chromosome_breakpoint"), (Art::Del, "deletion"), (Art::Dup, "duplication")][z.bis(7)];
        let schnitt = matches!(art, Art::Ins | Art::Bnd);
        aus.push(Sv {
            art,
            start: a,
            end: if schnitt { a - 1 } else { b },
            laenge: (art == Art::Ins && z.bis(3) > 0).then(|| 50 + z.bis(300) as i64),
            ungenau: !schnitt && z.bis(5) == 0,
            partner: (art == Art::Bnd).then(|| (if z.bis(4) == 0 { "anderes" } else { "hier" }.to_string(), b)),
            name,
        });
    }
    aus
}

/// Prüft simulierte Strukturvarianten gegen das zusammengesetzte Chromosom und gegen den Gegenstrang.
/// Zählt je Prüfung, wie viele Paare aus Variante und Transkript geprüft und falsch sind.
pub fn pruefen(seq: &[u8], gtf: &str, chrom: &str, txs: Vec<Tx>, anzahl: usize, saat: u64, melde: &mut dyn FnMut(String)) -> BTreeMap<&'static str, (u64, u64)> {
    let n = seq.len() as i64;
    let gegen = gegenstrang(seq);
    let andere = gedreht(&gegen, gtf, chrom, &txs);
    let vars = simuliere(&txs, n, anzahl, &mut Zufall::new(saat));
    let idx = crate::index::Index::new(txs);
    let mut z: BTreeMap<&'static str, (u64, u64)> = BTreeMap::new();
    let hier = |c: &str| c == "hier";
    for sv in &vars {
        let v = als_var(sv, seq);
        let mut g = sv.clone();
        (g.start, g.end) = (n - sv.end + 1, n - sv.start + 1);
        g.partner = sv.partner.as_ref().map(|(c, p)| (c.clone(), n - p + 1));
        let gv = als_var(&g, &gegen);
        let (l, r) = v.as_ref().filter(|_| matches!(sv.art, Art::Del | Art::Dup)).map_or((0, 0), |v| crate::sv::spielraum(sv, v, seq));
        for ti in idx.near(sv.start, sv.end) {
            let tx = &idx.txs[ti];
            // Im Y sind die pseudoautosomalen Bereiche maskiert: Ohne Sequenz lässt sich nichts nachlesen.
            if tx.exons.iter().any(|&(s, e)| seq[s as usize - 1..e as usize].contains(&b'N')) {
                z.entry("ohne Sequenz (N), nicht geprüft").or_default().0 += 1;
                continue;
            }
            let x = ausgabe(tx, sv, v.as_ref(), seq, hier);
            let y = ausgabe(&andere[&tx.id], &g, gv.as_ref(), &gegen, hier);
            let mut zaehl = |was: &'static str, ok: bool, soll: String| {
                let e = z.entry(was).or_default();
                e.0 += 1;
                if !ok {
                    e.1 += 1;
                    melde(format!("{was}\t{:?}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{soll}", sv.art, sv.start, sv.end, sv.ungenau, sv.partner, tx.id_v(), tx.strand, x.as_ref().map_or("-".into(), |x| x.consequences.join("&"))));
                }
            };
            let form = |o: &Option<crate::csq::TxOut>| o.as_ref().map(|o| format!("{}|{:?}|{:?}|{:?}|{:?}|{:?}", o.consequences.join("&"), o.exon, o.intron, o.hgvsc, o.hgvsp, o.distance));
            zaehl("Gegenstrang", form(&x) == form(&y), form(&y).unwrap_or_default());
            let Some(o) = &x else { continue };
            if tx.has_frameshift_intron || tx.introns.iter().any(|i| i.1 - i.0 < 13) || o.distance.is_some() {
                continue;
            }
            let schwer = o.consequences.iter().any(|t| crate::annotate::impact(t) == "HIGH");
            let ganz = sv.end >= sv.start && sv.start <= tx.start && sv.end >= tx.end;
            if ganz {
                let soll = match sv.art {
                    Art::Del => "transcript_ablation",
                    Art::Dup => "transcript_amplification",
                    _ => "",
                };
                zaehl("ganzes Transkript", if soll.is_empty() { !schwer } else { o.consequences == [soll] }, soll.into());
                continue;
            }
            // Bei einem Bruchpunkt zählt das andere Ende: im selben Intron bleibt alles heil.
            let zst = if sv.art == Art::Bnd {
                let (c, p) = sv.partner.clone().unwrap_or_default();
                let (a, b) = (sv.end.min(p), sv.start.max(p));
                let trennt = |x: i64, y: i64| tx.exons.iter().any(|e| e.0 <= y && e.1 >= x);
                if c == "hier" && !trennt(a, b) && p >= tx.start && p <= tx.end { Zustand::Heil } else { Zustand::Zerstoert }
            } else {
                // Bei den gleichwertigen Lagen einer Deletion genügt eine, bei der alles steht.
                let lagen = (-l..=r).filter(|k| k.abs() <= 60).map(|k| zustand(tx, seq, &stuecke(sv, k, n)));
                let best = if sv.art == Art::Dup {
                    // Hier zählt die Lage, bei der die meisten Spleißstellen dastehen.
                    let naehte = |k: i64| mrna(tx, &stuecke(sv, k, n), 0).map_or(0, |x| x.1.len());
                    let k = (-l..=r).filter(|k| k.abs() <= 60).max_by_key(|&k| (naehte(k), -k.abs())).unwrap_or(0);
                    // Reicht eines der Stücke in irgendeiner Lage bis an das Ende des Transkripts, ist es dort fertig.
                    let fertig = (-l..=r).filter(|k| k.abs() <= 60 && if tx.strand > 0 { sv.end + k >= tx.end || sv.start <= tx.start && *k == 0 } else { sv.start + k <= tx.start || sv.end >= tx.end && *k == 0 }).map(|k| zustand(tx, seq, &stuecke(sv, k, n)));
                    let z = fertig.chain([zustand(tx, seq, &stuecke(sv, k, n))]).min_by_key(|z| *z as u8).unwrap_or(Zustand::Zerstoert);
                    // Nur im Intron, dicht an der Spleißstelle: Das entscheiden die Regeln für ausgeschriebene Einfügungen.
                    let am_rand = o.consequences.iter().any(|t| t.starts_with("splice_"));
                    // Beginnt das Stück genau mit dem Transkript, gibt es einen zweiten Anfang ohne eigenen Promotor.
                    let anfang = if tx.strand > 0 { sv.start == tx.start } else { sv.end == tx.end };
                    let grenze = tx.introns.iter().any(|i| i.0 == sv.start || i.1 == sv.end);
                    if z == Zustand::Heil && (am_rand || anfang) || z == Zustand::Kodierend && grenze || z == Zustand::Zerstoert && !tx.exons.iter().any(|e| e.0 <= sv.end + k && e.1 >= sv.start + k) { Zustand::Offen } else { z }
                } else {
                    lagen.min_by_key(|z| *z as u8).unwrap_or(Zustand::Zerstoert)
                };
                // Umgedreht kann an der Spleißstelle zufällig dasselbe stehen.
                let umgedreht = |p: i64| crate::seq::comp(seq[(sv.start + sv.end - p) as usize - 1]) == seq[p as usize - 1];
                let gleich = sv.art == Art::Inv
                    && tx.introns.iter().any(|i| i.0 <= sv.start && sv.end <= i.1)
                    && tx.introns.iter().flat_map(|i| [i.0, i.0 + 1, i.1 - 1, i.1]).filter(|p| (sv.start..=sv.end).contains(p)).all(umgedreht);
                // Ohne Stoppcodon am Ende (auch in Mitochondrien) sagt ein gleiches Protein dort nichts.
                let offen = tx.cds_end_nf || tx.table == 2;
                if gleich && best == Zustand::Zerstoert || offen && best == Zustand::Heil { Zustand::Offen } else { best }
            };
            let wieder = l + r > 0;
            match zst {
                Zustand::Heil => zaehl("steht noch, also nicht HIGH", !schwer || (wieder && sv.art == Art::Del) || (sv.ungenau && o.consequences.contains(&"coding_sequence_variant")), format!("{zst:?}")),
                Zustand::Zerstoert => zaehl("zerstört, also HIGH", schwer || (sv.art == Art::Ins && o.consequences.iter().any(|t| t.starts_with("splice_"))), format!("{zst:?}")),
                Zustand::Offen => zaehl("nicht entscheidbar", true, String::new()),
                Zustand::Kodierend => {
                    // Die Änderung liegt im CDS oder dicht daneben; eine Aussage dazu muss dastehen.
                    let leer = o.consequences.iter().all(|t| matches!(*t, "intron_variant" | "upstream_gene_variant" | "downstream_gene_variant"));
                    zaehl("im CDS", !leer, format!("{zst:?}"));
                }
            }
            if sv.art == Art::Dup && !sv.ungenau {
                let (cs, ce) = tx.coding.unwrap_or((0, 0));
                // Genau an der Grenze eines Introns ist offen, welche der beiden Spleißstellen gilt.
                let grenze = tx.introns.iter().any(|i| i.0 == sv.start || i.1 == sv.end);
                if let Some(d) = zusaetzlich(tx, &stuecke(sv, 0, n)).filter(|&d| !grenze && d > 0 && sv.start > cs && sv.end < ce) {
                    let raster = o.consequences.contains(&"frameshift_variant");
                    let gleich = o.consequences.contains(&"inframe_insertion");
                    if raster || gleich {
                        zaehl("Leseraster ganzer verdoppelter Exons", raster == (d % 3 != 0) && gleich == (d % 3 == 0), format!("{d} Basen"));
                    } else {
                        zaehl("Leseraster nicht angegeben", true, String::new());
                    }
                }
            }
        }
    }
    z
}
