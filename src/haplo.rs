//! Varianten im selben Codon auf demselben Haplotyp (INFO/HCSQ).
//!
//! VEP bewertet jede Variante für sich. Liegen zwei SNVs eines Menschen im
//! selben Codon auf demselben Chromosom (homozygot oder gleich phasiert), ist
//! die tatsächliche Aminosäure die des gemeinsamen Codons; die Einzelangaben in
//! CSQ sind dann falsch (Beispiel HG002, GIAB v4.2.1: 26 sichere Fälle auf
//! MANE-Transkripten). anno-wgs schreibt dafür zusätzlich INFO/HCSQ; CSQ bleibt
//! wie VEP. Jede Probe der Datei (Feld Sample, 1-basiert); Haplotyp aus GT (`|`, oder `/` mit gleicher
//! PS wie bei GIAB). Abschaltbar mit `ANNO_HAPLOTYP=0`.
//!
//! Ist im Codon ein Indel oder MNV dabei, wird aus allen Varianten der Gruppe das
//! gemeinsame Allel gebildet und wie eine einzelne Variante nach den VEP-Regeln
//! bewertet (`mit_indels`). `ANNO_HCSQ_INDEL=0`: nur SNVs wie bisher. Gruppen mit
//! Indel oder MNV brauchen alle Teile in einem Exon.
//!
//! Verschiebt ein Indel das Leseraster und ein späteres auf demselben Haplotyp stellt es
//! wieder her, gehören beide und alles dazwischen zusammen, auch in verschiedenen Codons
//! (`ANNO_HCSQ_RASTER=0`: nur gemeinsame Codons). HGDP+1KG chr21 und chr22: 340 von 346
//! Haplotypen mit mindestens zwei Rasterverschiebungen in einem Transkript heben sich auf.

use crate::csq::{Ctx, Regeln, Var};
use crate::index::Index;
use crate::seq::{comp, seq3, CodonTable};
use crate::tx::Seg;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

pub const HCSQ_FIELDS: &str = "Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp";

pub fn schalter() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HAPLOTYP").map(|v| v != "0").unwrap_or(true))
}

/// Schalter `ANNO_HCSQ_INDEL=0`: HCSQ nur aus SNVs wie vorher.
pub fn schalter_indel() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HCSQ_INDEL").map(|v| v != "0").unwrap_or(true))
}

/// Schalter `ANNO_HCSQ_RASTER=0`: Rasterverschiebungen nur im selben Codon verbinden.
pub fn schalter_raster() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HCSQ_RASTER").map(|v| v != "0").unwrap_or(true))
}

/// So weit (Basen) darf die nächste Rasterverschiebung entfernt sein. In HGDP+1KG chr21
/// und chr22 liegen alle aufhebenden Partner höchstens 25 Basen auseinander.
pub const RASTER_WEITE: i64 = 100;
/// Dasselbe zwischen ganzen Zeilen: POS und REF können um eine Base neben der Änderung liegen.
const RASTER_ZEILEN: i64 = RASTER_WEITE + 2;

/// Hat die Zeile ein Allel, das das Leseraster verschieben kann?
fn raster_zeile(r: &str, a: &str) -> bool {
    a.split(',').any(|x| !x.starts_with(['<', '*', '.']) && (x.len() as i64 - r.len() as i64) % 3 != 0)
}

/// Darf ein Block vor einer Zeile an `naechste` enden? Nur wenn keine Variante des
/// Blocks mit ihr im selben Codon liegen kann (HCSQ braucht alle Partner). Mit Indels
/// zählt das Ende des REF-Allels, nicht nur der Anfang der letzten Zeile.
pub fn block_ende(block: &[String], naechste: i64) -> bool {
    let anfang = |l: &str| l.split('\t').nth(1).and_then(|x| x.parse::<i64>().ok()).unwrap_or(0);
    let letzte = block.last().map(|l| anfang(l)).unwrap_or(0);
    if naechste <= letzte + 2 {
        return false;
    }
    !schalter_indel()
        || block.iter().all(|l| {
            let mut f = l.split('\t').skip(3);
            let (r, a) = (f.next().unwrap_or(""), f.next().unwrap_or(""));
            let weite = if schalter_raster() && raster_zeile(r, a) { RASTER_ZEILEN } else { 2 };
            naechste > anfang(l) + (r.len() as i64 - 1).max(0) + weite
        })
}

/// Ein SNV-Allel einer Zeile mit seiner Lage auf den beiden Haplotypen.
#[derive(Clone, Debug)]
struct Snv {
    zeile: usize,
    /// Probe (0-basiert, Reihenfolge der Spalten).
    probe: usize,
    pos: i64,
    alt: u8,
    /// Alt-Allel auf Haplotyp 0 / 1.
    hap: [bool; 2],
    /// Phasenblock (None: homozygot, passt zu jedem Block).
    ps: Option<String>,
}

/// GT und PS einer Probe; None wenn nicht lesbar.
fn genotyp(keys: &[&str], smp: &str) -> Option<(Vec<usize>, bool, Option<String>)> {
    let vals: Vec<&str> = smp.split(':').collect();
    let gi = keys.iter().position(|k| *k == "GT")?;
    let gt = *vals.get(gi)?;
    let phased = gt.contains('|');
    let al: Option<Vec<usize>> = gt.split(['|', '/']).map(|x| x.parse::<usize>().ok()).collect();
    let al = al?;
    let ps = keys.iter().position(|k| *k == "PS").and_then(|i| vals.get(i)).filter(|v| **v != ".").map(|v| v.to_string());
    Some((al, phased, ps))
}

fn snvs(zeilen: &[String]) -> Vec<Snv> {
    let mut out = Vec::new();
    for (zi, l) in zeilen.iter().enumerate() {
        let t: Vec<&str> = l.split('\t').collect();
        if t.len() < 10 || t[3].len() != 1 {
            continue;
        }
        let Ok(pos) = t[1].parse::<i64>() else { continue };
        let alts: Vec<Option<u8>> = t[4]
            .split(',')
            .map(|a| {
                let b = a.as_bytes();
                (b.len() == 1 && b"ACGT".contains(&b[0].to_ascii_uppercase())).then(|| b[0].to_ascii_uppercase())
            })
            .collect();
        if alts.iter().all(|a| a.is_none()) {
            continue;
        }
        let keys: Vec<&str> = t[8].split(':').collect();
        for (probe, smp) in t[9..].iter().enumerate() {
            let Some((al, phased, ps)) = genotyp(&keys, smp) else { continue };
            if al.len() != 2 {
                continue;
            }
            for (ai, alt) in alts.iter().enumerate() {
                let Some(alt) = *alt else { continue };
                let k = ai + 1;
                let hap = [al[0] == k, al[1] == k];
                if !hap[0] && !hap[1] {
                    continue;
                }
                let hom = hap[0] && hap[1];
                // Unphasiert heterozygot: Haplotyp unbekannt, nicht kombinierbar.
                if !hom && !phased && ps.is_none() {
                    continue;
                }
                let blk = if hom { None } else { Some(ps.clone().unwrap_or_else(|| "|".into())) };
                out.push(Snv { zeile: zi, probe, pos, alt, hap, ps: blk });
            }
        }
    }
    out
}

/// Ein ersetztes Stück der Referenz: [von, bis) genomisch, 1-basiert; Einfügung: von == bis,
/// eingefügt vor der Base `von`.
type Stueck = (i64, i64, Vec<u8>);

/// Ein Allel einer Zeile, zerlegt in seine wirklichen Änderungen.
struct Allel {
    zeile: usize,
    nr: usize,
    pos: i64,
    snv: bool,
    stuecke: Vec<Stueck>,
}

impl Allel {
    /// Um wie viele Basen das Allel das Leseraster verschiebt (0, 1 oder 2).
    fn raster(&self) -> i64 {
        self.stuecke.iter().map(|(von, bis, neu)| neu.len() as i64 - (bis - von)).sum::<i64>().rem_euclid(3)
    }
}

/// Abschnitte [von, bis) zwischen einer Rasterverschiebung und der, die das Raster wieder
/// herstellt. `raster`: (von, bis, Verschiebung, ganz im Exon, Phasenblock), in Leserichtung.
fn raster_abschnitte(raster: &[(i64, i64, i64, bool, Option<&String>)]) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    let mut offen: Option<(i64, i64, i64, Option<&String>)> = None;
    for &(von, bis, d, ganz, ps) in raster {
        // Ein Stück über den Exonrand, eine zu große Lücke oder ein anderer Phasenblock:
        // Wirkung auf das Raster unbekannt, neu beginnen.
        let passt = |o: &(i64, i64, i64, Option<&String>)| von - o.1 <= RASTER_WEITE && o.0 - bis <= RASTER_WEITE && (o.3.is_none() || ps.is_none() || o.3 == ps);
        if !ganz {
            offen = None;
            continue;
        }
        let (a, e, x, b) = offen.take().filter(passt).unwrap_or((von, bis, 0, ps));
        let x = (x + d) % 3;
        if x == 0 {
            out.push((a.min(von), e.max(bis)));
        } else {
            offen = Some((a.min(von), e.max(bis), x, b.or(ps)));
        }
    }
    out
}

fn allele(zi: usize, t: &[&str]) -> Vec<Allel> {
    let Ok(pos) = t[1].parse::<i64>() else { return vec![] };
    let r = t[3].as_bytes();
    let gut = |x: &[u8]| !x.is_empty() && x.iter().all(|c| b"ACGT".contains(&c.to_ascii_uppercase()));
    if !gut(r) {
        return vec![];
    }
    let mut out = Vec::new();
    for (ai, a) in t[4].split(',').enumerate() {
        if !gut(a.as_bytes()) {
            continue;
        }
        let mut v = Var::from_vcf(pos, r, a.as_bytes());
        v.minimise();
        if v.r.is_empty() && v.a.is_empty() {
            continue;
        }
        let stuecke: Vec<Stueck> = if v.r.len() == v.a.len() {
            // MNV: unveränderte Basen dazwischen gehören nicht zur Variante.
            (0..v.r.len()).filter(|&i| v.r[i] != v.a[i]).map(|i| (v.start + i as i64, v.start + i as i64 + 1, vec![v.a[i]])).collect()
        } else {
            vec![(v.start, v.start + v.r.len() as i64, v.a.clone())]
        };
        let snv = r.len() == 1 && a.len() == 1;
        out.push(Allel { zeile: zi, nr: ai + 1, pos, snv, stuecke });
    }
    out
}

/// Berührte Codon-Bereiche, ob das Allel ganz im kodierenden Teil eines Exons liegt und
/// ob es ihn überhaupt berührt (auch eine Einfügung genau zwischen zwei Codons).
type Lage = (Vec<(i64, i64)>, bool, bool);

/// Codons (0-basiert, Bereiche), die ein Allel in einem Transkript berührt, und ob es
/// ganz im kodierenden Teil eines Exons liegt. Eine Einfügung genau zwischen zwei
/// Codons berührt keines.
fn beruehrt(tx: &crate::tx::Tx, a: &Allel) -> Lage {
    let ph = tx.start_phase.max(0);
    let (mut c, mut ganz, mut cds_da) = (Vec::new(), true, false);
    for (von, bis, _) in &a.stuecke {
        if von == bis {
            let cds = |g: i64| match tx.genomic2cds(g, g).as_slice() {
                [Seg::Coord(x, _)] => Some(x - 1 + ph),
                _ => None,
            };
            // x: Base davor, y: Base danach in Leserichtung des Transkripts.
            let (x, y) = if tx.strand < 0 { (cds(*von), cds(von - 1)) } else { (cds(von - 1), cds(*von)) };
            match (x, y) {
                (Some(x), Some(y)) if y == x + 1 => {
                    cds_da = true;
                    if y % 3 != 0 {
                        c.push((x / 3, x / 3));
                    }
                }
                (None, None) => {}
                (x, y) => {
                    // Am Rand eines Exons oder der CDS.
                    (ganz, cds_da) = (false, true);
                    c.extend(x.filter(|x| x % 3 != 2).map(|x| (x / 3, x / 3)));
                    c.extend(y.filter(|y| y % 3 != 0).map(|y| (y / 3, y / 3)));
                }
            }
        } else {
            let seg = tx.genomic2cds(*von, bis - 1);
            ganz &= matches!(seg.as_slice(), [Seg::Coord(..)]);
            for s in seg {
                if let Seg::Coord(x, y) = s {
                    cds_da = true;
                    c.push(((x - 1 + ph) / 3, (y - 1 + ph) / 3));
                }
            }
        }
    }
    (c, ganz, cds_da)
}

/// Codon eines Haplotyps einer Probe: (Transkript, Codon, Probe, Haplotyp).
type Ort = (usize, i64, usize, usize);

/// Gemeinsame Folgen für Gruppen mit mindestens einem Indel oder MNV. Liefert die Einträge
/// je Zeile und die Codons, für die die reine SNV-Angabe nicht mehr gilt.
fn mit_indels(idx: &Index, seq: &[u8], regeln: Regeln, zeilen: &[String], eintraege: &mut BTreeMap<usize, Vec<String>>) -> (u64, HashSet<Ort>) {
    let mut ersetzt: HashSet<Ort> = HashSet::new();
    let mut n = 0u64;
    // Anfang und letzte REF-Base je Zeile, dazu das längste REF im Block.
    let mut lage: Vec<(i64, i64)> = Vec::with_capacity(zeilen.len());
    // Zeilen, die das Leseraster verschieben können.
    let mut raster: Vec<bool> = Vec::with_capacity(zeilen.len());
    let mut kern: Vec<usize> = Vec::new();
    for (zi, l) in zeilen.iter().enumerate() {
        let mut f = l.split('\t');
        let pos = f.nth(1).and_then(|x| x.parse::<i64>().ok()).unwrap_or(0);
        let r = f.nth(1).unwrap_or("");
        let a = f.next().unwrap_or("");
        lage.push((pos, pos + r.len().max(1) as i64 - 1));
        raster.push(schalter_raster() && raster_zeile(r, a));
        if r.len() > 1 || a.split(',').any(|x| x.len() > 1 && !x.starts_with(['<', '*'])) {
            kern.push(zi);
        }
    }
    let laengstes = lage.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
    let mut fertig: HashSet<usize> = HashSet::new();
    for zi in kern {
        if fertig.contains(&zi) {
            continue;
        }
        // Alle Zeilen, die über höchstens zwei Basen Abstand zusammenhängen, dazu
        // Rasterverschiebungen bis RASTER_WEITE und alles dazwischen.
        let (mut lo, mut hi) = lage[zi];
        let mut rl = if raster[zi] { Some(lage[zi]) } else { None };
        let mut z: BTreeSet<usize> = BTreeSet::from([zi]);
        loop {
            let vorher = z.len();
            let weite = if rl.is_some() { RASTER_ZEILEN } else { 3 };
            let von = lage.partition_point(|x| x.0 < lo - weite - laengstes);
            for (k, x) in lage.iter().enumerate().skip(von).take_while(|(_, x)| x.0 <= hi + weite) {
                let nah = x.0 <= hi + 3 && x.1 >= lo - 3;
                if nah || (raster[k] && rl.is_some_and(|(a, b)| x.0 <= b + RASTER_ZEILEN && x.1 >= a - RASTER_ZEILEN)) {
                    z.insert(k);
                    if raster[k] {
                        rl = Some(rl.map_or(*x, |(a, b)| (a.min(x.0), b.max(x.1))));
                    }
                }
            }
            for k in &z {
                lo = lo.min(lage[*k].0);
                hi = hi.max(lage[*k].1);
            }
            if z.len() == vorher {
                break;
            }
        }
        fertig.extend(z.iter().copied());
        if z.len() < 2 {
            continue;
        }
        let tis: Vec<usize> = idx.near(lo, hi + 1).into_iter().filter(|&ti| !idx.txs[ti].translateable.is_empty()).collect();
        if tis.is_empty() {
            continue;
        }
        let felder: Vec<(usize, Vec<&str>)> = z.iter().map(|&k| (k, zeilen[k].split('\t').collect::<Vec<_>>())).filter(|(_, t)| t.len() >= 10).collect();
        let al: Vec<Allel> = felder.iter().flat_map(|(k, t)| allele(*k, t)).collect();
        let lagen: Vec<Vec<Lage>> = tis.iter().map(|&ti| al.iter().map(|a| beruehrt(&idx.txs[ti], a)).collect()).collect();
        // Transkripte, in denen ein Indel oder MNV ein Codon berührt.
        let aktiv: Vec<usize> = (0..tis.len()).filter(|&j| al.iter().zip(&lagen[j]).any(|(a, b)| !a.snv && (!b.0.is_empty() || (b.2 && schalter_raster() && a.raster() != 0)))).collect();
        if aktiv.is_empty() {
            continue;
        }
        let keys: Vec<Vec<&str>> = felder.iter().map(|(_, t)| t[8].split(':').collect()).collect();
        let proben = felder.iter().map(|(_, t)| t.len() - 9).min().unwrap_or(0);
        let mut texte: HashMap<(usize, Vec<usize>), Option<String>> = HashMap::new();
        for probe in 0..proben {
            // Träger je Haplotyp: Allel und Phasenblock (None: homozygot).
            let mut tr: [Vec<(usize, Option<String>)>; 2] = [vec![], vec![]];
            for ((k, t), ks) in felder.iter().zip(&keys) {
                let Some((g, phased, ps)) = genotyp(ks, t[9 + probe]) else { continue };
                if g.len() != 2 || (g[0] == 0 && g[1] == 0) {
                    continue;
                }
                for (ai, a) in al.iter().enumerate().filter(|(_, a)| a.zeile == *k) {
                    let hap = [g[0] == a.nr, g[1] == a.nr];
                    let hom = hap[0] && hap[1];
                    if !hom && !phased && ps.is_none() {
                        continue;
                    }
                    let blk = if hom { None } else { Some(ps.clone().unwrap_or_else(|| "|".into())) };
                    for h in 0..2 {
                        if hap[h] {
                            tr[h].push((ai, blk.clone()));
                        }
                    }
                }
            }
            for (h, traeger) in tr.iter().enumerate() {
                if traeger.len() < 2 || traeger.iter().all(|(a, _)| al[*a].snv) {
                    continue;
                }
                for &j in &aktiv {
                    let ti = tis[j];
                    let codons = |a: usize| &lagen[j][a].0;
                    // Abschnitte mit verschobenem Leseraster, das am Ende wieder stimmt.
                    let abschnitte = if schalter_raster() {
                        let mut v: Vec<(i64, i64, i64, bool, Option<&String>)> = traeger
                            .iter()
                            .filter(|(a, _)| al[*a].raster() != 0 && lagen[j][*a].2)
                            .map(|(a, ps)| (al[*a].stuecke[0].0, al[*a].stuecke[0].1, al[*a].raster(), lagen[j][*a].1, ps.as_ref()))
                            .collect();
                        v.sort_by_key(|x| (x.0, x.1));
                        // In Leserichtung: eine Verschiebung wirkt nur auf das, was danach kommt.
                        if idx.txs[ti].strand < 0 {
                            v.reverse();
                        }
                        raster_abschnitte(&v)
                    } else {
                        vec![]
                    };
                    let im = |a: usize, (lo, hi): (i64, i64)| {
                        lagen[j][a].2 && al[a].stuecke.iter().any(|(v, b, _)| if v == b { (lo < *v && *v < hi) || ((lo == *v || hi == *v) && al[a].raster() != 0) } else { *v < hi && *b > lo })
                    };
                    // Zusammenhängende Gruppen über gemeinsame Codons oder Abschnitte.
                    let mut offen: Vec<usize> = (0..traeger.len()).filter(|&i| !codons(traeger[i].0).is_empty() || abschnitte.iter().any(|&x| im(traeger[i].0, x))).collect();
                    while let Some(erster) = offen.pop() {
                        let mut gr = vec![erster];
                        let mut i = 0;
                        while i < gr.len() {
                            let c = codons(traeger[gr[i]].0);
                            offen.retain(|&o| {
                                let nah = codons(traeger[o].0).iter().any(|x| c.iter().any(|y| x.0 <= y.1 && y.0 <= x.1))
                                    || abschnitte.iter().any(|&x| im(traeger[o].0, x) && im(traeger[gr[i]].0, x));
                                if nah {
                                    gr.push(o);
                                }
                                !nah
                            });
                            i += 1;
                        }
                        if gr.len() < 2 || gr.iter().all(|&g| al[traeger[g].0].snv) {
                            continue;
                        }
                        // Verschiedene Phasenblöcke: Lage zueinander unbekannt.
                        let mut bl = gr.iter().filter_map(|&g| traeger[g].1.as_ref());
                        if let Some(b0) = bl.next() {
                            if bl.any(|b| b != b0) {
                                continue;
                            }
                        }
                        let mut gl: Vec<usize> = gr.iter().map(|&g| traeger[g].0).collect();
                        gl.sort_unstable();
                        for &a in &gl {
                            for (x, y) in codons(a) {
                                ersetzt.extend((*x..=*y).map(|c| (ti, c, probe, h)));
                            }
                        }
                        if gl.iter().any(|&a| !lagen[j][a].1) {
                            continue;
                        }
                        let text = texte
                            .entry((ti, gl.clone()))
                            .or_insert_with(|| gemeinsam(&idx.txs[ti], seq, regeln, &gl.iter().map(|&a| &al[a]).collect::<Vec<_>>()));
                        let Some(text) = text else { continue };
                        let pos: Vec<String> = gl.iter().map(|&a| al[a].pos.to_string()).collect();
                        let e = format!("{}|{}|{}|{}|{}", idx.txs[ti].id_v(), probe + 1, h + 1, pos.join("&"), text);
                        n += 1;
                        for &a in &gl {
                            let ent = eintraege.entry(al[a].zeile).or_default();
                            if !ent.contains(&e) {
                                ent.push(e.clone());
                            }
                        }
                    }
                }
            }
        }
    }
    (n, ersetzt)
}

/// Codons|Amino_acids|Consequence|HGVSp des gemeinsamen Allels; None, wenn die Teile
/// einander widersprechen (Überlappung) oder ein Intron dazwischen liegt.
fn gemeinsam(tx: &crate::tx::Tx, seq: &[u8], regeln: Regeln, gl: &[&Allel]) -> Option<String> {
    let mut st: Vec<&Stueck> = gl.iter().flat_map(|a| &a.stuecke).collect();
    st.sort_by_key(|s| (s.0, s.1));
    // Überlappende Stücke oder zwei Einfügungen an derselben Stelle.
    if st.windows(2).any(|w| w[1].0 < w[0].1 || (w[0].0 == w[0].1 && w[1].0 == w[1].1 && w[0].0 == w[1].0)) {
        return None;
    }
    let (lo, hi) = (st[0].0, st.iter().map(|s| s.1).max()?);
    if hi > lo && !matches!(tx.genomic2cds(lo, hi - 1).as_slice(), [Seg::Coord(..)]) {
        return None;
    }
    let r = seq.get((lo - 1) as usize..(hi - 1) as usize)?.to_ascii_uppercase();
    let (mut a, mut g) = (Vec::new(), lo);
    for (von, bis, neu) in st {
        a.extend_from_slice(&r[(g - lo) as usize..(von - lo) as usize]);
        a.extend_from_slice(neu);
        g = *bis;
    }
    let mut v = Var { start: lo, end: hi - 1, r, a };
    v.minimise();
    if v.r.is_empty() && v.a.is_empty() {
        // Die Varianten heben einander auf: dieselbe Sequenz wie die Referenz.
        return Some(format!("||no_sequence_alteration|{}:p.=", tx.protein_id));
    }
    let o = Ctx::new(tx, &v, regeln).output(Some(seq));
    let f = |x: &Option<String>| x.as_deref().filter(|x| *x != "-").unwrap_or("").to_string();
    let mut p = f(&o.hgvsp);
    let aas = f(&o.amino_acids);
    if let (true, Some((x, y))) = (p.ends_with('=') && aas.len() > 1 && !aas.contains('/'), o.prot_pos.as_deref().and_then(|x| x.split_once('-'))) {
        // VEP schreibt mehrere gleich gebliebene Aminosäuren als "p.AlaLeu338="; HGVS nennt
        // Anfang und Ende: "p.Ala337_Leu338=".
        let b = aas.as_bytes();
        p = format!("{}:p.{}{x}_{}{y}=", tx.protein_id, seq3(&b[..1]), seq3(&b[b.len() - 1..]));
    }
    Some(format!("{}|{aas}|{}|{p}", f(&o.codons), o.consequences.join("&")))
}

/// Hängt INFO/HCSQ an die Zeilen eines Blocks (gleiches Chromosom, sortiert), nur aus SNVs.
pub fn anhaengen(idx: &Index, zeilen: &mut [String]) -> u64 {
    anhaengen_mit(idx, None, zeilen)
}

/// Wie `anhaengen`; mit Chromosom-Sequenz und Regeln auch für Indels und MNVs.
pub fn anhaengen_mit(idx: &Index, seq: Option<(&[u8], Regeln)>, zeilen: &mut [String]) -> u64 {
    if !schalter() {
        return 0;
    }
    let s = snvs(zeilen);
    // Gruppen je (Transkript, Codon).
    let mut gruppen: BTreeMap<(usize, i64), Vec<usize>> = BTreeMap::new();
    for (si, v) in s.iter().enumerate() {
        for ti in idx.near(v.pos, v.pos) {
            let tx = &idx.txs[ti];
            if tx.translateable.is_empty() {
                continue;
            }
            if let [Seg::Coord(c, _)] = tx.genomic2cds(v.pos, v.pos).as_slice() {
                let i = c - 1 + tx.start_phase.max(0);
                gruppen.entry((ti, i / 3)).or_default().push(si);
            }
        }
    }
    let mut eintraege: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    let (mut n, ersetzt) = match seq {
        Some((seq, regeln)) if schalter_indel() => mit_indels(idx, seq, regeln, zeilen, &mut eintraege),
        _ => (0, HashSet::new()),
    };
    for ((ti, k), mitglieder) in gruppen {
        if mitglieder.len() < 2 {
            continue;
        }
        let tx = &idx.txs[ti];
        let mut proben: Vec<usize> = mitglieder.iter().map(|&i| s[i].probe).collect();
        proben.sort_unstable();
        proben.dedup();
        for (probe, h) in proben.into_iter().flat_map(|p| [(p, 0), (p, 1)]) {
            let auf: Vec<&Snv> = mitglieder.iter().map(|&i| &s[i]).filter(|v| v.probe == probe && v.hap[h]).collect();
            if auf.len() < 2 || ersetzt.contains(&(ti, k, probe, h)) {
                continue;
            }
            // Zwei ALT an derselben Position auf einem Haplotyp (aufgeteilte
            // mehrallelische Stelle, widersprüchlich): keine Angabe.
            if auf.iter().enumerate().any(|(i, v)| auf[..i].iter().any(|w| w.pos == v.pos)) {
                continue;
            }
            // Alle phasierten Mitglieder im selben Block.
            let mut bl = auf.iter().filter_map(|v| v.ps.as_ref());
            if let Some(b0) = bl.next() {
                if bl.any(|b| b != b0) {
                    continue;
                }
            }
            let o = (k * 3) as usize;
            let Some(rc) = tx.translateable.get(o..o + 3) else { continue };
            let mut ac = rc.to_vec();
            let mut geaendert = [false; 3];
            for v in &auf {
                let Some(Seg::Coord(c, _)) = tx.genomic2cds(v.pos, v.pos).first().cloned() else { continue };
                let j = (c - 1 + tx.start_phase.max(0)) as usize - o;
                ac[j] = if tx.strand < 0 { comp(v.alt) } else { v.alt };
                geaendert[j] = true;
            }
            let tab = CodonTable(tx.table);
            let (ra, aa) = (tab.codon(rc), tab.codon(&ac));
            let nr = k + 1;
            let erstes = k == 0 && !tx.cds_start_nf;
            // Ein erhaltener Start bleibt Met, auch wenn er nicht ATG ist.
            let (ra, aa) = if erstes && tab.is_start(rc) && tab.is_start(&ac) { (b'M', b'M') } else { (ra, aa) };
            let folge = if erstes && tab.is_start(rc) && !tab.is_start(&ac) {
                "start_lost"
            } else if erstes && tab.is_start(rc) {
                "start_retained_variant"
            } else if ra == b'*' && aa == b'*' {
                "stop_retained_variant"
            } else if ra == b'*' {
                "stop_lost"
            } else if aa == b'*' {
                "stop_gained"
            } else if ra == aa {
                "synonymous_variant"
            } else {
                "missense_variant"
            };
            let r3 = if ra == b'*' { "Ter".to_string() } else { seq3(&[ra]) };
            let a3 = if aa == b'*' { "Ter".to_string() } else { seq3(&[aa]) };
            let hgvsp = if folge == "start_lost" {
                format!("{}:p.Met1?", tx.protein_id)
            } else if ra == aa {
                format!("{}:p.{r3}{nr}=", tx.protein_id)
            } else if folge == "stop_lost" {
                // Länge der Verlängerung hängt an der 3'-UTR; wie VEP ohne Zahl nur mit ?.
                format!("{}:p.Ter{nr}{a3}extTer?", tx.protein_id)
            } else {
                format!("{}:p.{r3}{nr}{a3}", tx.protein_id)
            };
            let fall = |c: &[u8]| -> String {
                c.iter().zip(geaendert).map(|(&b, g)| if g { b.to_ascii_uppercase() as char } else { b.to_ascii_lowercase() as char }).collect()
            };
            let pos: Vec<String> = auf.iter().map(|v| v.pos.to_string()).collect();
            let aas = if ra == aa { String::from_utf8_lossy(&[ra]).into_owned() } else { format!("{}/{}", ra as char, aa as char) };
            let e = format!("{}|{}|{}|{}|{}/{}|{}|{}|{}", tx.id_v(), probe + 1, h + 1, pos.join("&"), fall(rc), fall(&ac), aas, folge, hgvsp);
            n += 1;
            for v in &auf {
                let ent = eintraege.entry(v.zeile).or_default();
                if !ent.contains(&e) {
                    ent.push(e.clone());
                }
            }
        }
    }
    // Alte HCSQ an Zeilen ohne neue Angabe entfernen (sonst passte es nicht mehr).
    for (zi, l) in zeilen.iter_mut().enumerate() {
        if eintraege.contains_key(&zi) || !l.contains("HCSQ=") {
            continue;
        }
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        if t.len() < 8 {
            continue;
        }
        let rest: Vec<&str> = t[7].split(';').filter(|x| !x.starts_with("HCSQ=")).collect();
        let info = if rest.is_empty() { ".".to_string() } else { rest.join(";") };
        let mut o: Vec<&str> = t.clone();
        o[7] = &info;
        *l = o.join("\t");
    }
    for (zi, es) in eintraege {
        let l = &mut zeilen[zi];
        let t: Vec<&str> = l.splitn(9, '\t').collect();
        if t.len() < 8 {
            continue;
        }
        let alt: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("HCSQ=")).collect();
        let neu = if alt.is_empty() { format!("HCSQ={}", es.join(",")) } else { format!("{};HCSQ={}", alt.join(";"), es.join(",")) };
        let mut o = String::with_capacity(l.len() + 64);
        for (k, x) in t.iter().enumerate() {
            if k > 0 {
                o.push('\t');
            }
            o.push_str(if k == 7 { &neu } else { x });
        }
        *l = o;
    }
    n
}
