//! Varianten im selben Codon auf demselben Haplotyp (INFO/HCSQ).
//!
//! VEP bewertet jede Variante für sich. Liegen zwei SNVs eines Menschen im
//! selben Codon auf demselben Chromosom (homozygot oder gleich phasiert), ist
//! die tatsächliche Aminosäure die des gemeinsamen Codons; die Einzelangaben in
//! CSQ sind dann falsch (Beispiel HG002, GIAB v4.2.1: 26 sichere Fälle auf
//! MANE-Transkripten). anno-wgs schreibt dafür zusätzlich INFO/HCSQ; CSQ bleibt
//! wie VEP. Jede Probe der Datei (Feld Sample, 1-basiert); Haplotyp aus GT (`|`, oder `/` mit gleicher
//! PS wie bei GIAB). Nur SNVs, nur Codons innerhalb eines Exons-Blocks von
//! Zeilen (Codons über eine Exongrenze mit Partner jenseits des Introns fehlen).
//! Abschaltbar mit `ANNO_HAPLOTYP=0`.

use crate::index::Index;
use crate::seq::{comp, seq3, CodonTable};
use crate::tx::Seg;
use std::collections::BTreeMap;

pub const HCSQ_FIELDS: &str = "Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp";

pub fn schalter() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HAPLOTYP").map(|v| v != "0").unwrap_or(true))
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

/// Hängt INFO/HCSQ an die Zeilen eines Blocks (gleiches Chromosom, sortiert).
pub fn anhaengen(idx: &Index, zeilen: &mut [String]) -> u64 {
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
    let mut n = 0u64;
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
            if auf.len() < 2 {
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
