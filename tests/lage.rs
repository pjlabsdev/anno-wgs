//! Gleichwertige Lagen von Indels, Nummern bei unvollständigem Anfang und Folgen an Spleißstelle
//! und Stoppcodon: gegen die Lageprüfung und die Spiegelprobe aus `pruefung`, dazu bekannte Fälle.

use anno_wgs::csq::{Regeln, TxOut, Var};
use anno_wgs::lage::{ausgabe, links};
use anno_wgs::pruefung::{pruefe_g, simuliere_breit, spiegelprobe, Lage};
use anno_wgs::tx::{read_gtf, Tx};
use flate2::read::MultiGzDecoder;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::Read;
use std::path::Path;

fn entpackt(datei: &str) -> String {
    let mut s = String::new();
    MultiGzDecoder::new(File::open(datei).unwrap()).read_to_string(&mut s).unwrap();
    s
}

/// chr21 bis zum Ende des Ausschnitts, davor N.
fn ausschnitt() -> (Vec<u8>, Vec<Tx>, String) {
    let s = entpackt("tests/data/chr21_44.2-44.5M.fa.gz");
    let (kopf, rest) = s.split_once('\n').unwrap();
    let start: usize = kopf.split_once(':').unwrap().1.split('-').next().unwrap().parse().unwrap();
    let mut seq = vec![b'N'; start - 1];
    seq.extend(rest.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
    seq.extend([b'N'; 10_000]);
    let gtf = "tests/data/gencode39_ausschnitt.gtf.gz";
    let mut txs: Vec<Tx> = read_gtf(Path::new(gtf), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    txs.sort_by_key(|t| t.start);
    (seq, txs, entpackt(gtf))
}

fn kurz(pos: i64, r: &[u8], a: &[u8], seq: &[u8]) -> Var {
    let mut v = Var::from_vcf(pos, r, a);
    v.knapp();
    links(&mut v, seq);
    v
}

#[test]
fn namen_lagen_und_folgen_stimmen_am_genom() {
    let (seq, txs, _) = ausschnitt();
    let lagen: Vec<Lage> = txs.iter().map(Lage::new).collect();
    let mut z: BTreeMap<&str, usize> = BTreeMap::new();
    let mut fehler = Vec::new();
    for (pos, r, a) in simuliere_breit(&seq, &txs, 6000, 3) {
        let v = kurz(pos, &r, &a, &seq);
        let mut alle = vec![("HGVSg".to_string(), pruefe_g(&seq, &v, anno_wgs::hgvs::hgvsg(&seq, "chrom", &v).as_deref()))];
        for (t, l) in txs.iter().zip(&lagen).filter(|(t, _)| v.start <= t.end + 5000 && v.end >= t.start - 5000) {
            let o = ausgabe(t, &v, Regeln::V116, &seq);
            let mut b = l.pruefe(&seq, &v, o.hgvsc.as_deref());
            b.extend(l.pruefe_lage_gleichwertig(&seq, &v, &o));
            alle.push((format!("{} {:?} {:?}", t.id, o.consequences, o.hgvsc), b));
        }
        for (wo, bs) in alle {
            for b in bs {
                *z.entry(b.art).or_default() += 1;
                if let Some(f) = b.fehler {
                    fehler.push(format!("{pos} {} {} {wo} {}: {f}", String::from_utf8_lossy(&r), String::from_utf8_lossy(&a), b.art));
                }
            }
        }
    }
    assert!(fehler.is_empty(), "{} Fehler, etwa\n{}", fehler.len(), fehler[..fehler.len().min(5)].join("\n"));
    assert!(z.values().sum::<usize>() > 100_000, "zu wenig geprüft: {z:?}");
}

#[test]
fn gegenstrang_ergibt_dasselbe() {
    let (seq, txs, gtf) = ausschnitt();
    let var = simuliere_breit(&seq, &txs, 6000, 4);
    let mut faelle = Vec::new();
    let z = spiegelprobe(&seq, &gtf, "chr21", &txs, &var, Regeln::V116, &mut |x| faelle.push(x));
    assert!(faelle.is_empty(), "{} Fälle, etwa\n{}", faelle.len(), faelle[..faelle.len().min(5)].join("\n"));
    assert!(z["HGVSc"].0 > 20_000, "zu wenig geprüft: {z:?}");
}

/// Lange Verdopplungen, die in einem Exon enden (VEP verlängert sie am Genom bis zum Stoppcodon), und
/// die Mitochondrien-DNA mit CDS, die mitten im Codon enden.
#[test]
fn gegenstrang_lange_verdopplungen_und_chrm() {
    let (seq, txs, gtf) = ausschnitt();
    let mut var = Vec::new();
    for t in txs.iter().filter(|t| t.coding.is_some()) {
        for &(s, e) in &t.exons {
            for l in [31, 1000, 2001, 3244] {
                for bei in [s, s + (e - s) / 2, e - 1] {
                    let von = bei - l;
                    if von > 2 && !seq[von as usize - 1..bei as usize].contains(&b'N') {
                        var.push((von, seq[von as usize - 1..von as usize].to_vec(), seq[von as usize - 1..bei as usize].to_vec()));
                    }
                }
            }
        }
    }
    let mut faelle = Vec::new();
    let z = spiegelprobe(&seq, &gtf, "chr21", &txs, &var, Regeln::V116, &mut |x| faelle.push(x));
    assert!(z["HGVSc"].0 > 5_000, "zu wenig geprüft: {z:?}");
    let seq: Vec<u8> = entpackt("tests/data/chrM.fa.gz").lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.bytes()).collect();
    let gtf = entpackt("tests/data/gencode49_chrM.gtf.gz");
    let mut txs: Vec<Tx> = read_gtf(Path::new("tests/data/gencode49_chrM.gtf.gz"), &["chrM".to_string()]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    txs.sort_by_key(|t| t.start);
    let mut var = simuliere_breit(&seq, &txs, 6000, 4);
    var.push((9982, b"G".to_vec(), b"GAGGGT".to_vec()));
    // Rund um jedes CDS-Ende alle Verdopplungen und einige Einfügungen.
    for (c0, c1) in txs.iter().filter_map(|t| t.coding) {
        for p in (c0 - 8..=c0 + 8).chain(c1 - 8..=c1 + 8).filter(|p| *p > 10) {
            let r = seq[p as usize - 1..p as usize].to_vec();
            for l in 1..=8 {
                var.push((p, r.clone(), [&r[..], &seq[p as usize..p as usize + l]].concat()));
            }
            for x in ["A", "AA", "TAA", "GTGA", "CCCCC", "TTAGC"] {
                var.push((p, r.clone(), [&r[..], x.as_bytes()].concat()));
            }
        }
    }
    var.retain(|v| !v.1.contains(&b'N') && !v.2.contains(&b'N'));
    spiegelprobe(&seq, &gtf, "chrM", &txs, &var, Regeln::V116, &mut |x| faelle.push(x));
    assert!(faelle.is_empty(), "{} Fälle, etwa\n{}", faelle.len(), faelle[..faelle.len().min(5)].join("\n").chars().take(1500).collect::<String>());
}

/// Kleines Gen: 5'-UTR und Start in Exon 1, `CAG|gtgtgt…` am Donor, Stopp in Exon 2.
/// `phase` > 0: Das CDS beginnt mitten im Codon.
fn klein(anfang: &str, phase: usize) -> (Vec<u8>, Tx) {
    klein_mit(anfang, "GTGTGTAAGTCCTTCCTTCCTTCCTGACTTTTTTTTTTTTCAG", phase)
}

fn klein_mit(anfang: &str, intron: &str, phase: usize) -> (Vec<u8>, Tx) {
    klein_ende(anfang, intron, phase, "TAA")
}

/// `letztes`: das Codon nach dem CDS; nur als `TAA` steht es als Stoppcodon im GTF.
fn klein_ende(anfang: &str, intron: &str, phase: usize, letztes: &str) -> (Vec<u8>, Tx) {
    assert_eq!(intron.len(), 43);
    let seq = format!("{}{anfang}{intron}GCTGAATTC{letztes}GCTCCCCCCCC", "C".repeat(20));
    let e1 = (21, 20 + anfang.len());
    let e2 = (e1.1 + 44, e1.1 + 44 + 14);
    let g = format!("gene_id \"G1.1\"; transcript_id \"T1.1\"; gene_type \"protein_coding\"; gene_name \"G\"; transcript_type \"protein_coding\"; protein_id \"P1.1\";{}", if phase > 0 { " tag \"cds_start_NF\"; tag \"mRNA_start_NF\";" } else { "" });
    let cds1 = if phase > 0 { e1.0 } else { e1.0 + 2 };
    let l1 = e1.1 + 1 - cds1 - phase;
    let mut z = String::new();
    for (art, s, e, p) in [
        ("transcript", e1.0, e2.1, ".".to_string()),
        ("exon", e1.0, e1.1, ".".into()),
        ("CDS", cds1, e1.1, phase.to_string()),
        ("exon", e2.0, e2.1, ".".into()),
        ("CDS", e2.0, e2.0 + 8, ((3 - l1 % 3) % 3).to_string()),
        ("stop_codon", e2.0 + 9, e2.0 + 11, "0".into()),
    ].into_iter().filter(|x| x.0 != "stop_codon" || letztes == "TAA") {
        z += &format!("chr1\tTEST\t{art}\t{s}\t{e}\t.\t+\t{p}\t{g}\n");
    }
    // Tests laufen gleichzeitig: jeder Aufruf mit eigener Datei.
    static NR: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let nr = NR.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let datei = std::env::temp_dir().join(format!("anno-lage-{}-{nr}.gtf", std::process::id()));
    std::fs::write(&datei, z).unwrap();
    let t = read_gtf(&datei, &[]).unwrap().remove(0).build(seq.as_bytes());
    std::fs::remove_file(datei).unwrap();
    (seq.into_bytes(), t)
}

fn rechne(seq: &[u8], t: &Tx, pos: usize, r: &str, a: &str) -> TxOut {
    assert_eq!(&seq[pos - 1..pos - 1 + r.len()], r.as_bytes(), "REF passt nicht");
    ausgabe(t, &kurz(pos as i64, r.as_bytes(), a.as_bytes(), seq), Regeln::V116, seq)
}

#[test]
fn deletion_in_wiederholung_laesst_die_spleissstelle_stehen() {
    // Exon 1: 21 bis 34, Intron ab 35 mit GTGTGTAAG.
    let (seq, t) = klein("CCATGAAACCACAG", 0);
    // Das erste GT weg: übrig bleibt CAG|GTGTAAG. Kein verlorener Donor, kein Frameshift.
    let o = rechne(&seq, &t, 34, "GGT", "G");
    assert!(!o.consequences.contains(&"frameshift_variant"), "{:?}", o.consequences);
    // Ein Stück des Polypyrimidintrakts, gleichwertig bis vor das CAG am Akzeptor.
    let o = rechne(&seq, &t, 62, "CTT", "C");
    assert!(!o.consequences.iter().any(|x| x.contains("acceptor")), "{:?}", o.consequences);
    // Das GT ganz weg trifft die Spleißstelle.
    let o = rechne(&seq, &t, 34, "GGTGTGT", "G");
    assert!(o.consequences.contains(&"splice_donor_variant") && !o.spleiss_lage, "{:?}", o.consequences);
    // Mit einem GT mehr bleiben die ersten sechs Basen. Bewiesen harmlos ist das nicht: FLAGS weist darauf hin.
    let (seq, t) = klein_mit("CCATGAAACCACAG", "GTGTGTGTAAGTCCTTCCTTCCTTCCTGACTTTTTTTTTTCAG", 0);
    let o = rechne(&seq, &t, 34, "GGT", "G");
    assert!(!o.consequences.contains(&"splice_donor_variant") && o.spleiss_lage, "{:?}", o.consequences);
}

#[test]
fn geschwaechter_akzeptor_gilt_als_veraendert() {
    // Vor dem Exon steht nachher wieder CAG, aber ohne den Pyrimidintrakt.
    let (seq, t) = klein_mit("CCATGAAACCACAG", "GTGTGTAAGTGAAGGAAGAGAGAAGGAACAGTTTTTTTTTCAG", 0);
    let p = seq.windows(4).position(|w| w == b"ACAG").unwrap();
    let p = p + seq[p + 4..].windows(5).position(|w| w == b"ACAGT").unwrap() + 4;
    let o = rechne(&seq, &t, p + 1, "ACAGTTTTTTTTT", "A");
    assert!(o.consequences.contains(&"splice_acceptor_variant"), "{:?} {:?}", o.consequences, o.hgvsc);
    // Zwei T weniger im selben Trakt schaden nicht.
    let o = rechne(&seq, &t, p + 4, "GTT", "G");
    assert!(!o.consequences.contains(&"splice_acceptor_variant"), "{:?}", o.consequences);
    // Eine Einfügung am Exonanfang bringt ein zweites AG und einen Stopp mit: beide Folgen stehen da,
    // Name und Protein bleiben.
    let (seq, t) = klein("CCATGAAACCACAG", 0);
    let o = rechne(&seq, &t, 77, "G", "GGTTTAACAG");
    assert!(o.consequences.contains(&"splice_acceptor_variant") && o.consequences.contains(&"stop_gained"), "{:?} {:?}", o.consequences, o.hgvsc);
    assert!(o.hgvsp.is_some() && !o.spleiss_lage);
}

#[test]
fn einfuegung_am_stoppcodon() {
    // Exon 2: GCT GAA TTC TAA GC.
    let (seq, t) = klein("CCATGAAACCACAG", 0);
    let taa = seq.windows(6).position(|w| w == b"TTCTAA").unwrap() + 4;
    // taa > taAGCTAa: Der Stopp bleibt der erste, das Protein ist gleich.
    let o = rechne(&seq, &t, taa + 1, "A", "AGCTA");
    assert_eq!(o.consequences, ["stop_retained_variant"], "{:?} {:?}", o.hgvsc, o.hgvsp);
    assert!(o.hgvsp.as_deref().unwrap().ends_with('='), "{:?}", o.hgvsp);
}

#[test]
fn nummern_bei_unvollstaendigem_anfang() {
    // CDS beginnt mit zwei Basen eines Codons: SNV und Deletion derselben Base heißen gleich.
    let (seq, t) = klein("CATGAAACCACAG", 2);
    let nummer = |o: &TxOut| o.hgvsc.clone().unwrap().split("c.").nth(1).unwrap().chars().take_while(char::is_ascii_digit).collect::<String>();
    let (snv, del) = (rechne(&seq, &t, 24, "G", "C"), rechne(&seq, &t, 23, "TG", "T"));
    assert_eq!(nummer(&snv), nummer(&del));
    assert_eq!(snv.cds_pos, Some(nummer(&snv)));
}

/// Ohne Stoppcodon am Ende geht dort keiner verloren und bleibt keiner erhalten. Ein Stopp mitten im
/// CDS der Referenz (OR12D1, SIGLEC16) kann aber wirklich verloren gehen.
#[test]
fn transkript_ohne_stoppcodon() {
    let (seq, t) = klein_ende("CCATGTAACCACAG", "GTGTGTAAGTCCTTCCTTCCTTCCTGACTTTTTTTTTTTTCAG", 0, "AAA");
    assert_eq!(rechne(&seq, &t, 26, "T", "C").consequences, ["stop_lost"]);
    assert_eq!(rechne(&seq, &t, 28, "A", "G").consequences, ["stop_retained_variant"]);
    let ende = 77 + 14;
    let ohne = |o: &TxOut| !o.consequences.iter().any(|x| matches!(*x, "stop_lost" | "stop_retained_variant"));
    let mut n = 0;
    for von in 79..=87 {
        for bis in von + 1..=ende {
            let r = std::str::from_utf8(&seq[von - 1..bis]).unwrap();
            for a in [&r[..1], &format!("{}G", &r[..1])] {
                let o = rechne(&seq, &t, von, r, a);
                assert!(ohne(&o) && !o.consequences.is_empty(), "{von} {r} {a} {:?}", o.consequences);
                n += 1;
            }
            let o = rechne(&seq, &t, von, &r[..1], r);
            assert!(ohne(&o), "{von} ins {r} {:?}", o.consequences);
        }
    }
    assert!(n > 100, "{n}");
}
