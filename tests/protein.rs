//! HGVSc, HGVSp und Folge von Indels und MNVs gegen die am Genom veränderte Sequenz, ohne
//! VEP als Maßstab (`pruefung`), auf dem freien Ausschnitt von chr21 und auf chrM.

use anno_wgs::csq::{Ctx, Regeln, TxOut, Var};
use anno_wgs::pruefung::{an_den_enden, simuliere, ueber_die_grenzen, Pruefer};
use anno_wgs::tx::{read_gtf, Tx};
use flate2::read::MultiGzDecoder;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::Read;
use std::path::Path;

fn sequenz(datei: &str, laenge: usize) -> Vec<u8> {
    let mut s = String::new();
    MultiGzDecoder::new(File::open(datei).unwrap()).read_to_string(&mut s).unwrap();
    let (kopf, rest) = s.split_once('\n').unwrap();
    let start: usize = kopf.split_once(':').map_or(1, |x| x.1.split('-').next().unwrap().parse().unwrap());
    let mut seq = vec![b'N'; laenge];
    let b: Vec<u8> = rest.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()).collect();
    seq[start - 1..start - 1 + b.len()].copy_from_slice(&b);
    seq
}

fn laden(mt: bool) -> (Vec<u8>, Vec<Tx>) {
    let (fa, gtf, n) = if mt {
        ("tests/data/chrM.fa.gz", "tests/data/gencode49_chrM.gtf.gz", 16_569)
    } else {
        ("tests/data/chr21_44.2-44.5M.fa.gz", "tests/data/gencode39_ausschnitt.gtf.gz", 46_709_983)
    };
    let seq = sequenz(fa, n);
    let txs = read_gtf(Path::new(gtf), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    (seq, txs)
}

fn rechne(seq: &[u8], t: &Tx, v: &(i64, Vec<u8>, Vec<u8>)) -> (Var, TxOut) {
    let v = Var::from_vcf(v.0, &v.1, &v.2);
    let o = Ctx::new(t, &v, Regeln::V116).output(Some(seq));
    (v, o)
}

/// Jede simulierte Variante muss auf jedem Transkript stimmen.
fn simulation(mt: bool, anzahl: usize, mindestens: usize) {
    let (seq, txs) = laden(mt);
    let var = simuliere(&seq, &txs, anzahl, 7);
    let mut z: BTreeMap<&str, usize> = BTreeMap::new();
    let mut fehler = Vec::new();
    for t in &txs {
        let Some(p) = Pruefer::new(t) else { continue };
        for x in var.iter().filter(|x| x.0 >= t.start - 20 && x.0 <= t.end + 20) {
            let (v, o) = rechne(&seq, t, x);
            for b in p.pruefe(&v, &o).into_iter().chain(p.pruefe_ohne_stopp(&v, &o)).chain(p.pruefe_raster(&v, &o)) {
                *z.entry(b.art).or_default() += 1;
                if let Some(f) = b.fehler {
                    fehler.push(format!("{} {:?} {} {:?} {:?} {:?}: {f}", t.id, x, b.art, o.consequences, o.hgvsc, o.hgvsp));
                }
            }
        }
    }
    assert!(fehler.is_empty(), "{} Fehler, etwa\n{}", fehler.len(), fehler[..fehler.len().min(5)].join("\n"));
    assert!(z["HGVSp"] > mindestens && z["HGVSc"] > mindestens && (mt || z["HGVSp am Start"] > 5), "zu wenig geprüft: {z:?}");
}

#[test]
fn simulierte_varianten_chr21() {
    simulation(false, 4000, 8000);
}

#[test]
fn simulierte_varianten_chrm() {
    simulation(true, 3000, 1000);
}

/// Rund um beide Enden: Die HGVSc bleibt im Transkript und beschreibt trotzdem die ganze
/// Änderung. VEP 116 lässt sie weg oder schneidet sie ab.
#[test]
fn transkriptende() {
    let (seq, txs) = laden(false);
    let (mut innen, mut rand, mut leer) = (0, 0, 0);
    for t in &txs {
        let Some(p) = Pruefer::new(t) else { continue };
        for x in &an_den_enden(&seq, t) {
            let (v, o) = rechne(&seq, t, x);
            for b in p.pruefe(&v, &o) {
                innen += 1;
                assert_eq!(b.fehler, None, "{} {x:?} {} {:?}", t.id, b.art, o.hgvsc);
            }
            if let Some(b) = p.pruefe_rand(&seq, &v, &o) {
                rand += 1;
                leer += usize::from(o.hgvsc.is_none());
                assert_eq!(b.fehler, None, "{} {x:?} {:?}", t.id, o.hgvsc);
                assert!(o.hgvsp.is_none() || o.hgvsc.is_some(), "{} {x:?} {:?}", t.id, o.hgvsp);
            }
        }
    }
    assert!(innen > 5000 && rand > 1000 && leer > 500 && rand > leer, "{innen} {rand} {leer}");
}

/// Fehlt im GTF die Zeile `stop_codon`, wie bei KCNIP2 in GENCODE 49, gehört das Codon trotzdem zum CDS.
#[test]
fn stoppcodon_ohne_zeile() {
    let (seq, txs) = laden(false);
    let mut gtf = String::new();
    MultiGzDecoder::new(File::open("tests/data/gencode39_ausschnitt.gtf.gz").unwrap()).read_to_string(&mut gtf).unwrap();
    let datei = std::env::temp_dir().join(format!("anno-stopp-{}.gtf", std::process::id()));
    let ohne: Vec<&str> = gtf.lines().filter(|l| l.split('\t').nth(2) != Some("stop_codon")).collect();
    std::fs::write(&datei, ohne.join("\n")).unwrap();
    let neu: Vec<Tx> = read_gtf(&datei, &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    std::fs::remove_file(&datei).unwrap();
    let mut n = 0;
    for (a, b) in txs.iter().zip(&neu) {
        assert_eq!((&a.id, a.coding, &a.peptide), (&b.id, b.coding, &b.peptide));
        n += usize::from(a.translateable.len() > 3 && a.translateable == b.translateable);
    }
    assert!(n > 20, "{n}");
}

/// Deletion vom Stopp- oder Startcodon über das Ende von Exon oder Transkript hinaus. VEP nennt
/// dort stop_retained_variant oder nur coding_sequence_variant.
#[test]
fn start_und_stopp_ueber_die_grenze() {
    let (mut n, mut verloren, mut offen) = (0, 0, 0);
    for (seq, txs) in [laden(false), laden(true)] {
        for t in &txs {
            let Some(p) = Pruefer::new(t) else { continue };
            for (pos, r, a) in &ueber_die_grenzen(&seq, t) {
                let mut v = Var::from_vcf(*pos, r, a);
                v.knapp();
                anno_wgs::lage::links(&mut v, &seq);
                let o = anno_wgs::lage::ausgabe(t, &v, Regeln::V116, &seq);
                for b in p.pruefe(&v, &o).into_iter().chain(p.pruefe_codons(&seq, &v, &o)).chain(p.pruefe_ohne_stopp(&v, &o)).chain(p.pruefe_raster(&v, &o)) {
                    n += 1;
                        offen += usize::from(b.art == "Folge ohne Stoppcodon");
                    verloren += usize::from(o.consequences.iter().any(|x| matches!(*x, "start_lost" | "stop_lost")));
                    assert_eq!(b.fehler, None, "{} {pos} {} {} {:?}", t.id, r.len(), a.len(), o.consequences);
                }
            }
        }
    }
    assert!(n > 4000 && verloren > 2000 && n > verloren && offen > 1000, "{n} {verloren} {offen}");
}

/// Der Prüfer selbst: eine falsche Angabe muss auffallen.
#[test]
fn pruefer_findet_fehler() {
    let (seq, txs) = laden(true);
    let t = txs.iter().find(|t| t.id == "ENST00000361390").unwrap();
    let p = Pruefer::new(t).unwrap();
    let (v, gut) = rechne(&seq, t, &(3342, b"C".to_vec(), b"CA".to_vec()));
    assert!(p.pruefe(&v, &gut).iter().all(|b| b.fehler.is_none()));
    let falsch = |f: &dyn Fn(&mut TxOut)| {
        let mut o = gut.clone();
        f(&mut o);
        p.pruefe(&v, &o).iter().filter(|b| b.fehler.is_some()).count()
    };
    // Lage des neuen Stopps mit der Codontabelle des Zellkerns, wie in VEP
    assert_eq!(falsch(&|o| o.hgvsp = Some("ENSP00000354687.2:p.Ile13AsnfsTer39".into())), 1);
    assert_eq!(falsch(&|o| o.hgvsp = Some("ENSP00000354687.2:p.Ile13_Ala14del".into())), 1);
    // andere Sequenz, und c.38 ließe sich noch schieben
    assert_eq!(falsch(&|o| o.hgvsc = Some("ENST00000361390.2:c.38dup".into())), 2);
    // richtige Sequenz, aber nicht am weitesten hinten
    assert_eq!(falsch(&|o| o.hgvsc = Some("ENST00000361390.2:c.36dup".into())), 1);
    assert_eq!(falsch(&|o| o.consequences.push("start_lost")), 1);
}

/// Fälle, in denen VEP 116 etwas anderes oder nichts angibt (Kommentar: Angabe von VEP).
#[test]
fn bekannte_faelle() {
    let faelle: &[(bool, i64, &str, &str, &str, &str, &str)] = &[
        // Einfügung und Deletion am Startcodon: der Start bleibt (start_lost)
        (false, 44_456_642, "AGGA", "A", "ENST00000291592", "start_retained_variant&5_prime_UTR_variant", "p.Met1="),
        (false, 44_353_702, "TGGAGCCCTCAGC", "T", "ENST00000300482", "start_lost&inframe_deletion", "p.Met1?"), // p.MetGluProSerAla1_?5
        (false, 44_339_192, "C", "CATGGCGGCCGCC", "ENST00000339818", "inframe_insertion&start_retained_variant", "p.Met1_Lys2insAlaAlaAlaMet"),
        // Vorzeitiger Stopp
        (false, 44_229_941, "TTCAAGG", "T", "ENST00000400379", "stop_gained&inframe_deletion", "p.Cys335Ter"), // p.Cys335_Glu337delinsTer
        (false, 44_312_976, "A", "AG", "ENST00000349048", "splice_acceptor_variant&stop_gained", "p.Lys144Ter"), // keine
        // Stoppcodon verloren, verlängert, erhalten
        (false, 44_457_412, "GCCCTAG", "G", "ENST00000291592", "stop_lost&inframe_deletion", "p.Pro257ArgfsTer19"), // keine
        (false, 44_457_416, "T", "TTGG", "ENST00000291592", "stop_lost", "p.Ter258LeuextTer21"), // p.Ter258delinsLeuGlu
        (false, 44_304_314, "TGT", "T", "ENST00000628044", "frameshift_variant&stop_lost", "p.Ter43extTer?"), // p.Ter43delextTer?
        (false, 44_441_815, "TGACTGTGCCCTC", "T", "ENST00000300482", "stop_retained_variant&3_prime_UTR_variant", "p.Ter1504="), // keine
        // Allel nach der Verschiebung falsch gedreht
        (false, 44_457_405, "G", "GCCCGGG", "ENST00000291592", "inframe_insertion", "p.Gly256_Pro257dup"), // p.Pro255_Gly256dup
        // Mitochondrien: eigene Codontabelle, ATT, ATC und ATA als Start
        (true, 3342, "C", "CA", "ENST00000361390", "frameshift_variant", "p.Ile13AsnfsTer17"), // Ter39
        (true, 4087, "AC", "A", "ENST00000361390", "frameshift_variant", "p.Lys262Ter"), // p.Lys262ArgfsTer?
        (true, 4472, "T", "C", "ENST00000361453", "start_retained_variant", "p.Met1="), // synonymous_variant, p.Ile1=
        (true, 10_061, "A", "C", "ENST00000361227", "start_retained_variant", "p.Met1="), // start_lost
        (true, 8526, "A", "AATG", "ENST00000361851", "inframe_insertion", "p.Trp55dup"), // p.Trp55_Thr56insTrp
        // MT-ND1 c.3_8del: ATA CCC ATG wird ATG, der Start bleibt
        (true, 3307, "ATACCCA", "A", "ENST00000361390", "inframe_deletion", "p.Pro2_Met3del"),
    ];
    let daten = [laden(false), laden(true)];
    for &(mt, pos, r, a, id, folge, name) in faelle {
        let (seq, txs) = &daten[mt as usize];
        let t = txs.iter().find(|t| t.id == id).unwrap();
        let (_, o) = rechne(seq, t, &(pos, r.into(), a.into()));
        let hgvsp = o.hgvsp.unwrap_or_default();
        assert_eq!((o.consequences.join("&"), hgvsp.split(':').next_back().unwrap()), (folge.to_string(), name), "{id} {pos} {r}>{a}");
    }
}

/// Reife miRNA nach der eingebauten RefSeq-Tabelle: MIR155, 5p von 25573983 bis 25574006.
#[test]
fn reife_mirna() {
    let gtf = std::env::temp_dir().join(format!("anno-mirna-{}.gtf", std::process::id()));
    let attr = "gene_id \"ENSG00000283904.1\"; transcript_id \"ENST00000385060.1\"; gene_type \"miRNA\"; gene_name \"MIR155\"; transcript_type \"miRNA\"; exon_number 1;";
    let zeile = |art: &str| format!("chr21\tENSEMBL\t{art}\t25573980\t25574044\t.\t+\t.\t{attr}\n");
    std::fs::write(&gtf, zeile("transcript") + &zeile("exon")).unwrap();
    let seq = vec![b'A'; 46_709_983];
    let t = read_gtf(&gtf, &[]).unwrap().remove(0).build(&seq);
    std::fs::remove_file(&gtf).unwrap();
    let folge = |pos: i64| rechne(&seq, &t, &(pos, b"A".to_vec(), b"G".to_vec())).1.consequences.join("&");
    assert_eq!(folge(25_573_982), "non_coding_transcript_exon_variant");
    assert_eq!(folge(25_573_983), "mature_miRNA_variant");
    assert_eq!(folge(25_574_006), "mature_miRNA_variant");
    assert_eq!(folge(25_574_007), "non_coding_transcript_exon_variant");
}

/// Endet das Stoppcodon genau am Exonende, ist die nächste Base im Intron c.N+1 (VEP: c.*1),
/// und die letzte davor bei einem Stopp am Exonanfang c.N-1 (VEP: c.*-1).
#[test]
fn intron_nach_dem_stopp() {
    let (seq, _) = laden(false);
    let gtf = |strang: char, cds: (u32, u32), exons: [(u32, u32); 2]| {
        let z = |art: &str, a: u32, b: u32| format!("chr21\tx\t{art}\t{a}\t{b}\t.\t{strang}\t0\tgene_id \"G.1\"; transcript_id \"T.1\"; gene_type \"protein_coding\"; gene_name \"G\"; transcript_type \"protein_coding\"; protein_id \"P.1\";\n");
        z("transcript", exons[0].0.min(exons[1].0), exons[0].1.max(exons[1].1)) + &exons.iter().map(|e| z("exon", e.0, e.1)).collect::<String>() + &z("CDS", cds.0, cds.1)
    };
    let pfad = std::env::temp_dir().join(format!("anno-stopp-{}.gtf", std::process::id()));
    for (strang, cds, exons, faelle) in [
        ('+', (44_300_101, 44_300_190), [(44_300_091, 44_300_190), (44_300_301, 44_300_400)], [(44_300_191, "c.90+1"), (44_300_300, "c.*1-1"), (44_300_301, "c.*1"), (44_300_190, "c.90")]),
        ('-', (44_300_301, 44_300_390), [(44_300_301, 44_300_400), (44_300_101, 44_300_200)], [(44_300_300, "c.90+1"), (44_300_201, "c.*1-1"), (44_300_200, "c.*1"), (44_300_301, "c.90")]),
    ] {
        std::fs::write(&pfad, gtf(strang, cds, exons)).unwrap();
        let t = read_gtf(&pfad, &[]).unwrap().remove(0).build(&seq);
        for (pos, name) in faelle {
            let r = seq[pos as usize - 1];
            let (_, o) = rechne(&seq, &t, &(pos, vec![r], vec![if r == b'A' { b'C' } else { b'A' }]));
            let h = o.hgvsc.unwrap();
            assert_eq!(h[..h.len() - 3], format!("T.1:{name}"), "{strang} {pos}");
        }
    }
    std::fs::remove_file(&pfad).unwrap();
}
