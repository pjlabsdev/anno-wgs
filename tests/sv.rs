//! Strukturvarianten: Angaben in der VCF lesen, Folgen gegen das zusammengesetzte Chromosom prüfen,
//! symbolische gegen ausgeschriebene Schreibweise und die Schalter am fertigen Programm.

use anno_wgs::csq::{Regeln, TxOut};
use anno_wgs::sv::{als_var, ausgabe, lesen, Art, Sv};
use anno_wgs::svpruefung::pruefen;
use anno_wgs::tx::{read_gtf, Tx};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;
use std::process::Command;

const GTF: &str = "tests/data/gencode39_ausschnitt.gtf.gz";

fn entpackt(datei: &str) -> String {
    let mut s = String::new();
    MultiGzDecoder::new(File::open(datei).unwrap()).read_to_string(&mut s).unwrap();
    s
}

/// chr21 bis zum Ende des Ausschnitts, davor N.
fn ausschnitt() -> (Vec<u8>, Vec<Tx>) {
    let s = entpackt("tests/data/chr21_44.2-44.5M.fa.gz");
    let (kopf, rest) = s.split_once('\n').unwrap();
    let start: usize = kopf.split_once(':').unwrap().1.split('-').next().unwrap().parse().unwrap();
    let mut seq = vec![b'N'; start - 1];
    seq.extend(rest.bytes().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
    seq.extend([b'N'; 10_000]);
    let mut txs: Vec<Tx> = read_gtf(Path::new(GTF), &[]).unwrap().into_iter().map(|r| r.build(&seq)).collect();
    txs.sort_by_key(|t| t.start);
    (seq, txs)
}

fn folge(tx: &Tx, sv: &Sv, seq: &[u8]) -> Option<TxOut> {
    ausgabe(tx, sv, als_var(sv, seq).as_ref(), seq, |c| c == "chr21")
}

fn sv(art: &str, von: i64, bis: i64, mehr: &str) -> Sv {
    lesen(von - 1, art, 0, &format!("END={bis}{mehr}"), 46_709_983).unwrap()
}

#[test]
fn angaben_in_der_vcf() {
    let l = |alt: &str, i: usize, inf: &str| lesen(100, alt, i, inf, 10_000);
    let a = l("<DEL>", 0, "SVTYPE=DEL;END=200").unwrap();
    assert_eq!((a.art, a.start, a.end, a.name, a.ungenau), (Art::Del, 101, 200, "deletion", false));
    // Ohne END gilt SVLEN, je Allel eines; mit Vorzeichen oder ohne.
    let a = l("<DUP:TANDEM>", 1, "SVLEN=-50,70;IMPRECISE").unwrap();
    assert_eq!((a.art, a.end, a.name, a.ungenau), (Art::Dup, 170, "tandem_duplication", true));
    let a = l("<INS:ME:ALU>", 0, "END=100;SVLEN=281").unwrap();
    assert_eq!((a.art, a.start, a.end, a.laenge, a.name), (Art::Ins, 101, 100, Some(281), "mobile_element_insertion"));
    assert_eq!(l("<CN0>", 0, "END=200").unwrap().art, Art::Del);
    assert_eq!(l("<CNV>", 0, "END=200").unwrap().name, "copy_number_variation");
    // Bruchpunkte: Der Schnitt liegt hinter oder vor der genannten Base.
    let a = l("G]chr2:321681]", 0, ".").unwrap();
    assert_eq!((a.art, a.start, a.end, a.partner), (Art::Bnd, 101, 100, Some(("chr2".into(), 321_681))));
    assert_eq!(l("[<ctg:1>:7[G", 0, ".").unwrap().start, 100);
    assert_eq!(l("G.", 0, ".").unwrap().partner, None);
    // Keine Strukturvariante, Referenzkopie, Ende unbekannt oder hinter dem Chromosom
    for (alt, inf) in [("G", "END=200"), ("*", "END=200"), ("<NON_REF>", "END=200"), ("<CN1>", "END=200"), ("<DEL>", "."), ("<DEL>", "END=20000")] {
        assert_eq!(l(alt, 0, inf), None, "{alt} {inf}");
    }
}

#[test]
fn folgen_stimmen_am_zusammengesetzten_chromosom() {
    let (seq, txs) = ausschnitt();
    let mut faelle = Vec::new();
    let z = pruefen(&seq, &entpackt(GTF), "chr21", txs, 1500, 5, &mut |f| faelle.push(f));
    for k in ["Gegenstrang", "steht noch, also nicht HIGH", "zerstört, also HIGH", "im CDS", "ganzes Transkript", "Leseraster ganzer verdoppelter Exons"] {
        assert!(z[k].0 > 20, "{k}: {:?}", z[k]);
    }
    assert!(faelle.is_empty(), "{} falsch, etwa\n{}", faelle.len(), faelle[..faelle.len().min(10)].join("\n"));
}

#[test]
fn symbolische_deletion_wie_ausgeschrieben() {
    let (seq, txs) = ausschnitt();
    let mut n = 0;
    for tx in &txs {
        for &(s, e) in &tx.exons {
            for (a, b) in [(s - 60, s + 9), (s - 2, e + 2), (e - 5, e + 200), (s + 3, s + 62)] {
                let d = sv("<DEL>", a, b, "");
                let v = als_var(&d, &seq).unwrap();
                let (x, y) = (folge(tx, &d, &seq).unwrap(), anno_wgs::lage::ausgabe(tx, &v, Regeln::V116, &seq));
                if a <= tx.start && b >= tx.end {
                    assert_eq!(x.consequences, ["transcript_ablation"]);
                    continue;
                }
                assert_eq!((&x.consequences, &x.hgvsc, &x.hgvsp, &x.exon), (&y.consequences, &y.hgvsc, &y.hgvsp, &y.exon), "{} {a}-{b}", tx.id);
                n += 1;
            }
        }
    }
    assert!(n > 500, "{n}");
}

#[test]
fn bekannte_faelle() {
    let (seq, txs) = ausschnitt();
    // Kodierend, mit einem ganzen Exon im CDS zwischen zwei Introns
    let innen = |t: &Tx, i: usize| t.coding.is_some_and(|(cs, ce)| i > 0 && i + 1 < t.exons.len() && t.exons[i].0 > cs + 10 && t.exons[i].1 < ce - 10);
    let mut raster = [0; 2];
    for tx in txs.iter().filter(|t| t.is_coding() && t.biotype == "protein_coding" && !t.cds_start_nf && !t.cds_end_nf && !t.has_frameshift_intron) {
        for (i, &(s, e)) in tx.exons.iter().enumerate().filter(|x| innen(tx, x.0)) {
            let hat = |sv: &Sv, t: &str| folge(tx, sv, &seq).unwrap().consequences.contains(&t);
            let (a, b) = (s - 30, e + 30);
            if tx.introns.iter().any(|x| x.1 - x.0 < 100) {
                continue;
            }
            // Ein ganzes Exon doppelt: Leseraster nach der Länge des Exons
            let ganz = (e - s + 1) % 3 == 0;
            raster[ganz as usize] += 1;
            assert!(hat(&sv("<DUP>", a, b, ""), if ganz { "inframe_insertion" } else { "frameshift_variant" }), "{} {i}", tx.id);
            // Ausgeschrieben dasselbe Leseraster
            let aus = anno_wgs::lage::ausgabe(tx, &als_var(&sv("<DUP>", a, b, ""), &seq).unwrap(), Regeln::V116, &seq).consequences;
            assert!(aus.contains(&if ganz { "inframe_insertion" } else { "frameshift_variant" }), "{} {i} {aus:?}", tx.id);
            // Bei ungenauen Enden keine Aussage zum Raster und kein Name
            let u = folge(tx, &sv("<DUP>", a, b, ";IMPRECISE"), &seq).unwrap();
            assert!(!u.consequences.iter().any(|t| t.contains("frame")) && u.hgvsc.is_none(), "{:?}", u.consequences);
            // Eine Inversion über das Exon oder ein Bruchpunkt im Intron zerschneidet das Transkript ...
            assert!(hat(&sv("<INV>", a, b, ""), "feature_truncation"));
            let fern = lesen(a, "N[chr2:500[", 0, ".", 46_709_983).unwrap();
            assert!(hat(&fern, "feature_truncation"));
            // ... ganz im Intron nicht.
            assert!(!hat(&sv("<INV>", a - 20, a, ""), "feature_truncation"));
            // Das Exon fehlt, die beiden Basen Intron daneben stehen noch.
            let o = folge(tx, &sv("<DEL>", s, e, ""), &seq).unwrap().consequences;
            assert!(o.contains(&"splice_acceptor_variant") || o.contains(&"splice_donor_variant"), "{} {s}-{e} {o:?}", tx.id);
        }
        let ganz = |t| folge(tx, &sv(t, tx.start - 5, tx.end + 5, ""), &seq).unwrap().consequences;
        assert_eq!(ganz("<DEL>"), ["transcript_ablation"]);
        assert_eq!(ganz("<DUP>"), ["transcript_amplification"]);
        assert_eq!(ganz("<INV>"), ["coding_transcript_variant"]);
    }
    assert!(raster[0] > 0 && raster[1] > 0, "{raster:?}");
}

#[test]
fn programm_und_schalter() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-sv-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let d = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let (mut seq, _) = ausschnitt();
    seq.resize(46_709_983, b'N');
    let mut f = File::create(d("ref.fa")).unwrap();
    f.write_all(b">chr21\n").unwrap();
    f.write_all(&seq).unwrap();
    f.write_all(b"\n").unwrap();
    let n = seq.len();
    std::fs::write(d("ref.fa.fai"), format!("chr21\t{n}\t7\t{n}\t{}\n", n + 1)).unwrap();
    let base = |p: usize| seq[p - 1] as char;
    let vcf = format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={n}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr21\t44300010\t.\t{a}\t<DEL>\t.\tPASS\tEND=44310000;IMPRECISE\n\
         chr21\t44300010\t.\t{a}\t<DUP>,<DEL>\t.\tPASS\tEND=44310000\n\
         chr21\t44300010\t.\t{a}\t{a}[chr2:500[\t.\tPASS\t.\n\
         chr21\t44300010\t.\t{a}\t<DEL>\t.\tPASS\t.\n",
        a = base(44_300_010)
    );
    std::fs::write(d("ein.vcf"), vcf).unwrap();
    let lauf = |aus: &str, regeln: &str, sv: &str| {
        let r = Command::new(env!("CARGO_BIN_EXE_anno-wgs"))
            .args(["annotate", "--gtf", GTF, "--fasta", &d("ref.fa"), "-i", &d("ein.vcf"), "-o", &d(aus), "--threads", "2", "--rules", regeln])
            .env("ANNO_SV", sv)
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        std::fs::read_to_string(d(aus)).unwrap().lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect::<Vec<_>>()
    };
    let neu = lauf("neu.vcf", "116", "1");
    assert!(neu[0].contains("CSQ=deletion|") && neu[0].contains("|imprecise|deletion|") && !neu[0].contains(":g."), "{}", &neu[0][..300]);
    assert!(neu[1].contains("CSQ=duplication|") && neu[1].contains(",deletion|") && neu[1].contains("44310000dup"));
    assert!(neu[2].contains("CSQ=chromosome_breakpoint|"));
    // Ende unbekannt: nichts behaupten
    assert!(!neu[3].contains("CSQ="));
    // Ohne den Schalter und nach den Regeln 105 bleibt es bei der Zeile ohne CSQ.
    for alt in [lauf("alt.vcf", "116", "0"), lauf("v105.vcf", "105", "1")] {
        assert!(alt.iter().all(|l| !l.contains("CSQ=")));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
