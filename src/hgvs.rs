//! HGVS-Schreibweise auf Transkript (c./n.) und Protein (p.) wie Ensembl VEP
//! (`TranscriptVariationAllele::hgvs_transcript` und `hgvs_protein`). Indels
//! werden vorher im Genom in 3'-Richtung des Transkripts verschoben
//! (`_genomic_shift`; VEP sieht nur 1000 Basen weit, hier endet die Suche erst mit der Wiederholung).

use crate::csq::{alternate_cds, codon_pep, is_unambiguous, mt_start, perl_substr, protein, Ctx, Var};
use crate::seq::{revcomp, seq3, CodonTable};
use crate::tx::{first_last, Seg};

/// Ergebnis der genomischen Verschiebung.
#[derive(Clone, Debug)]
pub struct Shift {
    pub len: i64,
    /// Verschobene Sequenz (Löschung: gelöschte Basen; Einfügung: eingefügte), Genomrichtung.
    pub seq: Vec<u8>,
    /// Allel für HGVS (bei Einfügung die gedrehte Einfügung, sonst "-").
    pub hgvs_allele: Vec<u8>,
}

/// Schalter `ANNO_HGVS_WEIT=0`: höchstens 1000 Basen nach 3' schieben wie VEP. Eine Verdopplung von
/// mehr als 1000 Basen heißt dann Einfügung an einer Stelle mitten in der zweiten Kopie.
pub(crate) fn schalter_hgvs_weit() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HGVS_WEIT").map(|x| x != "0").unwrap_or(true))
}

/// `_genomic_shift` + `perform_shift`. `strand` ist der Strang des Transkripts. `weit`: ohne die
/// Grenze von VEP bei 1000 Basen.
pub fn genomic_shift(chrom: &[u8], start: i64, end: i64, r: &[u8], a: &[u8], strand: i8, weit: bool) -> Option<Shift> {
    let ins = r.is_empty() && !a.is_empty();
    let del = a.is_empty() && !r.is_empty();
    if !ins && !del {
        return None;
    }
    if weit && schalter_hgvs_weit() {
        let mut seq = if del { r.to_vec() } else { a.to_vec() };
        let l = seq.len();
        // Hinter 1000 Basen endet die Suche auch an einer Lücke (N) der Referenz.
        let gleich = |i: usize, x: u8, y: u8| x == y && (i < 1000 || x != b'N');
        let k = if strand > 0 {
            chrom.get(end.max(0) as usize..).unwrap_or(&[]).iter().enumerate().take_while(|&(i, &c)| gleich(i, seq[i % l], c)).count()
        } else {
            chrom.get(..(start - 1).max(0) as usize).unwrap_or(&[]).iter().rev().enumerate().take_while(|&(i, &c)| gleich(i, seq[l - 1 - i % l], c)).count()
        };
        if strand > 0 {
            seq.rotate_left(k % l);
        } else {
            seq.rotate_right(k % l);
        }
        let hgvs_allele = if del { b"-".to_vec() } else { seq.clone() };
        return Some(Shift { len: k as i64, seq, hgvs_allele });
    }
    let n = chrom.len() as i64;
    let get = |s: i64, e: i64| -> Vec<u8> {
        let s = s.max(1);
        let e = e.min(n);
        if s > e {
            return Vec::new();
        }
        chrom[(s - 1) as usize..e as usize].to_vec()
    };
    let pre = get(start - 1000, start - 1);
    let post = get(end + 1, end + 1000);
    let mut seq: Vec<u8> = if del { r.to_vec() } else { a.to_vec() };
    let mut hgvs: Vec<u8> = if del { b"-".to_vec() } else { a.to_vec() };
    let len = seq.len() as i64;
    let mut shift = 0i64;
    if strand > 0 {
        let mut lim = post.len() as i64 - len;
        if lim < 0 {
            lim = post.len() as i64;
        }
        let mut k = 0i64;
        while k <= lim {
            let c = seq[0];
            let p = match post.get(k as usize) {
                Some(&x) => x,
                None => break,
            };
            if c != p {
                break;
            }
            shift += 1;
            seq.rotate_left(1);
            let h0 = hgvs[0];
            hgvs.remove(0);
            hgvs.push(h0);
            k += 1;
        }
    } else {
        let mut lim = pre.len() as i64 - len + 1;
        if lim < 0 {
            lim = post.len() as i64;
        }
        let mut k = 1i64;
        while k <= lim {
            let c = seq[seq.len() - 1];
            let idx = pre.len() as i64 - k;
            if idx < 0 {
                break;
            }
            if c != pre[idx as usize] {
                break;
            }
            shift += 1;
            seq.rotate_right(1);
            let hl = hgvs.pop().unwrap();
            hgvs.insert(0, hl);
            k += 1;
        }
    }
    Some(Shift { len: shift, seq, hgvs_allele: hgvs })
}

struct Notation {
    start: i64,
    end: i64,
    r: Vec<u8>,
    a: Vec<u8>,
    typ: String,
    preseq: Vec<u8>,
    original_ref: Option<Vec<u8>>,
}

/// Transkriptausschnitt (`feature_Slice`) ohne Kopie: Position 1 ist das
/// 5'-Ende des Transkripts auf seinem Strang.
pub struct TxSlice<'b> {
    chrom: &'b [u8],
    start: i64,
    end: i64,
    strand: i8,
}

impl<'b> TxSlice<'b> {
    fn len(&self) -> i64 {
        self.end.min(self.chrom.len() as i64) - self.start + 1
    }
    /// Perl `substr($seq, off, len)` (off 0-basiert, auch negativ).
    fn sub(&self, off: i64, len: i64) -> Vec<u8> {
        let n = self.len();
        let mut a = off;
        if a < 0 {
            a += n;
        }
        if a < 0 || a > n || len <= 0 {
            return Vec::new();
        }
        let b = (a + len).min(n);
        if self.strand > 0 {
            self.chrom[(self.start - 1 + a) as usize..(self.start - 1 + b) as usize].to_vec()
        } else {
            // Slice-Position p (0-basiert) = Genom end - p, komplementär.
            let g0 = self.end - b + 1; // kleinste Genomposition
            let g1 = self.end - a; // größte
            revcomp(&self.chrom[(g0 - 1) as usize..g1 as usize])
        }
    }
}

/// `hgvs_variant_notation` aus Bio::EnsEMBL::Variation::Utils::Sequence.
/// `v116`: Dup-Suche wie VEP 116 (erst hinter, dann vor der Einfügung).
fn variant_notation(alt: &[u8], refseq: &TxSlice, rs: i64, re: i64, v116: bool) -> Option<Notation> {
    let ref_len = (re - rs + 1).max(0);
    let alt: Vec<u8> = alt.iter().copied().filter(|&c| c != b'-').collect();
    let alt_len = alt.len() as i64;
    let r = refseq.sub(rs - 1, ref_len);
    if r == alt {
        return None;
    }
    let mut n = Notation { start: rs, end: re, r: r.clone(), a: alt.clone(), typ: String::new(), preseq: Vec::new(), original_ref: None };
    if alt_len == 0 {
        n.typ = "del".into();
        return Some(n);
    }
    if ref_len == alt_len {
        if ref_len == 1 {
            n.typ = ">".into();
            return Some(n);
        }
        if revcomp(&r) == alt {
            n.typ = "inv".into();
            return Some(n);
        }
        n.typ = "delins".into();
        return Some(n);
    }
    if ref_len == 0 {
        if v116 {
            let next = refseq.sub(re, alt_len);
            if next == alt {
                n.end = rs + alt_len - 1;
                n.typ = "dup".into();
                return Some(n);
            }
        }
        let prev = refseq.sub(re - alt_len, alt_len);
        if prev == alt {
            n.start = re - alt_len + 1;
            n.typ = "dup".into();
            return Some(n);
        }
        n.start = re;
        n.end = rs;
        n.typ = "ins".into();
        return Some(n);
    }
    if alt_len % ref_len == 0 {
        let m = alt_len / ref_len;
        if alt == r.repeat(m as usize) {
            n.typ = if m == 2 { "dup".into() } else { format!("[{m}]") };
            return Some(n);
        }
    }
    n.typ = "delins".into();
    Some(n)
}

/// Was ein Indel oder MNV am Protein bewirkt, soweit `hgvsp_protein` es bestimmt hat.
#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum Wirkung {
    /// Start und CDS unverändert, die Änderung liegt gleichwertig im 5'-UTR.
    NurUtr5,
    NurUtr3,
    StartWeg,
    /// Startcodon erhalten, sonst nichts festgelegt.
    StartDa,
    /// Rasterverschiebung hinter dem erhaltenen Start.
    Raster,
    /// Start und ursprünglicher Stopp erhalten, dazwischen etwas geändert; dazu die Folge,
    /// falls VEP keine nennt (Einfügung am Startcodon: nur start_retained_variant).
    StoppDa(&'static str),
    ProteinGleich,
    /// Rasterverschiebung ohne Folge für den bekannten Teil eines am Ende unvollständigen Proteins.
    OffenesEnde,
    /// Vorzeitiger Stopp ohne Rasterverschiebung, oder sofort nach ihr.
    StoppNeu,
    StoppWeg,
    /// Stoppcodon ersetzt durch eines aus den geänderten Basen, Protein gleich lang.
    StoppErsetzt,
}

/// Schalter `ANNO_FOLGE=0`: Folge von Indels und MNVs an Start und Stopp wie in VEP.
fn schalter_folge() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_FOLGE").map(|x| x != "0").unwrap_or(true))
}

/// Folge an die Wirkung auf das Protein anpassen. VEP entscheidet an Start und Stopp nach
/// den betroffenen Codons der unverschobenen Lage und liegt bei Indels manchmal daneben:
/// start_lost bei c.1dup, kein stop_lost bei TAG>ACC, stop_retained trotz Verkürzung.
pub(crate) fn folge_anpassen(f: &mut Vec<&'static str>, w: Wirkung, neuer_stopp: bool, raster: bool, raster_weg: bool) {
    if !schalter_folge() {
        return;
    }
    if schalter_stopp_gleich() {
        stopp_gleich(f, w, neuer_stopp, raster, raster_weg);
    }
    // VEP findet für manche MNV am Stopp gar keine Folge und nennt sie dann intergenic_variant.
    if f[..] == ["intergenic_variant"] {
        f.clear();
    }
    // VEP verlängert eine Einfügung am Genom um ihre Länge; eine lange trifft so auf einem Strang
    // das Stoppcodon und gilt als stop_retained_variant, obwohl vorher ein neuer Stopp steht.
    if w == Wirkung::StoppNeu && neuer_stopp && schalter_folge_rand() {
        if let Some(x) = f.iter_mut().find(|x| **x == "stop_retained_variant") {
            *x = "stop_gained";
        }
    }
    let hat = |f: &Vec<&'static str>, x: &str| f.contains(&x);
    const KODIEREND: &[&str] =
        &["start_lost", "stop_lost", "stop_gained", "frameshift_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant", "coding_sequence_variant", "missense_variant"];
    let (weg, dazu): (&[&str], &[&'static str]) = match w {
        Wirkung::NurUtr3 if f.iter().any(|x| KODIEREND.contains(x)) => (KODIEREND, &["stop_retained_variant", "3_prime_UTR_variant"]),
        Wirkung::NurUtr3 => (&[], &[]),
        Wirkung::NurUtr5 => (
            &["start_lost", "frameshift_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant", "coding_sequence_variant", "missense_variant", "stop_gained"],
            &["start_retained_variant", "5_prime_UTR_variant"],
        ),
        Wirkung::StartWeg => (&["start_retained_variant"], &["start_lost"]),
        Wirkung::StartDa | Wirkung::Raster => (&["start_lost"], &[]),
        Wirkung::StoppDa(_) => (&["start_lost", "stop_lost"], &[]),
        Wirkung::ProteinGleich if hat(f, "stop_lost") || hat(f, "stop_gained") => (&["start_lost", "stop_lost", "stop_gained", "missense_variant"], &["stop_retained_variant"]),
        Wirkung::OffenesEnde => (&["start_lost", "stop_lost", "stop_retained_variant"], &[]),
        Wirkung::ProteinGleich => (&["start_lost"], &[]),
        Wirkung::StoppNeu if hat(f, "frameshift_variant") => (&["start_lost", "stop_lost", "stop_retained_variant"], &[]),
        Wirkung::StoppNeu => (&["start_lost", "stop_lost", "stop_retained_variant", "missense_variant", "coding_sequence_variant"], &["stop_gained"]),
        Wirkung::StoppWeg => (&["start_lost", "stop_retained_variant", "coding_sequence_variant", "stop_gained"], &["stop_lost"]),
        Wirkung::StoppErsetzt => (&["start_lost", "stop_lost"], &["protein_altering_variant"]),
    };
    f.retain(|x| !weg.contains(x));
    for d in dazu {
        if !hat(f, d) {
            f.push(d);
        }
    }
    // Reicht die Deletion ins 5'-UTR und bleibt der Start, nennt VEP nur start_lost.
    let genannt = |y: &&str| y.starts_with("stop_") || y.starts_with("splice_acc") || y.starts_with("splice_don") || matches!(*y, "frameshift_variant" | "protein_altering_variant");
    // Liegt die Variante laut VCF im Intron und nur verschoben im Exon, entscheidet das Spleißen.
    let intron = hat(f, "intron_variant");
    if w == Wirkung::Raster && !intron && !f.iter().any(genannt) {
        f.push("frameshift_variant");
    }
    if let Wirkung::StoppDa(x) = w {
        let nennt = |y: &str| y.starts_with("inframe_") || matches!(y, "missense_variant" | "protein_altering_variant" | "stop_gained" | "coding_sequence_variant");
        if !intron && !f.iter().any(|y| nennt(y)) {
            f.push(x);
        }
    }
    if f.is_empty() {
        f.push(if w == Wirkung::ProteinGleich { "synonymous_variant" } else { "coding_sequence_variant" });
    }
    f.sort_by_key(|t| crate::csq::rank(t));
}

/// Schalter `ANNO_FOLGE_RAND=0`: Reicht die Variante über ein Transkriptende oder in ein Intron,
/// bleibt die Folge am Start- und Stoppcodon wie in VEP.
pub(crate) fn schalter_folge_rand() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_FOLGE_RAND").map(|x| x != "0").unwrap_or(true))
}

/// Start- oder Stoppcodon durch eine Variante verloren, die nicht ganz in einem Exon liegt. Dafür
/// kennt VEP keine Lage im CDS: Eine Deletion über das Transkriptende hinaus, die das Stoppcodon
/// mitnimmt, heißt dort `stop_retained_variant`, mit dem Startcodon nur `coding_sequence_variant`.
/// Lässt eine gleichwertige Lage das Codon ganz, ist es nach der Änderung noch da.
pub(crate) fn codon_verloren(tx: &crate::tx::Tx, v: &Var, chrom: &[u8], f: &mut Vec<&'static str>) {
    let Some((c0, c1)) = tx.coding.filter(|c| v.end >= v.start && v.start <= c.1 && v.end >= c.0) else { return };
    // In einem Exon entscheidet das Protein. Ist dort der Start verloren, bleibt nur der Stopp zu klären.
    let im_exon = tx.exons.iter().any(|e| e.0 <= v.start && v.end <= e.1);
    if (im_exon && !(f.contains(&"start_lost") && f.contains(&"stop_retained_variant"))) || f.contains(&"transcript_ablation") || !schalter_folge_rand() {
        return;
    }
    let plus = tx.strand > 0;
    // Die ersten oder letzten drei Basen des CDS am Genom, vom Rand nach innen.
    let codon = |anfang: bool| -> Vec<i64> {
        let mut e: Vec<(i64, i64)> = tx.exons.iter().map(|e| (e.0.max(c0), e.1.min(c1))).filter(|e| e.0 <= e.1).collect();
        if !anfang {
            e.reverse();
        }
        e.iter().flat_map(|&(a, b)| (0..(b - a + 1).min(3)).map(move |k| if plus == anfang { a + k } else { b - k })).take(3).collect()
    };
    let start = codon(true);
    let mut stopp = codon(false);
    stopp.reverse();
    // Neues Codon; None: Basen fehlen. Bei gleicher Länge zählt jede Base für sich.
    let neu = |v: &Var, c: &[i64], alt: &[u8]| -> Option<Vec<u8>> {
        c.iter().zip(alt).map(|(&g, &b)| {
            if g < v.start || g > v.end {
                return Some(b);
            }
            let x = if v.a.len() == v.r.len() { v.a[(g - v.start) as usize] } else { return None };
            Some(if plus { x } else { revcomp(&[x])[0] })
        }).collect()
    };
    let tr = &tx.translateable[..];
    let code = crate::seq::CodonTable(tx.table);
    let (l, r) = if v.a.is_empty() { crate::lage::spielraum(chrom, v) } else { (0, 0) };
    let da = |c: &[i64], alt: &[u8], gut: &dyn Fn(&[u8]) -> bool| (-l..=r).any(|k| neu(&crate::lage::verschoben(v, k), c, alt).is_some_and(|x| gut(&x)));
    let hat_start = !tx.cds_start_nf && tx.start_phase <= 0 && start.len() == 3 && tr.len() >= 3;
    let start_weg = hat_start && !da(&start, &tr[..3], &|c| *c == tr[..3] || (mt_start(tx, tr) && mt_start(tx, c)));
    let stopp_weg = tr.len().is_multiple_of(3) && tr.len() >= 6 && stopp.len() == 3 && code.is_stop(&tr[tr.len() - 3..]) && !da(&stopp, &tr[tr.len() - 3..], &|c| code.is_stop(c));
    if !im_exon {
        // Zwei Exons mit einer Lücke von wenigen Basen: VEP rechnet darüber hinweg und trifft das Codon daneben.
        let n = f.len();
        f.retain(|x| !(*x == "start_lost" && hat_start && !start_weg || *x == "stop_lost" && !stopp_weg));
        if f.len() < n && f.iter().all(|x| x.contains("UTR") || x.contains("intron") || x.contains("splice")) {
            f.push("coding_sequence_variant");
        }
    }
    let mut setze = |weg: &str, dazu: &'static str| {
        f.retain(|x| *x != weg);
        if !f.contains(&dazu) {
            f.push(dazu);
        }
    };
    if start_weg && !im_exon {
        setze("start_retained_variant", "start_lost");
    }
    if stopp_weg {
        setze("stop_retained_variant", "stop_lost");
    }
    f.sort_by_key(|t| crate::csq::rank(t));
}

/// Ein Transkript ohne Stoppcodon (offenes Ende in GENCODE, non_stop_decay) kann keinen verlieren
/// oder behalten. VEP nennt am Ende seines CDS trotzdem `stop_lost` oder `stop_retained_variant`.
/// Bei Mitochondrien ergänzt der Poly-A-Schwanz ein angefangenes Stoppcodon. Trifft die Variante
/// einen Stopp mitten im CDS (`mitten`, etwa in OR12D1 oder SIGLEC16), geht der wirklich verloren.
pub(crate) fn ohne_stopp(tx: &crate::tx::Tx, v: &Var, mitten: bool, f: &mut Vec<&'static str>) {
    if mitten || !f.iter().any(|x| matches!(*x, "stop_lost" | "stop_retained_variant")) || !schalter_folge_rand() {
        return;
    }
    let (tr, code) = (&tx.translateable[..], crate::seq::CodonTable(tx.table));
    let ganz = tr.len().is_multiple_of(3);
    let ist = |c: Option<&[u8]>| c.is_some_and(|c| code.is_stop(c));
    if ganz && (tr.len() < 3 || ist(tr.get(tr.len() - 3..)) || ist(tx.utr3().and_then(|u| u.get(..3)))) || !ganz && tx.table == 2 {
        return;
    }
    f.retain(|x| !matches!(*x, "stop_lost" | "stop_retained_variant"));
    let im_cds = tx.coding.is_some_and(|c| v.start <= c.1 && v.end >= c.0);
    let benannt = |x: &&str| x.starts_with("start_") || x.starts_with("inframe_") || matches!(*x, "frameshift_variant" | "missense_variant" | "synonymous_variant" | "stop_gained" | "protein_altering_variant" | "coding_sequence_variant");
    if f.is_empty() || (im_cds && !f.iter().any(benannt)) {
        f.push("coding_sequence_variant");
        f.sort_by_key(|t| crate::csq::rank(t));
    }
}

/// Verschiebt ein Indel im CDS das Leseraster, kann die Folge nicht `inframe_…` heißen. VEP nennt sie
/// so bei einer Einfügung in ein angefangenes letztes Codon (`GAA|T` mit einem `A` mehr) und
/// `protein_altering_variant`, wenn an der Stelle sofort ein Stopp entsteht (UBOX5 c.1622_1625del).
pub(crate) fn raster_passt(tx: &crate::tx::Tx, v: &Var, f: &mut Vec<&'static str>) {
    let innen = tx.coding.is_some_and(|c| v.start >= c.0 && v.end <= c.1) && tx.exons.iter().any(|e| e.0 <= v.start && v.end <= e.1);
    if v.r.len().abs_diff(v.a.len()).is_multiple_of(3) || !innen || !schalter_folge_rand() {
        return;
    }
    let neuer_stopp = f.contains(&"stop_gained");
    let n = f.len();
    f.retain(|x| !(x.starts_with("inframe_") || (neuer_stopp && *x == "protein_altering_variant")));
    if f.len() < n && !f.iter().any(|x| matches!(*x, "frameshift_variant" | "incomplete_terminal_codon_variant")) {
        f.push("frameshift_variant");
        f.sort_by_key(|t| crate::csq::rank(t));
    }
}

/// Schalter `ANNO_STOPP_GLEICH=0`: Folge von Einfügungen am Stoppcodon wie bisher.
fn schalter_stopp_gleich() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_STOPP_GLEICH").map(|x| x != "0").unwrap_or(true))
}

/// VEP prüft bei Einfügungen, ob sie das Stoppcodon treffen, je Strang mit anderer Grenze und
/// nennt deshalb für dieselbe Änderung einmal stop_retained_variant und einmal nicht.
/// Hier entscheidet das Protein: Ist es gleich, bleibt nur der Stopp erhalten (taa>taGCTAa ist
/// keine inframe_insertion); ist das Raster verschoben, kann er nicht erhalten sein.
fn stopp_gleich(f: &mut Vec<&'static str>, w: Wirkung, neuer_stopp: bool, raster: bool, raster_weg: bool) {
    const LAENGE: &[&str] = &["frameshift_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant", "coding_sequence_variant"];
    let hat = |f: &Vec<&'static str>, x: &str| f.contains(&x);
    let dazu = match w {
        Wirkung::ProteinGleich if f.iter().any(|x| LAENGE.contains(x)) => "stop_retained_variant",
        Wirkung::Raster if hat(f, "stop_retained_variant") => {
            f.retain(|x| *x != "stop_retained_variant");
            if neuer_stopp && !hat(f, "stop_gained") {
                f.push("stop_gained");
            }
            "frameshift_variant"
        }
        // Die Länge ist kein Vielfaches von drei, "inframe" also falsch, auch wenn gleich ein Stopp folgt.
        Wirkung::StoppWeg | Wirkung::StoppNeu if schalter_folge_rand() && ((raster && hat(f, "inframe_insertion")) || (raster_weg && hat(f, "inframe_deletion"))) => "frameshift_variant",
        // Kurz vor einem CDS-Ende mitten im Codon (MT-ND3 c.343_344dup) dasselbe, ohne dass der Stopp erhalten wäre.
        Wirkung::StartDa if schalter_folge_rand() && raster && hat(f, "inframe_insertion") => {
            f.retain(|x| *x != "stop_retained_variant");
            "frameshift_variant"
        }
        Wirkung::StoppWeg if raster && hat(f, "inframe_insertion") => "frameshift_variant",
        Wirkung::StoppNeu if raster && f[..] == ["stop_gained"] => "frameshift_variant",
        _ => return,
    };
    f.retain(|x| !LAENGE.contains(x));
    if !hat(f, dazu) {
        f.push(dazu);
    }
}

/// Schalter `ANNO_HGVSP_PROTEIN=0`: HGVSp für Indels aus den Codons wie in VEP.
fn schalter_hgvsp_protein() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HGVSP_PROTEIN").map(|x| x != "0").unwrap_or(true))
}

/// Schalter `ANNO_HGVSC_ENDE=0`: Einfügung am Transkriptende wie in VEP. VEP verschiebt sie
/// eine Base zu weit und nennt als rechten Nachbarn eine Base, die es im Transkript nicht
/// gibt (c.727_*1insAGC bei einem CDS von 727 Basen ohne UTR; richtig c.726_727insCAG).
/// Reicht die Verschiebung noch weiter hinaus, nennt VEP gar keine HGVSc. Eine Variante, die
/// selbst über ein Ende reicht, schneidet VEP 116 ab; hier bleibt sie ohne HGVSc, wenn es
/// keine gleichwertige Lage ganz im Transkript gibt.
fn schalter_hgvsc_ende() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HGVSC_ENDE").map(|x| x != "0").unwrap_or(true))
}

/// Nach `n` gleichen Aminosäuren fallen `weg` weg und `neu` kommt dazu: del, dup, ins,
/// Austausch oder delins. `n` ist größtmöglich, die Angabe steht damit am weitesten hinten.
fn aenderung(rp: &[u8], n: usize, weg: usize, neu: &[u8], r3: &dyn Fn(usize) -> String) -> String {
    let bereich = |a: usize, b: usize| if a == b { r3(a) } else { format!("{}_{}", r3(a), r3(b)) };
    if neu.is_empty() {
        return format!("{}del", bereich(n, n + weg - 1));
    }
    if weg == 0 {
        if n >= neu.len() && rp[n - neu.len()..n] == *neu {
            return format!("{}dup", bereich(n - neu.len(), n - 1));
        }
        return format!("{}ins{}", bereich(n - 1, n), seq3(neu));
    }
    if weg == 1 && neu.len() == 1 {
        return format!("{}{}", r3(n), seq3(neu));
    }
    format!("{}delins{}", bereich(n, n + weg - 1), seq3(neu))
}

/// `_clip_alleles`.
fn clip(n: &mut Notation, protein: bool, v116: bool) {
    n.original_ref = Some(n.r.clone());
    let mut r = n.r.clone();
    let mut a = n.a.clone();
    let mut start = n.start;
    let mut end = n.end;
    let mut preseq = Vec::new();
    for _ in 0..n.r.len() {
        let cr = r.first().copied();
        let ca = a.first().copied();
        if protein && cr == Some(b'*') && ca == Some(b'*') {
            n.typ = "=".into();
            return;
        }
        if let (Some(x), true) = (cr, cr == ca) {
            start += 1;
            r.remove(0);
            a.remove(0);
            preseq.push(x);
        } else if cr.is_none() && ca.is_none() {
            // Perl: substr("",0,1) eq substr("",0,1) -> beide leer, gleich.
            start += 1;
        } else {
            break;
        }
    }
    let len = r.len();
    for _ in 0..len {
        let cr = r.last().copied();
        let ca = a.last().copied();
        if cr == ca {
            r.pop();
            a.pop();
            end -= 1;
        } else {
            break;
        }
    }
    n.a = a;
    n.r = r;
    n.start = start;
    n.end = end;
    n.preseq = preseq;
    if v116 {
        // VEP 116: eine Kette (if/elsif); `numbering` ist bei HGVSc beim
        // Kürzen noch nicht gesetzt, die Dup-Prüfung greift dort also nie.
        if protein && n.a == n.r {
            n.typ = "=".into();
        } else if n.r != b"-" && n.r.len() == 1 && n.a.len() == 1 && n.a != n.r {
            n.typ = ">".into();
        } else if n.r.is_empty() && !n.a.is_empty() {
            n.typ = "ins".into();
        } else if !n.r.is_empty() && n.a.is_empty() {
            n.typ = "del".into();
        }
        return;
    }
    if protein && n.a == n.r {
        n.typ = "=".into();
    }
    if n.r.is_empty() && !n.a.is_empty() {
        n.typ = "ins".into();
    }
    if !n.r.is_empty() && n.a.is_empty() {
        n.typ = "del".into();
    }
}

/// Schalter ANNO_HGVSC_DIREKT=0: HGVSc wie vorher mit format! bauen.
fn schalter_hgvsc_direkt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HGVSC_DIREKT").map(|v| v != "0").unwrap_or(true))
}

fn s(v: &[u8]) -> String {
    String::from_utf8_lossy(v).to_string()
}

impl<'a> Ctx<'a> {
    fn var_class_indel(&self) -> bool {
        (self.v.r.is_empty() && !self.v.a.is_empty()) || (self.v.a.is_empty() && !self.v.r.is_empty())
    }

    /// Verschiebung für dieses Transkript (nur reine Einfügung/Löschung).
    pub(crate) fn shift(&self, chrom: &[u8]) -> Option<Shift> {
        if !self.var_class_indel() {
            return None;
        }
        genomic_shift(chrom, self.v.start, self.v.end, &self.v.r, &self.v.a, self.tx.strand, self.v116())
    }

    /// `_get_cDNA_position` für eine Position im Transkriptausschnitt (1-basiert).
    fn cdna_position(&self, p: i64) -> Option<String> {
        if crate::tx::schalter_exon_ord() {
            return self.cdna_position_zahl(p);
        }
        self.cdna_position_text(p)
    }

    /// Endet das Stoppcodon genau am Exonende, nennt VEP die erste Intronbase c.*1 und damit
    /// eine Base des nächsten Exons. Nach HGVS ist es c.N+1 mit der letzten Base des CDS.
    /// Schalter `ANNO_HGVSC_STOPP=0`: wie VEP.
    fn intron_nach_stopp(&self) -> bool {
        static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        self.v116() && *S.get_or_init(|| std::env::var("ANNO_HGVSC_STOPP").map(|x| x != "0").unwrap_or(true))
    }

    /// Beginnt das CDS mitten in einem Codon, zählen CDS_position, HGVSp und die HGVSc einer SNV
    /// die fehlenden Basen mit. VEP lässt sie bei Indels und Introns weg: gleiche Base, zwei Namen.
    /// Schalter `ANNO_HGVSC_PHASE=0`: wie VEP.
    fn phase(&self) -> i64 {
        static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        let an = self.v116() && *S.get_or_init(|| std::env::var("ANNO_HGVSC_PHASE").map(|x| x != "0").unwrap_or(true));
        if an { self.tx.start_phase.max(0) } else { 0 }
    }

    /// Wie `cdna_position_text`, aber mit Zahlen statt Zwischentext und ohne
    /// sortierte Exon-Liste, wenn die Exons schon geordnet sind (chr21
    /// callgrind: 3.300 Befehle je Aufruf, davon der Großteil Text).
    fn cdna_position_zahl(&self, p: i64) -> Option<String> {
        let tx = self.tx;
        let strand = tx.strand;
        let pos = if strand > 0 { tx.start + p - 1 } else { tx.end - p + 1 };
        let ex = &tx.exons;
        let ord = tx.exon_ord();
        let n = ord.len();
        let order = |k: usize| ord.get(k);
        // (Koordinate, Versatz mit Vorzeichen '+' oder '-')
        let mut cp: Option<(i64, Option<(bool, i64)>)> = None;
        for k in 0..n {
            let i = order(k);
            let (es, ee) = ex[i];
            if pos > ee {
                continue;
            }
            if pos >= es {
                cp = Some((tx.exon_cdna[i].0 + if strand > 0 { pos - es } else { ee - pos }, None));
                break;
            }
            let prev = order(if k == 0 { n - 1 } else { k - 1 });
            let up = (pos - ex[prev].1).abs();
            let down = (es - pos).abs();
            cp = Some(if up < down || (up == down && strand >= 0) {
                if strand >= 0 { (tx.exon_cdna[prev].1, Some((true, up))) } else { (tx.exon_cdna[prev].0, Some((false, up))) }
            } else if strand >= 0 {
                (tx.exon_cdna[i].0, Some((false, down)))
            } else {
                (tx.exon_cdna[i].1, Some((true, down)))
            });
            break;
        }
        let (coord, mut off) = cp?;
        // Der Text-Weg liest nur führende Ziffern: negative Koordinate = None.
        if coord < 0 {
            return None;
        }
        let mut o = String::with_capacity(16);
        let mut star = false;
        let mut plus_weg = false;
        if let Some(stop) = tx.cdna_coding_end {
            if coord > stop {
                o.push('*');
                crate::csq::zahl_i(&mut o, coord - stop);
                star = true;
            } else if coord == stop && off.is_some() && !self.intron_nach_stopp() {
                plus_weg = true;
                o.push('*');
                star = true;
            }
        }
        if !star {
            if let Some(st) = tx.cdna_coding_start {
                let mut c = coord;
                if c >= st {
                    c += 1 + self.phase();
                }
                crate::csq::zahl_i(&mut o, c - st);
            } else {
                crate::csq::zahl_i(&mut o, coord);
            }
        }
        if let Some((plus, x)) = off.take() {
            if plus {
                if !plus_weg {
                    o.push('+');
                }
            } else {
                o.push('-');
            }
            crate::csq::zahl_i(&mut o, x);
        }
        Some(o)
    }

    fn cdna_position_text(&self, p: i64) -> Option<String> {
        let tx = self.tx;
        let strand = tx.strand;
        let pos = if strand > 0 { tx.start + p - 1 } else { tx.end - p + 1 };
        let order = tx.sorted_exons();
        let n = order.len();
        let cstart = |i: usize| tx.exon_cdna[i].0;
        let cend = |i: usize| tx.exon_cdna[i].1;
        let mut cp: Option<String> = None;
        for k in 0..n {
            let i = order[k];
            let (es, ee) = tx.exons[i];
            if pos > ee {
                continue;
            }
            if pos >= es {
                let c = cstart(i) + if strand > 0 { pos - es } else { ee - pos };
                cp = Some(c.to_string());
                break;
            }
            let prev = order[if k == 0 { n - 1 } else { k - 1 }];
            let up = (pos - tx.exons[prev].1).abs();
            let down = (es - pos).abs();
            if up < down || (up == down && strand >= 0) {
                cp = Some(if strand >= 0 { format!("{}+{}", cend(prev), up) } else { format!("{}-{}", cstart(prev), up) });
            } else {
                cp = Some(if strand >= 0 { format!("{}-{}", cstart(i), down) } else { format!("{}+{}", cend(i), down) });
            }
            break;
        }
        let cp = cp?;
        // ([0-9]+)([\+\-][0-9]+)?
        let digits: String = cp.chars().take_while(|c| c.is_ascii_digit()).collect();
        let rest = &cp[digits.len()..];
        let mut off: Option<String> = if rest.is_empty() { None } else { Some(rest.to_string()) };
        let coord: i64 = digits.parse().ok()?;
        let mut coord_s: String = coord.to_string();
        let mut star = false;
        if let Some(stop) = tx.cdna_coding_end {
            if coord > stop {
                coord_s = format!("*{}", coord - stop);
                star = true;
            } else if coord == stop && off.is_some() && !self.intron_nach_stopp() {
                off = off.map(|o| o.replace('+', ""));
                coord_s = "*".to_string();
                star = true;
            }
        }
        if let (Some(st), false) = (tx.cdna_coding_start, star) {
            let mut c = coord;
            if c >= st {
                c += 1 + self.phase();
            }
            c -= st;
            coord_s = c.to_string();
        }
        Some(format!("{}{}", coord_s, off.unwrap_or_default()))
    }

    /// HGVSc (`hgvs_transcript`). `chrom` ist die ganze Chromosomensequenz.
    pub fn hgvsc(&self, chrom: &[u8], sh: &Option<Shift>) -> Option<String> {
        let tx = self.tx;
        let v = self.v;
        if !v.a.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        let mut off = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let mut alt: Vec<u8> = match sh {
            Some(x) if v.r.is_empty() => x.hgvs_allele.clone(),
            _ => v.a.clone(),
        };
        let tlen = tx.end - tx.start + 1;
        let v116 = self.v116();
        let (mut vs, mut ve) = if tx.strand < 0 { (tx.end - v.end + 1, tx.end - v.start + 1) } else { (v.start - tx.start + 1, v.end - tx.start + 1) };
        if v116 && schalter_hgvsc_ende() {
            // Reicht über ein Ende hinaus: nur benennen, wenn eine gleichwertige Lage ganz im
            // Transkript liegt. VEP 116 schneidet ab und beschreibt damit eine kleinere Änderung.
            if vs > tlen || ve > tlen {
                let d = ve - tlen;
                let (a, b) = if tx.strand < 0 { (v.start - 1, v.end) } else { (v.start - 1 - d, v.end - d) };
                if !v.a.is_empty() || d < 1 || vs - d < 1 || a < 0 || chrom.get(a as usize..(a + d) as usize)? != chrom.get(b as usize..(b + d) as usize)? {
                    return None;
                }
                (vs, ve, off) = (vs - d, ve - d, 0);
            }
        } else if v116 {
            // VEP 116 `_var2transcript_slice_coords`: an die Transkriptgrenzen klemmen.
            if (vs < 1 && ve < 1) || (vs > tlen && ve > tlen) {
                return None;
            }
            vs = vs.clamp(1, tlen);
            ve = ve.clamp(1, tlen);
        } else if vs < 1 || ve < 1 || vs > tlen || ve > tlen {
            return None;
        }
        if !alt.is_empty() && tx.strand < 0 {
            alt = revcomp(&alt);
        }
        if tlen < ve + off {
            if !(v116 && off > 0 && ve <= tlen && schalter_hgvsc_ende()) {
                return None;
            }
            // Nur bis zum Transkriptende schieben.
            let zu_weit = ve + off - tlen;
            off -= zu_weit;
            if v.r.is_empty() {
                alt.rotate_right((zu_weit % v.a.len() as i64) as usize);
            }
        }
        if vs + off < 1 || ve + off < 1 {
            return None;
        }
        let slice = TxSlice { chrom, start: tx.start, end: tx.end, strand: tx.strand };
        let mut n = variant_notation(&alt, &slice, vs + off, ve + off, v116)?;
        if v116 && n.typ == "ins" && off > 0 && vs + off == tlen + 1 && schalter_hgvsc_ende() {
            alt.rotate_right(1);
            n = variant_notation(&alt, &slice, vs + off - 1, ve + off - 1, v116)?;
        }
        if n.typ != "dup" {
            clip(&mut n, false, v116);
        }
        let same_pos = n.start == n.end;
        let (st, en): (String, String);
        if let (true, Some(cs), Some(_)) = (v.r.len() == 1 && v.a.len() == 1 && self.pre.exon, self.cds_start, self.cds_end) {
            st = cs.to_string();
            en = st.clone();
        } else {
            st = self.cdna_position(n.start)?;
            en = if same_pos { st.clone() } else { self.cdna_position(n.end)? };
        }
        let parse = |x: &str| -> (i64, i64) {
            // (\-?[0-9]+)\+?(\-?[0-9]+)? ungeankert: erste Zahl suchen.
            let b = x.as_bytes();
            let mut i = 0;
            while i < b.len() && !(b[i].is_ascii_digit() || (b[i] == b'-' && i + 1 < b.len() && b[i + 1].is_ascii_digit())) {
                i += 1;
            }
            let mut j = i;
            if j < b.len() && b[j] == b'-' {
                j += 1;
            }
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            let a: i64 = x[i..j].parse().unwrap_or(0);
            let mut k = j;
            if k < b.len() && b[k] == b'+' {
                k += 1;
            }
            let mut m = k;
            if m < b.len() && b[m] == b'-' {
                m += 1;
            }
            let m0 = m;
            while m < b.len() && b[m].is_ascii_digit() {
                m += 1;
            }
            let o: i64 = if m > m0 { x[k..m].parse().unwrap_or(0) } else { 0 };
            (a, o)
        };
        let (es, is) = parse(&st);
        let (ee, ie) = if same_pos { (es, is) } else { parse(&en) };
        let (mut st, mut en) = (st, en);
        if (es > ee || (es == ee && is > ie)) && !en.contains('*') {
            std::mem::swap(&mut st, &mut en);
        }
        let numbering = if tx.cdna_coding_start.is_some() { "c" } else { "n" };
        if schalter_hgvsc_direkt() {
            // Ein String statt vier format!-Aufrufen (chr21 callgrind: format
            // war 15 % der Befehle im CSQ-Teil); gleiche Ausgabe.
            let typ = n.typ.as_str();
            let gut = matches!(typ, ">" | "inv" | "del" | "dup" | "delins" | "ins") || typ.starts_with('[');
            if !gut {
                return None;
            }
            let mut o = String::with_capacity(tx.id.len() + tx.version.len() + st.len() + en.len() + n.r.len() + n.a.len() + 12);
            o.push_str(&tx.id);
            if !tx.version.is_empty() {
                o.push('.');
                o.push_str(&tx.version);
            }
            o.push(':');
            o.push_str(numbering);
            o.push('.');
            if typ == ">" || (typ == "inv" && n.r.len() == 1) {
                o.push_str(&st);
                o.push_str(&String::from_utf8_lossy(&n.r));
                o.push('>');
                o.push_str(&String::from_utf8_lossy(&n.a));
                return Some(o);
            }
            o.push_str(&st);
            if st != en {
                o.push('_');
                o.push_str(&en);
            }
            match typ {
                "delins" => {
                    o.push_str("delins");
                    o.push_str(&String::from_utf8_lossy(&n.a));
                }
                "ins" => {
                    o.push_str("ins");
                    o.push_str(&String::from_utf8_lossy(&n.a));
                }
                _ => o.push_str(typ),
            }
            return Some(o);
        }
        let coords = if st == en { st.clone() } else { format!("{st}_{en}") };
        let body = match n.typ.as_str() {
            ">" => format!("{}{}>{}", st, s(&n.r), s(&n.a)),
            "inv" if n.r.len() == 1 => format!("{}{}>{}", st, s(&n.r), s(&n.a)),
            "del" | "inv" | "dup" => format!("{}{}", coords, n.typ),
            "delins" => format!("{}delins{}", coords, s(&n.a)),
            "ins" => format!("{}ins{}", coords, s(&n.a)),
            t if t.starts_with('[') => format!("{}{}", coords, t),
            _ => return None,
        };
        Some(format!("{}:{}.{}", tx.id_v(), numbering, body))
    }

    /// Reicht nur die verschobene Lage in ein Intron, gibt es keinen Proteinnamen. Die Folge
    /// richtet sich dann nach der Lage aus der VCF, die ganz im Exon liegt.
    pub(crate) fn wirkung_in_vcf_lage(&mut self) {
        if self.wirkung.is_none() && self.pre.coding && self.v.r.len() != self.v.a.len() && self.v116() && schalter_hgvsp_protein() && self.v.a.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            self.hgvsp_protein(&None);
        }
    }

    /// 3'-Verschiebung höchstens bis zum Transkriptende; dahinter fände HGVSp keine Stelle im CDS.
    /// Eine Einfügung bleibt vor der letzten Base, damit beide Nachbarn im Transkript liegen.
    pub(crate) fn im_transkript(&self, sh: Option<Shift>) -> Option<Shift> {
        let (tx, v) = (self.tx, self.v);
        let mut x = sh?;
        let platz = if tx.strand < 0 { v.start - tx.start } else { tx.end - v.end } - i64::from(v.r.is_empty());
        let zu_weit = x.len - platz;
        if zu_weit <= 0 || platz < 0 || !self.v116() || !schalter_hgvsc_ende() {
            return Some(x);
        }
        x.len = platz;
        for s in [&mut x.seq, &mut x.hgvs_allele] {
            let k = (zu_weit % s.len().max(1) as i64) as usize;
            if tx.strand < 0 {
                s.rotate_left(k);
            } else {
                s.rotate_right(k);
            }
        }
        Some(x)
    }

    /// HGVSp (`hgvs_protein`).
    pub fn hgvsp(&mut self, sh: &Option<Shift>) -> Option<String> {
        let tx = self.tx;
        let v = self.v;
        if !v.a.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        if self.v116() && schalter_hgvsp_protein() {
            if let Some(x) = self.hgvsp_protein(sh) {
                return x;
            }
        }
        if !self.pre.coding {
            return None;
        }
        let l = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let goff = l * tx.strand as i64;
        // Proteinkoordinaten an der verschobenen Stelle.
        let (ts, te) = if l != 0 {
            first_last(&tx.genomic2pep(v.start + goff, v.end + goff))
        } else {
            (self.tl_start, self.tl_end)
        };
        let (ts, te) = match (ts, te) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return None,
        };
        if tx.protein_id.is_empty() {
            return None;
        }
        let ref_name = tx.protein_id.clone();
        // Allel-Sequenzen (gedreht, wie shift_feature_seqs).
        let mut alt_vf = v.a.clone();
        let (alt_pep, ref_pep);
        if l != 0 {
            let mut k = l;
            if tx.strand < 0 {
                k = alt_vf.len() as i64 - l;
            }
            if !alt_vf.is_empty() {
                for _ in 0..k.max(0) {
                    alt_vf.rotate_left(1);
                }
            }
            self.hgvs_alt = Some(alt_vf.clone());
            let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
            let ph = tx.start_phase.max(0);
            let cds_sh = first_last(&tx.genomic2cds(v.start + goff, v.end + goff));
            let cds_sh = (cds_sh.0.map(|x| x + ph), cds_sh.1.map(|x| x + ph));
            self.hgvs_cds_sh = Some(cds_sh);
            let (_, ap) = codon_pep(tx, &alt_vf, &alt_fs, (Some(ts), Some(te)), cds_sh);
            alt_pep = ap;
            // Referenz: bei Löschung die gedrehten gelöschten Basen, bei Einfügung "-".
            // Die CDS-Koordinaten sind bei VEP an dieser Stelle in beiden
            // Fällen die verschobenen (Zwischenspeicher aus _get_alternate_cds).
            let (ref_vf, ref_cds) = if v.a.is_empty() { (sh.as_ref().unwrap().seq.clone(), cds_sh) } else { (v.r.clone(), cds_sh) };
            let ref_fs = if tx.strand < 0 { revcomp(&ref_vf) } else { ref_vf.clone() };
            let (_, mut rp) = codon_pep(tx, &ref_vf, &ref_fs, (Some(ts), Some(te)), ref_cds);
            // Das Referenzpeptid bekommt auch hier die SeqEdits (VEP `peptide`
            // für is_reference, an den verschobenen Proteinkoordinaten).
            self.seq_edits(Some(ts), Some(te), &mut rp);
            ref_pep = rp;
        } else {
            alt_pep = self.alt.peptide.clone();
            ref_pep = self.refa.peptide.clone();
        }
        let r = ref_pep?;
        if r.is_empty() {
            return None;
        }
        let mut n = Notation { start: ts, end: te, r: r.clone(), a: alt_pep.clone().unwrap_or_default(), typ: String::new(), preseq: Vec::new(), original_ref: None };
        let alt_defined = alt_pep.is_some();
        if alt_defined && n.a != n.r {
            clip(&mut n, true, self.v116());
        }
        // _get_hgvs_protein_type
        // VEP rechnet hier mit den CDS-Koordinaten, die beim Übersetzen des
        // verschobenen Allels zwischengespeichert wurden (verschobene Stelle).
        let fs = match self.hgvs_cds_sh {
            Some(c) => {
                let pc = self.partial_codon();
                match c {
                    (Some(a), Some(b)) if !pc => (v.a.len() as i64 - (b - a + 1)).abs() % 3 != 0,
                    _ => false,
                }
            }
            None => self.frameshift(),
        };
        if fs {
            n.typ = "fs".into();
        } else if alt_defined {
            if let Some(p) = n.r.iter().position(|&c| c == b'*') {
                n.r[p] = b'X';
            }
            if let Some(p) = n.a.iter().position(|&c| c == b'*') {
                n.a[p] = b'X';
            }
            let (rl, al) = (n.r.len(), n.a.len());
            n.typ = if n.r == b"-" || rl == 0 {
                "ins".into()
            } else if al == 0 || n.a == b"-" {
                "del".into()
            } else if rl == 1 && al == 1 {
                ">".into()
            } else if (al > 0 && rl > 0 && al != rl) || (al > 1 && rl > 1) {
                "delins".into()
            } else {
                ">".into()
            };
        } else {
            let rl = v.r.len();
            let al = alt_vf.len();
            if al > 1 {
                n.typ = if n.start == n.end + 1 {
                    "ins".into()
                } else if n.start != n.end {
                    "delins".into()
                } else {
                    ">".into()
                };
            } else if rl > 1 {
                n.typ = "del".into();
            } else {
                return None;
            }
        }
        // _get_hgvs_peptides
        let peptide = tx.peptide.clone();
        let mut alt_s: String;
        let mut ref_s: String;
        if n.typ == "fs" {
            // _get_fs_peptides: alternative CDS an der unverschobenen Stelle mit gedrehtem Allel.
            let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
            let (cs, ce) = self.hgvs_cds()?;
            let acds = alternate_cds(tx, &alt_fs, cs, ce)?;
            let at = protein(tx, &acds);
            let mut rt = peptide.clone();
            rt.push(b'*');
            n.start = ts;
            if n.start > at.len() as i64 {
                n.a = b"del".to_vec();
                n.typ = "del".into();
            } else {
                while n.start <= at.len() as i64 {
                    n.r = perl_substr(&rt, n.start - 1, 1);
                    n.a = perl_substr(&at, n.start - 1, 1);
                    if n.r == b"*" && n.a == b"*" {
                        n.typ = "=".into();
                        break;
                    }
                    if n.r != n.a {
                        break;
                    }
                    n.start += 1;
                }
            }
        } else if n.typ == "ins" {
            self.post_var_shift(&mut n, &peptide);
            if !n.a.contains(&b'*') {
                self.peptide_dup(&mut n);
            }
            if n.typ == "dup" {
                let a = s(&n.a);
                return self.protein_format(&ref_name, n, a, String::new());
            }
            let min = n.start.min(n.end);
            let mut rt = peptide.clone();
            if let Some(o) = &n.original_ref {
                if o.first() == Some(&b'*') {
                    rt.extend_from_slice(o);
                }
            }
            if rt.len() as i64 <= min {
                return None;
            }
            n.r = perl_substr(&rt, min - 1, 2);
            if n.r.is_empty() {
                return None;
            }
        } else if n.typ == "del" {
            self.post_var_shift(&mut n, &peptide);
        }
        ref_s = if n.r == b"-" { "-".into() } else { seq3(&n.r) };
        alt_s = if n.a == b"-" { "del".into() } else { seq3(&n.a) };
        if self.start_lost() {
            alt_s = "?".into();
            n.typ = String::new();
        } else if n.typ == "del" {
            if ref_s.chars().any(|c| c.is_alphanumeric() || c == '_') {
                alt_s = "del".into();
            } else {
                // _get_del_peptides
                let (cs, ce) = self.hgvs_cds()?;
                let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
                let acds = alternate_cds(tx, &alt_fs, cs, ce)?;
                let st = ts - 1;
                let at = perl_substr(&protein(tx, &acds), st, i64::MAX / 4);
                let a0: Vec<u8> = at.split(|&c| c == b'*').next().unwrap_or(&[]).to_vec();
                let rr = perl_substr(&peptide, st, i64::MAX / 4);
                let mut m = Notation { start: ts, end: n.end, r: rr, a: a0, typ: n.typ.clone(), preseq: Vec::new(), original_ref: None };
                clip(&mut m, true, self.v116());
                n.start = m.start;
                n.end = m.end;
                n.typ = m.typ.clone();
                alt_s = seq3(&m.a);
                ref_s = seq3(&m.r);
            }
        } else if n.typ == "fs" {
            ref_s = ref_s.chars().take(3).collect();
        }
        ref_s = ref_s.replace("Xaa", "Ter");
        alt_s = alt_s.replace("Xaa", "Ter");
        self.protein_format(&ref_name, n, alt_s, ref_s)
    }

    /// HGVSp aus dem Vergleich beider Proteine, so wie HGVS sie festlegt: verändertes CDS
    /// übersetzen, erste abweichende Aminosäure suchen, Änderung benennen. VEP setzt die
    /// Angabe dagegen aus den betroffenen Codons zusammen und liegt dabei in Randfällen
    /// daneben (gedrehtes Allel, wenn die Verschiebung länger als das Allel ist; Einfügung
    /// direkt vor dem Stopp; Stoppverlust durch Indels). Maßgeblich ist die nach 3' verschobene
    /// Lage, wie bei HGVSc; sie darf vom CDS ins 3'-UTR reichen, aber nicht über ein Intron.
    /// None: Weg wie VEP (SNV, Startcodon, Stopp im Referenzprotein). Some(None): keine
    /// Angabe möglich.
    fn hgvsp_protein(&mut self, sh: &Option<Shift>) -> Option<Option<String>> {
        let (tx, v) = (self.tx, self.v);
        let mut tr = std::borrow::Cow::Borrowed(&tx.translateable[..]);
        if tx.protein_id.is_empty() || tr.len() < 3 {
            return None;
        }
        // Manche Transkripte gelten als am CDS-Ende unvollständig, obwohl das Stoppcodon noch
        // im Exon steht (CRACD ENST00000646253): Es gehört dann zum Protein dazu.
        let mut utr3 = tx.utr3().unwrap_or(&[]);
        let code = CodonTable(tx.table);
        if tr.len() % 3 == 0 && utr3.len() >= 3 && !code.is_stop(&tr[tr.len() - 3..]) && code.is_stop(&utr3[..3]) {
            tr.to_mut().extend_from_slice(&utr3[..3]);
            utr3 = &utr3[3..];
        }
        let snv = v.r.len() == 1 && v.a.len() == 1;
        let sh = sh.as_ref().filter(|x| x.len != 0);
        if let Some(x) = sh {
            // Führt die Verschiebung über die Lücke zwischen zwei Exons (PEG10: 2 Basen, für die
            // Verschiebung des Leserasters), ist die Lage in der mRNA nicht gleichwertig.
            let g = x.len * tx.strand as i64;
            let weg = tx.genomic2cdna(v.start.min(v.start + g), v.end.max(v.end + g).max(v.start.max(v.start + g)));
            if weg.len() > 1 && matches!((weg.first(), weg.last()), (Some(Seg::Coord(..)), Some(Seg::Coord(..)))) && self.pre.coding {
                return self.hgvsp_protein(&None);
            }
        }
        let goff = sh.map_or(0, |x| x.len * tx.strand as i64);
        // Beide Enden im Exon. Dazwischen dürfen ganze Introns fehlen: Dann bleiben zwei
        // Exonstücke ohne Spleißstelle aneinander und das Leseraster ist bekannt.
        let teile = tx.genomic2cdna(v.start + goff, v.end + goff);
        let (Some(&Seg::Coord(a, _)), Some(&Seg::Coord(_, b))) = (teile.first(), teile.last()) else { return None };
        // CDS-Koordinaten ab 1; bei einer Einfügung ist cs = ce + 1.
        let ab = tx.cdna_coding_start? - 1 - tx.start_phase.max(0);
        let (cs, ce) = (a - ab, b - ab);
        let gleich = ce - cs + 1 == v.r.len() as i64;
        let endet_mit_stopp = tr.len() % 3 == 0 && code.is_stop(&tr[tr.len() - 3..]);
        if cs.min(ce + 1) > tr.len() as i64 && gleich && endet_mit_stopp {
            // Gleichwertig zu einer Änderung nur hinter dem Stoppcodon.
            self.wirkung = Some(Wirkung::NurUtr3);
        }
        if ce < 1 || cs > tr.len() as i64 || (cs > ce && (cs < 2 || ce >= tr.len() as i64)) || (teile.len() == 1) != gleich {
            return None;
        }
        if !self.pre.coding && cs > ce {
            // Erst durch die Verschiebung im CDS: nur wenn auch die eingefügten Basen, an die
            // vorige Stelle gelegt, im Exon bleiben. Sonst entscheidet das Spleißen (p.?).
            let n = v.a.len() as i64 - 1;
            let g = if tx.strand < 0 { v.start + goff } else { v.end + goff - n };
            if !matches!(tx.genomic2cdna(g, g + n)[..], [Seg::Coord(..)]) {
                return None;
            }
        }
        // Erstes betroffenes Codon; bei einer Einfügung zwischen zwei Codons das linke.
        let ts = (cs.min(ce).max(1) + 2) / 3;
        let stopp = endet_mit_stopp;
        let mut rp = tx.peptide.clone();
        if !stopp && ts > rp.len() as i64 {
            // Angeschnittenes letztes Codon eines unvollständigen Transkripts.
            return Some(None);
        }
        if rp.is_empty() || (snv && !self.stop_lost()) {
            return None;
        }
        if stopp {
            rp.push(b'*');
        }
        let mut al = v.a.clone();
        if let Some(x) = sh.filter(|_| !al.is_empty()) {
            let k = (x.len % al.len() as i64) as usize;
            if tx.strand < 0 {
                al.rotate_right(k);
            } else {
                al.rotate_left(k);
            }
        }
        // Verändertes CDS mit 3'-UTR.
        let ganz = [&tr[..], utr3].concat();
        let mut acds = ganz.clone();
        let geaendert_bis = cs + al.len() as i64 - 1;
        acds.splice((cs.max(1) - 1) as usize..(ce as usize).min(ganz.len()), if tx.strand < 0 { revcomp(&al) } else { al });
        let start_gleich = acds.get(..3) == Some(&tr[..3]) || (mt_start(tx, &tr) && mt_start(tx, &acds));
        if cs < 1 || (ts == 1 && !start_gleich) {
            if tx.cds_start_nf || tx.start_phase > 0 {
                return None;
            }
            // Gleichwertig zu einer Änderung nur im 5'-UTR (A|ATG mit c.1del oder c.1dup):
            // Start und CDS stehen danach unverändert da.
            let vor = tx.utr5().unwrap_or(&[]);
            let vor = &vor[..vor.len().saturating_sub((1 - cs).max(0) as usize)];
            let start_da = [vor, &acds[..]].concat().ends_with(&ganz);
            self.wirkung = Some(if start_da { Wirkung::NurUtr5 } else { Wirkung::StartWeg });
            return Some(Some(format!("{}:p.Met1{}", tx.protein_id, if start_da { '=' } else { '?' })));
        }
        self.wirkung = Some(Wirkung::StartDa);
        if rp[..rp.len() - usize::from(stopp)].contains(&b'*') {
            // Stopp mitten im Referenzprotein: Weg wie VEP, nur nicht als verlorener Start.
            // Bei einer Einfügung am Ende, die den letzten Stopp stehen lässt, ist es gleich.
            if self.start_lost() {
                return Some(None);
            }
            if stopp && v.r.is_empty() && schalter_stopp_gleich() && protein(tx, &acds).get(..rp.len()) == Some(&rp[..]) {
                self.wirkung = Some(Wirkung::ProteinGleich);
                let i = (ts as usize - 1).min(rp.len() - 1);
                return Some(Some(format!("{}:p.{}{}=", tx.protein_id, seq3(&rp[i..i + 1]), i + 1)));
            }
            return None;
        }
        let diff = v.a.len() as i64 - (ce - cs + 1);
        let raster = diff % 3 != 0;
        let mut ap = protein(tx, &acds);
        if tx.non_atg_start && !ap.is_empty() {
            ap[0] = b'M';
        }
        for &p in &tx.seleno {
            // Selenocystein vor der Änderung bleibt; dahinter nur im selben Leseraster.
            let q = if p * 3 < cs { p } else if !raster && p * 3 - 2 > ce { p + diff / 3 } else { continue };
            if let Some(x) = ap.get_mut((q - 1) as usize).filter(|x| **x == b'*') {
                *x = b'U';
            }
        }
        if let Some(i) = ap.iter().position(|&c| c == b'*') {
            ap.truncate(i + 1);
        }
        let n = rp.iter().zip(&ap).take_while(|(a, b)| a == b).count();
        if n == 0 {
            return None;
        }
        let kopf = format!("{}:p.", tx.protein_id);
        let r3 = |i: usize| format!("{}{}", seq3(&rp[i..i + 1]), i + 1);
        // Unbekannte Aminosäuren (N im CDS, unvollständiger Anfang ausgenommen): Weg wie VEP.
        if rp[1..].contains(&b'X') || ap[1..].contains(&b'X') {
            return None;
        }
        if rp == ap && raster && !stopp {
            self.wirkung = Some(Wirkung::OffenesEnde);
            return Some(None);
        }
        if rp == ap {
            self.wirkung = Some(Wirkung::ProteinGleich);
            let i = (ts as usize - 1).min(rp.len() - 1);
            return Some(Some(format!("{kopf}{}=", r3(i))));
        }
        if n == rp.len() {
            // Unvollständiges Protein: die Änderung liegt hinter dem bekannten Teil. Benennen
            // lässt sich dort nur eine Verdopplung, für alles andere fehlt der rechte Nachbar.
            let neu = &ap[n..];
            let dup = !raster && diff > 0 && n > neu.len() && rp[n - neu.len()..] == *neu;
            return Some(dup.then(|| kopf + &aenderung(&rp, n, 0, neu, &r3)));
        }
        let ende = ap.last() == Some(&b'*');
        let rest = &ap[n..];
        // Bleibt der ursprüngliche Stopp (oder das offene Ende) an seinem Platz?
        let gleich_ende = !raster && ap.len() as i64 == rp.len() as i64 + diff / 3 && ende == stopp;
        // Beginnt vor dem Stoppcodon und schließt es ein: nach HGVS eine Rasterverschiebung.
        let am_stopp = stopp && cs.max(ce) > rp.len() as i64 * 3 - 3;
        let o = if gleich_ende {
            let mut m = 0;
            while m < rp.len() - n && m < rest.len() && rp[rp.len() - 1 - m] == ap[ap.len() - 1 - m] {
                m += 1;
            }
            let (weg, neu) = (&rp[n..rp.len() - m], &ap[n..ap.len() - m]);
            self.wirkung = Some(Wirkung::StoppDa(match (weg.len(), neu.len()) {
                (0, _) => "inframe_insertion",
                (_, 0) => "inframe_deletion",
                (1, 1) => "missense_variant",
                _ => "protein_altering_variant",
            }));
            aenderung(&rp, n, weg.len(), neu, &r3)
        } else if rest == b"*" {
            self.wirkung = Some(Wirkung::StoppNeu);
            format!("{}Ter", r3(n))
        } else if rp[n] == b'*' {
            self.wirkung = Some(Wirkung::StoppWeg);
            // Lage des neuen Stopps im angehängten Stück (HGVS). VEP zählt eins weniger, die
            // Zahl der neuen Aminosäuren. Hb Constant Spring steht in ClinVar als Ter143Glnext32.
            let k = if ende { rest.len().to_string() } else { "?".into() };
            format!("{}{}extTer{k}", r3(n), seq3(&rest[..rest.len().min(1)]))
        } else if (raster || am_stopp) && rest.is_empty() {
            // Das Transkript endet, bevor eine neue Aminosäure entsteht.
            if am_stopp {
                self.wirkung = Some(Wirkung::StoppWeg);
            }
            format!("{}fs", r3(n))
        } else if raster || am_stopp {
            if am_stopp {
                self.wirkung = Some(if ende && ap.len() == rp.len() && ap.len() as i64 * 3 - 2 <= geaendert_bis { Wirkung::StoppErsetzt } else { Wirkung::StoppWeg });
            }
            if !am_stopp {
                self.wirkung = Some(Wirkung::Raster);
            }
            let k = if ende { rest.len().to_string() } else { "?".into() };
            format!("{}{}fsTer{k}", r3(n), seq3(&rest[..rest.len().min(1)]))
        } else if ende {
            self.wirkung = Some(Wirkung::StoppNeu);
            // Neuer Stopp im geänderten Stück: nur die getroffenen Codons gelten als ersetzt,
            // bei einer Einfügung zwischen zwei Codons keines.
            let bis = if cs > ce && ce % 3 == 0 { ce / 3 } else { (cs.max(ce) + 2) / 3 };
            let bis = (bis as usize).clamp(n, rp.len());
            aenderung(&rp, n, bis - n, rest, &r3)
        } else {
            return Some(None);
        };
        Some(Some(kopf + &o))
    }

    /// `_check_peptides_post_var` + `_shift_3prime` (Protein).
    fn post_var_shift(&self, n: &mut Notation, peptide: &[u8]) {
        let post_pos = n.end + 1;
        let mut rt = peptide.to_vec();
        if let Some(o) = &n.original_ref {
            if o.first() == Some(&b'*') {
                rt.extend_from_slice(o);
            }
        }
        if rt.len() as i64 <= post_pos {
            return;
        }
        let post = perl_substr(&rt, post_pos - 1, i64::MAX / 4);
        let mut seq = if n.typ == "ins" { n.a.clone() } else { n.r.clone() };
        if seq.is_empty() {
            return;
        }
        let dl = seq.len() as i64;
        let mut k = 0i64;
        while k <= post.len() as i64 - dl {
            let c = seq[0];
            if post.get(k as usize) != Some(&c) {
                break;
            }
            n.start += 1;
            n.end += 1;
            seq.rotate_left(1);
            k += 1;
        }
        if n.typ == "ins" {
            n.a = seq;
        } else {
            n.r = seq;
        }
    }

    /// `_check_for_peptide_duplication`.
    fn peptide_dup(&self, n: &mut Notation) {
        let rt = protein(self.tx, &self.tx.translateable);
        let mut up = perl_substr(&rt, 0, n.start - 1);
        up.extend_from_slice(&n.preseq);
        let al = n.a.len() as i64;
        let t = n.start - al - 1;
        if up.len() as i64 >= t + al && t >= 0 {
            let ts = perl_substr(&up, t, al);
            if ts == n.a {
                n.typ = "dup".into();
                n.end = n.start - 1;
                n.start -= al;
                n.a = seq3(&n.a).into_bytes();
            }
        }
    }

    /// `_stop_loss_extra_AA`.
    fn stop_loss_extra(&self, ref_var_pos: i64, fs: bool) -> Option<i64> {
        if ref_var_pos == 0 {
            return None;
        }
        let (cs, ce) = self.hgvs_cds()?;
        let alt_fs = if self.tx.strand < 0 { revcomp(&self.hgvs_alt_vf()) } else { self.hgvs_alt_vf() };
        let acds = alternate_cds(self.tx, &alt_fs, cs, ce)?;
        let at = protein(self.tx, &acds);
        let rl = self.tx.peptide.len() as i64;
        let p = at.iter().position(|&c| c == b'*')? as i64 + 1;
        let x = if fs { p - ref_var_pos } else { p - 1 - rl };
        if x > 0 {
            Some(x)
        } else {
            None
        }
    }

    /// CDS-Koordinaten für die alternative CDS: an der verschobenen Stelle,
    /// passend zum gedrehten Allel (VEP liefert hier das biologisch richtige
    /// Ergebnis, gemessen an 325 Leserasterverschiebungen auf chr21).
    fn hgvs_cds(&self) -> Option<(i64, i64)> {
        match self.hgvs_cds_sh {
            Some((Some(a), Some(b))) => Some((a, b)),
            Some(_) => None,
            None => Some((self.cds_start?, self.cds_end?)),
        }
    }

    fn hgvs_alt_vf(&self) -> Vec<u8> {
        self.hgvs_alt.clone().unwrap_or_else(|| self.v.a.clone())
    }

    fn protein_format(&mut self, ref_name: &str, n: Notation, alt: String, rf: String) -> Option<String> {
        let mut alt = alt;
        let head = format!("{}:p.", ref_name);
        if n.typ == "dup" && rf.is_empty() {
            // Weg aus _get_hgvs_peptides für "dup": Format direkt.
            let a = alt;
            return Some(if n.start < n.end {
                format!("{}{}{}_{}{}dup", head, &a[..3.min(a.len())], n.start, &a[a.len().saturating_sub(3)..], n.end)
            } else {
                format!("{}{}{}dup", head, a, n.start)
            });
        }
        if rf == alt && n.typ != "fs" && n.typ != "ins" {
            return Some(format!("{}{}{}=", head, rf, n.start));
        }
        if self.stop_lost() && (n.typ == "del" || n.typ == ">") {
            alt = alt.chars().take(3).collect();
            let extra = self.stop_loss_extra(n.start - 1, false).map(|x| x.to_string()).unwrap_or_else(|| "?".into());
            alt.push_str(&format!("extTer{extra}"));
            if rf.len() > 3 && n.typ == "del" {
                return Some(format!("{}{}{}_{}{}{}", head, &rf[..3], n.start, &rf[rf.len() - 3..], n.end, alt));
            }
            return Some(format!("{}{}{}{}", head, rf, n.start, alt));
        }
        match n.typ.as_str() {
            ">" => Some(format!("{}{}{}{}", head, rf, n.start, alt)),
            "delins" | "ins" => {
                if let Some(p) = alt.find("Ter") {
                    // s/Ter\w+/Ter/
                    let rest = &alt[p + 3..];
                    let w = rest.chars().take_while(|c| c.is_alphanumeric() || *c == '_').count();
                    if w > 0 {
                        alt = format!("{}Ter{}", &alt[..p], &rest[w..]);
                    }
                }
                let first: String = rf.chars().take(3).collect();
                let last: String = if rf.ends_with('X') { "Ter".into() } else { rf[rf.len().saturating_sub(3)..].to_string() };
                let (mut s0, mut e0) = (n.start, n.end);
                if s0 == e0 && n.typ == "delins" {
                    return Some(format!("{}{}{}{}{}", head, first, s0, n.typ, alt));
                }
                if s0 > e0 {
                    std::mem::swap(&mut s0, &mut e0);
                }
                Some(format!("{}{}{}_{}{}{}{}", head, first, s0, last, e0, n.typ, alt))
            }
            "fs" => {
                if alt == "Ter" {
                    Some(format!("{}{}{}{}", head, rf, n.start, alt))
                } else {
                    let ex = self.stop_loss_extra(n.start - 1, true);
                    if self.v116() && rf == "Ter" {
                        // VEP 116: Verlängerung zählt den Stopp selbst nicht mit.
                        let extra = ex.map(|x| (x - 1).to_string()).unwrap_or_else(|| "?".into());
                        return Some(format!("{}{}{}{}extTer{}", head, rf, n.start, alt, extra));
                    }
                    let extra = ex.map(|x| x.to_string()).unwrap_or_else(|| "?".into());
                    Some(format!("{}{}{}{}fsTer{}", head, rf, n.start, alt, extra))
                }
            }
            "del" => {
                if rf.len() > 3 {
                    Some(format!("{}{}{}_{}{}del", head, &rf[..3], n.start, &rf[rf.len() - 3..], n.end))
                } else {
                    Some(format!("{}{}{}del", head, rf, n.start))
                }
            }
            _ => {
                if n.start != n.end {
                    Some(format!("{}{}{}_{}{}", head, rf, n.start, alt, n.end))
                } else {
                    Some(format!("{}{}{}{}", head, rf, n.start, alt))
                }
            }
        }
    }
}

#[allow(dead_code)]
fn _unused() -> bool {
    is_unambiguous(b"A")
}

/// RefSeq-Kennung des GRCh38-Chromosoms für HGVSg.
pub fn grch38_accession(chrom: &str) -> Option<&'static str> {
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    Some(match c {
        "1" => "NC_000001.11",
        "2" => "NC_000002.12",
        "3" => "NC_000003.12",
        "4" => "NC_000004.12",
        "5" => "NC_000005.10",
        "6" => "NC_000006.12",
        "7" => "NC_000007.14",
        "8" => "NC_000008.11",
        "9" => "NC_000009.12",
        "10" => "NC_000010.11",
        "11" => "NC_000011.10",
        "12" => "NC_000012.12",
        "13" => "NC_000013.11",
        "14" => "NC_000014.9",
        "15" => "NC_000015.10",
        "16" => "NC_000016.10",
        "17" => "NC_000017.11",
        "18" => "NC_000018.10",
        "19" => "NC_000019.10",
        "20" => "NC_000020.11",
        "21" => "NC_000021.9",
        "22" => "NC_000022.11",
        "X" => "NC_000023.11",
        "Y" => "NC_000024.10",
        "M" | "MT" => "NC_012920.1",
        _ => return None,
    })
}

/// RefSeq-Kennung des Chromosoms für HGVSg im erkannten Build. GRCh37-Versionen wie in
/// ClinVar (CLNHGVS der GRCh37-VCF); MT ist in beiden Builds die rCRS NC_012920.1.
pub fn accession(build: crate::build::Build, chrom: &str) -> Option<&'static str> {
    if build == crate::build::Build::GRCh38 {
        return grch38_accession(chrom);
    }
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    Some(match c {
        "1" => "NC_000001.10",
        "2" => "NC_000002.11",
        "3" => "NC_000003.11",
        "4" => "NC_000004.11",
        "5" => "NC_000005.9",
        "6" => "NC_000006.11",
        "7" => "NC_000007.13",
        "8" => "NC_000008.10",
        "9" => "NC_000009.11",
        "10" => "NC_000010.10",
        "11" => "NC_000011.9",
        "12" => "NC_000012.11",
        "13" => "NC_000013.10",
        "14" => "NC_000014.8",
        "15" => "NC_000015.9",
        "16" => "NC_000016.9",
        "17" => "NC_000017.10",
        "18" => "NC_000018.9",
        "19" => "NC_000019.9",
        "20" => "NC_000020.10",
        "21" => "NC_000021.8",
        "22" => "NC_000022.10",
        "X" => "NC_000023.10",
        "Y" => "NC_000024.9",
        "M" | "MT" => "NC_012920.1",
        _ => return None,
    })
}

/// Genomisches HGVS nach HGVS-Empfehlung: 3'-Regel auf dem Plusstrang,
/// Einfügung gleich der vorangehenden Sequenz als `dup`, sonst `ins`,
/// gleich lange Allele ab zwei Basen als `delins` (Umkehrung als `inv`).
pub fn hgvsg(chrom: &[u8], acc: &str, v: &Var) -> Option<String> {
    let n = chrom.len() as i64;
    let get = |s: i64, e: i64| -> Option<&[u8]> {
        if s < 1 || e > n || s > e {
            return None;
        }
        Some(&chrom[(s - 1) as usize..e as usize])
    };
    let (r, a) = (&v.r, &v.a);
    if r.is_empty() && a.is_empty() {
        return None;
    }
    if !r.is_empty() && get(v.start, v.end)? != r.as_slice() {
        return None;
    }
    if r.len() == 1 && a.len() == 1 {
        return Some(format!("{acc}:g.{}{}>{}", v.start, r[0] as char, a[0] as char));
    }
    let sh = genomic_shift(chrom, v.start, v.end, r, a, 1, true);
    // Wiederholungsschreibweise (HGVS, wie ClinVar): Einheit ab 2 Basen, Trakt
    // aus vollständigen Kopien, der am 3'-verschobenen Ende des Ereignisses endet.
    let repeat = |seqx: &[u8], last: i64| -> Option<(Vec<u8>, i64, i64)> {
        let ul = (1..=seqx.len()).find(|&k| seqx.len().is_multiple_of(k) && seqx.chunks(k).all(|c| c == &seqx[..k]))?;
        if ul < 2 || std::env::var("ANNO_HGVSG_REPEAT").map(|x| x == "0").unwrap_or(false) {
            return None;
        }
        let u = seqx[..ul].to_vec();
        let mut c = 0i64;
        let mut e = last;
        while let Some(x) = get(e - ul as i64 + 1, e) {
            if x != u.as_slice() {
                break;
            }
            c += 1;
            e -= ul as i64;
        }
        Some((u, c, e + 1))
    };
    if a.is_empty() {
        let l = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let (s, e) = (v.start + l, v.end + l);
        let del = sh.map(|x| x.seq).unwrap_or_else(|| r.clone());
        if let Some((u, c, ts)) = repeat(&del, e) {
            let k = (del.len() / u.len()) as i64;
            if c >= 2 && c > k {
                return Some(format!("{acc}:g.{ts}{}[{}]", String::from_utf8_lossy(&u), c - k));
            }
        }
        return Some(if s == e { format!("{acc}:g.{s}del") } else { format!("{acc}:g.{s}_{e}del") });
    }
    if r.is_empty() {
        let sh = sh?;
        let ins = sh.seq;
        let len = ins.len() as i64;
        // Einfügung zwischen e und e+1 (Var: start = end + 1).
        let e = v.end + sh.len;
        if let Some((u, c, ts)) = repeat(&ins, e) {
            let k = (ins.len() / u.len()) as i64;
            if c >= 2 || (c >= 1 && k >= 2) {
                return Some(format!("{acc}:g.{ts}{}[{}]", String::from_utf8_lossy(&u), c + k));
            }
        }
        if let Some(prev) = get(e - len + 1, e) {
            if prev == ins.as_slice() {
                let s = e - len + 1;
                return Some(if len == 1 { format!("{acc}:g.{e}dup") } else { format!("{acc}:g.{s}_{e}dup") });
            }
        }
        return Some(format!("{acc}:g.{}_{}ins{}", e, e + 1, String::from_utf8_lossy(&ins)));
    }
    let a_s = String::from_utf8_lossy(a);
    if r.len() == a.len() && revcomp(r) == *a {
        return Some(format!("{acc}:g.{}_{}inv", v.start, v.end));
    }
    Some(if v.start == v.end { format!("{acc}:g.{}delins{a_s}", v.start) } else { format!("{acc}:g.{}_{}delins{a_s}", v.start, v.end) })
}

