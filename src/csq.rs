//! Folgen einer Variante auf ein Transkript, Regel für Regel wie Ensembl VEP
//! (Bio::EnsEMBL::Variation::Utils::VariationEffect und
//! BaseVariationFeatureOverlapAllele). Die Prädikate sind absichtlich nahe am
//! Original gehalten, auch dort, wo das Original eigenwillig rechnet, weil jede
//! Abweichung im Abgleich als Unterschied auftaucht.
//!
//! `Regeln::V105` entspricht VEP 105 (gnomAD 4.1, Vergleichssatz),
//! `Regeln::V116` dem aktuellen VEP 116 (Vorgabe des Tools).

use crate::seq::{revcomp, CodonTable};
use crate::tx::{Seg, Tx};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Regeln {
    V105,
    V116,
}

/// Variante in Ensembl-Koordinaten: Einfügung hat start = end + 1.
#[derive(Clone, Debug)]
pub struct Var {
    pub start: i64,
    pub end: i64,
    /// Referenzallel (leer bei Einfügung).
    pub r: Vec<u8>,
    /// Alternatives Allel (leer bei Löschung).
    pub a: Vec<u8>,
}

impl Var {
    /// VCF-Zeile in Ensembl-Darstellung wie VEP (`Parser::VCF`): erste Base
    /// nur bei Längenunterschied und gleicher erster Base abschneiden.
    pub fn from_vcf(pos: i64, r: &[u8], a: &[u8]) -> Var {
        let mut r = r.to_ascii_uppercase();
        let mut a = a.to_ascii_uppercase();
        let mut start = pos;
        if r.len() != a.len() && !r.is_empty() && !a.is_empty() && r[0] == a[0] {
            r.remove(0);
            a.remove(0);
            start += 1;
        }
        let end = start + r.len() as i64 - 1;
        Var { start, end, r, a }
    }

    /// VEP `--minimal` (`Parser::minimise_alleles`): gemeinsame Basen erst
    /// links, dann rechts entfernen.
    pub fn minimise(&mut self) {
        while !self.r.is_empty() && !self.a.is_empty() && self.r[0] == self.a[0] {
            self.r.remove(0);
            self.a.remove(0);
            self.start += 1;
        }
        while !self.r.is_empty() && !self.a.is_empty() && self.r[self.r.len() - 1] == self.a[self.a.len() - 1] {
            self.r.pop();
            self.a.pop();
            self.end -= 1;
        }
    }

    /// Gemeinsame Basen erst rechts, dann links entfernen: dieselbe Lage wie die übliche
    /// links ausgerichtete Zeile mit einem Allel (`CTT CT` ist `CT C`). `minimise` legt die
    /// Änderung weiter nach rechts, und die Folge hinge davon ab, welche Allele mit in der Zeile stehen.
    pub fn knapp(&mut self) {
        while !self.r.is_empty() && self.r.last() == self.a.last() {
            self.r.pop();
            self.a.pop();
            self.end -= 1;
        }
        let n = self.r.iter().zip(&self.a).take_while(|(x, y)| x == y).count();
        self.r.drain(..n);
        self.a.drain(..n);
        self.start += n as i64;
    }

    pub fn is_insertion(&self) -> bool {
        self.r.is_empty() && !self.a.is_empty()
    }
    pub fn is_deletion(&self) -> bool {
        self.a.is_empty() && !self.r.is_empty()
    }
    /// VEP-Variantenklasse (SNV, insertion, deletion, indel, substitution).
    pub fn class(&self) -> &'static str {
        if self.r.len() == 1 && self.a.len() == 1 {
            "SNV"
        } else if self.r.is_empty() {
            "insertion"
        } else if self.a.is_empty() {
            "deletion"
        } else if self.r.len() == self.a.len() {
            "substitution"
        } else {
            "indel"
        }
    }
}

pub fn overlap(s1: i64, e1: i64, s2: i64, e2: i64) -> bool {
    e1 >= s2 && s1 <= e2
}

pub const UP_DOWN: i64 = 5000;

/// Ausgabe je Transkript.
#[derive(Clone, Debug, Default)]
pub struct TxOut {
    pub consequences: Vec<&'static str>,
    pub exon: Option<String>,
    pub intron: Option<String>,
    pub cdna_pos: Option<String>,
    pub cds_pos: Option<String>,
    pub prot_pos: Option<String>,
    pub amino_acids: Option<String>,
    pub codons: Option<String>,
    pub distance: Option<i64>,
    pub hgvsc: Option<String>,
    pub hgvsp: Option<String>,
    /// Eine gleichwertige Lage trifft die Spleißstelle, die Folge nennt sie aber nicht (`lage`).
    pub spleiss_lage: bool,
    /// Die Spleißfolgen gelten für eine andere gleichwertige Lage als der Rest (`lage`).
    pub spleiss_dazu: bool,
}

/// Rang je Folge (VEP 116 Constants), für Sortierung und schwerste Folge.
pub fn rank(term: &str) -> u32 {
    match term {
        "transcript_ablation" => 1,
        "splice_acceptor_variant" => 2,
        "splice_donor_variant" => 3,
        "stop_gained" => 4,
        "frameshift_variant" => 5,
        "stop_lost" => 6,
        "start_lost" => 7,
        "transcript_amplification" => 8,
        "feature_elongation" => 9,
        "feature_truncation" => 10,
        "inframe_insertion" => 11,
        "inframe_deletion" => 12,
        "missense_variant" => 13,
        "protein_altering_variant" => 14,
        "splice_donor_5th_base_variant" => 15,
        "splice_region_variant" => 16,
        "splice_donor_region_variant" => 17,
        "splice_polypyrimidine_tract_variant" => 18,
        "incomplete_terminal_codon_variant" => 19,
        "start_retained_variant" => 20,
        "stop_retained_variant" => 21,
        "synonymous_variant" => 22,
        "coding_sequence_variant" => 23,
        "mature_miRNA_variant" => 24,
        "5_prime_UTR_variant" => 25,
        "3_prime_UTR_variant" => 26,
        "non_coding_transcript_exon_variant" => 27,
        "intron_variant" => 28,
        "NMD_transcript_variant" => 29,
        "non_coding_transcript_variant" => 30,
        "coding_transcript_variant" => 31,
        "upstream_gene_variant" => 32,
        "downstream_gene_variant" => 33,
        "intergenic_variant" => 38,
        _ => 99,
    }
}

#[derive(Default, Clone, Copy)]
pub(crate) struct IntronEffects {
    within_frameshift_intron: bool,
    intronic: bool,
    ppt: bool,
    ppt_rev: bool,
    start_ss: bool,
    end_ss: bool,
    fifth: bool,
    fifth_rev: bool,
    donor_region: bool,
    donor_region_rev: bool,
    splice_region: bool,
}

/// Vorab-Prädikate (`_pre_consequence_predicates`).
#[derive(Default, Clone, Copy, Debug)]
pub(crate) struct Pre {
    pub(crate) within_feature: bool,
    pub(crate) complete_overlap: bool,
    pub(crate) snp: bool,
    pub(crate) insertion: bool,
    pub(crate) deletion: bool,
    pub(crate) intron: bool,
    pub(crate) intron_boundary: bool,
    pub(crate) exon: bool,
    pub(crate) utr: bool,
    pub(crate) coding: bool,
    pub(crate) protein_coding: bool,
    pub(crate) nmd: bool,
}

/// Ein Allel (Referenz oder alternativ) auf einem Transkript.
#[derive(Clone, Debug, Default)]
pub(crate) struct Allel {
    /// Allel auf dem Strang des Transkripts, "" bei leer.
    pub(crate) feature_seq: Vec<u8>,
    pub(crate) is_ref: bool,
    pub(crate) codon: Option<Vec<u8>>, // None = undef, Some("-")
    pub(crate) peptide: Option<Vec<u8>>,
}

pub struct Ctx<'a> {
    pub(crate) tx: &'a Tx,
    pub(crate) v: &'a Var,
    pub(crate) rules: Regeln,
    pub(crate) pre: Pre,
    pub(crate) min: i64,
    pub(crate) max: i64,
    pub(crate) cdna: Vec<Seg>,
    pub(crate) cds: Vec<Seg>,
    pub(crate) cdna_start: Option<i64>,
    pub(crate) cdna_end: Option<i64>,
    pub(crate) cds_start: Option<i64>,
    pub(crate) cds_end: Option<i64>,
    pub(crate) tl_start: Option<i64>,
    pub(crate) tl_end: Option<i64>,
    pub(crate) ov_introns: Vec<usize>,
    pub(crate) ov_boundary: Vec<usize>,
    pub(crate) ov_exons: Vec<usize>,
    pub(crate) ie: IntronEffects,
    pub(crate) refa: Allel,
    pub(crate) alt: Allel,
    // Prädikat-Zwischenspeicher wie `_predicate_cache` in VEP.
    pub(crate) c_start_lost: Option<bool>,
    pub(crate) c_stop_lost: Option<bool>,
    pub(crate) c_stop_gained: Option<bool>,
    pub(crate) c_stop_retained: Option<bool>,
    pub(crate) c_partial: Option<bool>,
    pub(crate) c_ins_del_start: Option<bool>,
    pub(crate) c_inv_start: Option<bool>,
    pub(crate) c_ins_del_stop: Option<bool>,
    // Nur VEP 116.
    pub(crate) c_snp_start: Option<bool>,
    pub(crate) c_ov_stop_cil: Option<bool>,
    pub(crate) c_ins_del_stop_cil: Option<bool>,
    /// Alternatives Allel nach der Drehung für HGVSp (`shift_feature_seqs`).
    pub(crate) hgvs_alt: Option<Vec<u8>>,
    pub(crate) hgvs_cds_sh: Option<(Option<i64>, Option<i64>)>,
    /// Wirkung auf das Protein aus `hgvsp_protein`.
    pub(crate) wirkung: Option<crate::hgvs::Wirkung>,
}

/// Schalter `ANNO_SEQEDITS=0`: Referenzpeptid ohne SeqEdits der Translation
/// (Selenocystein, initial_met), Stand vor dem Prüfsatz chr22.
pub(crate) fn schalter_seqedits() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_SEQEDITS").map(|x| x != "0").unwrap_or(true))
}

/// Schalter `ANNO_MT=0`: Mitochondrien wie in VEP. VEP übersetzt für HGVSp
/// (Rasterverschiebung, Stoppverlust, Duplikation) auch dort mit der Codontabelle des
/// Zellkerns (`translate()` ohne Tabelle) und zählt ATT>ATC am Start als start_lost.
fn schalter_mt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_MT").map(|x| x != "0").unwrap_or(true))
}

/// Beginnt `codon` ein mitochondriales CDS mit einem gültigen Start? ATT, ATC, ATA und
/// ATG werden dort als Met gelesen (NCBI-Tabelle 2; MT-ND2 beginnt mit ATT). GTG steht
/// auch in der Tabelle, ist aber nur bei Vögeln belegt.
pub(crate) fn mt_start(tx: &Tx, codon: &[u8]) -> bool {
    tx.table == 2 && !tx.cds_start_nf && codon.len() >= 3 && codon.starts_with(b"AT") && matches!(codon[2], b'A' | b'C' | b'G' | b'T') && schalter_mt()
}

/// Protein eines geänderten CDS mit der Codontabelle des Transkripts.
pub(crate) fn protein(tx: &Tx, cds: &[u8]) -> Vec<u8> {
    let mut p = CodonTable(if schalter_mt() { tx.table } else { 1 }).translate(cds);
    if mt_start(tx, cds) {
        p[0] = b'M';
    }
    p
}

pub(crate) fn is_unambiguous(s: &[u8]) -> bool {
    s.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'U' | b'-'))
}

fn is_dna(s: &[u8]) -> bool {
    s.iter().all(|c| b"ACGTUMRWSYKVHDBXN-".contains(c))
}

/// Perl `$h =~ /\*/`.
fn has_star(s: &[u8]) -> bool {
    s.contains(&b'*')
}

impl<'a> Ctx<'a> {
    pub fn new(tx: &'a Tx, v: &'a Var, rules: Regeln) -> Ctx<'a> {
        let (min, max) = if v.start > v.end { (v.end, v.start) } else { (v.start, v.end) };
        let mut c = Ctx {
            tx,
            v,
            rules,
            pre: Pre::default(),
            min,
            max,
            cdna: Vec::new(),
            cds: Vec::new(),
            cdna_start: None,
            cdna_end: None,
            cds_start: None,
            cds_end: None,
            tl_start: None,
            tl_end: None,
            ov_introns: Vec::new(),
            ov_boundary: Vec::new(),
            ov_exons: Vec::new(),
            ie: IntronEffects::default(),
            refa: Allel::default(),
            alt: Allel::default(),
            c_start_lost: None,
            c_stop_lost: None,
            c_stop_gained: None,
            c_stop_retained: None,
            c_partial: None,
            c_ins_del_start: None,
            c_inv_start: None,
            c_ins_del_stop: None,
            c_snp_start: None,
            c_ov_stop_cil: None,
            c_ins_del_stop_cil: None,
            hgvs_alt: None,
            hgvs_cds_sh: None,
            wirkung: None,
        };
        c.cdna = tx.genomic2cdna(v.start, v.end);
        let (a, b) = crate::tx::first_last(&c.cdna);
        c.cdna_start = a;
        c.cdna_end = b;
        if tx.is_coding() {
            c.cds = tx.genomic2cds(v.start, v.end);
            let ph = tx.start_phase.max(0);
            let (a, b) = crate::tx::first_last(&c.cds);
            c.cds_start = a.map(|x| x + ph);
            c.cds_end = b.map(|x| x + ph);
            let tl = tx.genomic2pep(v.start, v.end);
            let (a, b) = crate::tx::first_last(&tl);
            c.tl_start = a;
            c.tl_end = b;
        } else {
            c.cds = vec![Seg::Gap(v.start, v.end)];
        }
        let (fs, fa) = if tx.strand > 0 { (v.r.clone(), v.a.clone()) } else { (revcomp(&v.r), revcomp(&v.a)) };
        c.refa = Allel { feature_seq: fs, is_ref: true, ..Default::default() };
        c.alt = Allel { feature_seq: fa, is_ref: false, ..Default::default() };
        c.compute_pre();
        c.compute_intron_effects();
        if tx.is_coding() {
            let mut r = std::mem::take(&mut c.refa);
            c.compute_codon(&mut r);
            c.refa = r;
            let mut a = std::mem::take(&mut c.alt);
            c.compute_codon(&mut a);
            c.alt = a;
        }
        c
    }

    fn intron_valid(&self, i: usize) -> bool {
        let (s, e) = self.tx.introns[i];
        s <= e
    }

    fn intron_fs(&self, i: usize) -> bool {
        let (s, e) = self.tx.introns[i];
        (e - s).abs() <= 12
    }

    fn compute_pre(&mut self) {
        let tx = self.tx;
        let v = self.v;
        let mut p = Pre { complete_overlap: v.start <= tx.start && v.end >= tx.end, ..Default::default() };
        let rl = v.r.len();
        let al = v.a.len();
        p.snp = rl == al;
        p.deletion = rl > al;
        p.insertion = rl < al;
        p.within_feature = overlap(v.start, v.end, tx.start, tx.end);
        let (min, max) = (self.min, self.max);
        // Introns, Grenzen und Exons über das Intervallbaum-Verhalten von VEP
        // (Set::IntervalTree, halboffen): Intron = [is-3, ie+3].
        for (i, &(is, ie)) in tx.introns.iter().enumerate() {
            if !self.intron_valid(i) {
                continue;
            }
            if overlap(min, max, is - 3, ie + 3) {
                self.ov_introns.push(i);
            }
            if overlap(min, max, is - 3, is + 7) || overlap(min, max, ie - 7, ie + 3) {
                self.ov_boundary.push(i);
            }
        }
        let stretch = if tx.has_frameshift_intron { 12 } else { 0 };
        for (i, &(es, ee)) in tx.exons.iter().enumerate() {
            if overlap(min, max, es - stretch, ee + stretch) {
                self.ov_exons.push(i);
            }
        }
        if p.within_feature {
            p.protein_coding = tx.biotype == "protein_coding";
            p.nmd = tx.biotype == "nonsense_mediated_decay";
            p.intron = !self.ov_introns.is_empty();
            p.intron_boundary = !self.ov_boundary.is_empty();
            p.exon = !self.ov_exons.is_empty();
            if let Some((cs, ce)) = tx.coding {
                if !overlap(min, max, cs, ce) {
                    p.utr = true;
                } else {
                    if min < cs || max > ce {
                        p.utr = true;
                    }
                    if p.exon {
                        // genomic2cds liefert nie eine leere Liste.
                        p.coding = !self.cds.is_empty();
                    }
                }
            }
        }
        self.pre = p;
    }

    /// Unterschiedliche Bereiche von Referenz und Allel (`_get_differing_regions`).
    fn differing_regions(&self) -> Vec<(i64, i64)> {
        let rl = self.v.r.len();
        let al = self.v.a.len();
        // Ungleich lang: alle ersetzten Basen, nicht mehr. VEP rechnet mit der Länge des längeren
        // Allels und meldet Spleißstellen, die hinter der Variante liegen.
        if al > 1 && rl > 1 && (al == rl || !self.spleiss_genau()) {
            let n = rl.max(al);
            let mut out: Vec<(i64, i64)> = Vec::new();
            for p in 0..n {
                let x = self.v.r.get(p).copied().unwrap_or(0);
                let y = self.v.a.get(p).copied().unwrap_or(0);
                if x ^ y != 0 {
                    let p = p as i64;
                    match out.last_mut() {
                        Some(r) if r.1 == p - 1 => r.1 = p,
                        _ => out.push((p, p)),
                    }
                }
            }
            out
        } else {
            vec![(0, rl as i64 - 1)]
        }
    }

    /// Schalter `ANNO_SPLEISS=0`: Spleißfolgen von Delins und MNV wie in VEP.
    fn spleiss_genau(&self) -> bool {
        static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        self.v116() && *S.get_or_init(|| std::env::var("ANNO_SPLEISS").map(|x| x != "0").unwrap_or(true))
    }

    fn compute_intron_effects(&mut self) {
        let mut ie = IntronEffects::default();
        let vs = self.v.start;
        let genau = self.spleiss_genau();
        for (s, e) in self.differing_regions() {
            let (rs, re) = (vs + s, vs + e);
            let insertion = rs == re + 1;
            for &i in &self.ov_introns {
                let (is, iend) = self.tx.introns[i];
                if self.intron_fs(i) && overlap(rs, re, is, iend) {
                    ie.within_frameshift_intron = true;
                    continue;
                }
                if overlap(rs, re, is + 2, iend - 2) || (insertion && (rs == is + 2 || re == iend - 2)) {
                    ie.intronic = true;
                }
                let (a, b) = if rs > re { (re, rs) } else { (rs, re) };
                if overlap(a, b, iend - 16, iend - 2) {
                    ie.ppt = true;
                }
                if overlap(a, b, is + 2, is + 16) {
                    ie.ppt_rev = true;
                }
            }
            for &i in &self.ov_boundary {
                let (is, iend) = self.tx.introns[i];
                if self.intron_fs(i) && overlap(rs, re, is, iend) {
                    ie.within_frameshift_intron = true;
                    continue;
                }
                if overlap(rs, re, is, is + 1) {
                    ie.start_ss = true;
                }
                if overlap(rs, re, iend - 1, iend) {
                    ie.end_ss = true;
                }
                if overlap(rs, re, is + 4, is + 4) {
                    ie.fifth = true;
                }
                if overlap(rs, re, is + 2, is + 5) {
                    ie.donor_region = true;
                }
                if overlap(rs, re, iend - 16, iend - 2) {
                    ie.ppt = true;
                }
                if overlap(rs, re, iend - 4, iend - 4) {
                    ie.fifth_rev = true;
                }
                if overlap(rs, re, iend - 5, iend - 2) {
                    ie.donor_region_rev = true;
                }
                if overlap(rs, re, is + 2, is + 16) {
                    ie.ppt_rev = true;
                }
                if !(ie.start_ss || ie.end_ss) {
                    // VEP behält nur das letzte Teilstück: Eine MNV mit einer gleichen Base in der
                    // Mitte verliert die Folge, wenn nur ihr erstes Stück an der Spleißstelle liegt.
                    ie.splice_region = (ie.splice_region && genau) || intron_overlap(rs, re, is, iend, insertion);
                }
            }
        }
        self.ie = ie;
    }

    /// Codon und Peptid eines Allels (`TranscriptVariationAllele::codon/peptide`).
    /// Regelsatz von VEP 116 aktiv.
    pub(crate) fn v116(&self) -> bool {
        self.rules == Regeln::V116
    }

    fn compute_codon(&self, al: &mut Allel) {
        let vf_seq: &[u8] = if al.is_ref { &self.v.r } else { &self.v.a };
        let (c, p) = codon_pep(self.tx, vf_seq, &al.feature_seq, (self.tl_start, self.tl_end), (self.cds_start, self.cds_end));
        al.codon = c;
        al.peptide = p;
        if al.is_ref {
            self.seq_edits(self.tl_start, self.tl_end, &mut al.peptide);
        }
    }

    /// SeqEdits der Translation auf das Referenzpeptid anwenden wie `peptide`
    /// in VEP (der Cache kennt sie): Selenocystein `U` an jeder Sec-Position,
    /// `M` an Position 1 bei non_ATG_start (initial_met). Gefunden am Prüfsatz
    /// chr22 (TXNRD2, CTG-/GTG-/ACG-Starts).
    pub(crate) fn seq_edits(&self, tl_start: Option<i64>, tl_end: Option<i64>, peptide: &mut Option<Vec<u8>>) {
        if (self.tx.seleno.is_empty() && !self.tx.non_atg_start) || !schalter_seqedits() {
            return;
        }
        let (mut ts, mut te) = match (tl_start, tl_end) {
            (Some(a), Some(b)) => (a, b),
            _ => return,
        };
        if ts > te {
            std::mem::swap(&mut ts, &mut te);
        }
        let pep = match peptide.as_mut() {
            Some(p) => p,
            None => return,
        };
        let mut hit = false;
        let edits = self.tx.seleno.iter().map(|&p| (p, b'U')).chain(self.tx.non_atg_start.then_some((1i64, b'M')));
        for (se, aa) in edits {
            if se < ts || se > te {
                continue;
            }
            if !hit && pep.as_slice() == b"-" {
                pep.clear();
            }
            hit = true;
            let i = (se - ts) as usize;
            if i < pep.len() {
                pep[i] = aa;
            } else if i == pep.len() {
                pep.push(aa);
            }
        }
        if hit && pep.is_empty() {
            pep.extend_from_slice(b"-");
        }
    }

    // ------------------------------------------------------------------
    // Hilfsprädikate

    fn pep_alleles(&self) -> Option<(Vec<u8>, Vec<u8>)> {
        let alt = self.alt.peptide.as_ref()?;
        let r = self.refa.peptide.as_ref()?;
        if alt.is_empty() || r.is_empty() {
            return None;
        }
        let f = |x: &Vec<u8>| if x == b"-" { Vec::new() } else { x.clone() };
        Some((f(r), f(alt)))
    }

    fn codon_alleles(&mut self) -> Option<(Vec<u8>, Vec<u8>)> {
        if self.frameshift() {
            return None;
        }
        let alt = self.alt.codon.as_ref()?;
        let r = self.refa.codon.as_ref()?;
        let f = |x: &Vec<u8>| if x == b"-" { Vec::new() } else { x.clone() };
        Some((f(r), f(alt)))
    }

    fn overlaps_start_codon(&self) -> bool {
        if self.tx.cds_start_nf {
            return false;
        }
        let (a, b) = match (self.cdna_start, self.cdna_end) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return false,
        };
        let cs = match self.tx.cdna_coding_start {
            Some(x) => x,
            None => return false,
        };
        overlap(a, b, cs, cs + 2)
    }

    fn overlaps_stop_codon(&self) -> bool {
        if self.tx.cds_end_nf {
            return false;
        }
        let (a, b) = match (self.cdna_start, self.cdna_end) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return false,
        };
        let ce = match self.tx.cdna_coding_end {
            Some(x) => x,
            None => return false,
        };
        overlap(a, b, ce - 2, ce)
    }

    fn utr5_and_tr(&self) -> Vec<u8> {
        let mut s = self.tx.utr5().map(|u| u.to_vec()).unwrap_or_default();
        s.extend_from_slice(&self.tx.translateable);
        s
    }

    fn ins_del_start_altered(&mut self) -> bool {
        if let Some(x) = self.c_ins_del_start {
            return x;
        }
        self.c_ins_del_start = Some(false);
        if !is_unambiguous(&self.alt_vf_dash()) || !self.overlaps_start_codon() {
            return false;
        }
        if !(self.pre.insertion || self.pre.deletion) {
            return false;
        }
        let (cs, ce) = match (self.cdna_start, self.cdna_end) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return false,
        };
        let tx = self.tx;
        let tr = &tx.translateable;
        let mut u = self.utr5_and_tr();
        perl_substr_replace(&mut u, cs - 1, ce - cs + 1, &self.alt.feature_seq);
        // VEP 116: Startcodon und 5'-UTR unverändert, dann nicht verändert.
        if self.v116() {
            if let Some(utr) = tx.utr5() {
                let ul = utr.len() as i64;
                if perl_substr(&u, 0, ul) == utr && perl_substr(&u, ul, 3) == b"ATG" {
                    return false;
                }
            }
        }
        let r = if u.len() < tr.len() { true } else { &u[u.len() - tr.len()..] != tr.as_slice() };
        self.c_ins_del_start = Some(r);
        r
    }

    fn inv_start_altered(&mut self) -> bool {
        if let Some(x) = self.c_inv_start {
            return x;
        }
        self.c_inv_start = Some(false);
        if !is_unambiguous(&self.alt_vf_dash()) || !self.overlaps_start_codon() {
            return false;
        }
        let (cs, ce) = match (self.cdna_start, self.cdna_end) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return false,
        };
        let utr = match self.tx.utr5() {
            Some(u) => u.to_vec(),
            None => return false,
        };
        let mut u = self.utr5_and_tr();
        let atg = utr.len() as i64;
        if self.v116() && ce > u.len() as i64 {
            return false;
        }
        perl_substr_replace(&mut u, cs - 1, ce - cs + 1, &self.alt.feature_seq);
        let r = perl_substr(&u, atg, 3) != b"ATG";
        self.c_inv_start = Some(r);
        r
    }

    fn alt_vf_dash(&self) -> Vec<u8> {
        if self.v.a.is_empty() {
            b"-".to_vec()
        } else {
            self.v.a.clone()
        }
    }

    pub(crate) fn start_lost(&mut self) -> bool {
        if let Some(x) = self.c_start_lost {
            return x;
        }
        self.c_start_lost = Some(false);
        if !self.overlaps_start_codon() {
            return false;
        }
        if self.ins_del_start_altered() && !(self.inframe_insertion() || self.inframe_deletion()) {
            self.c_start_lost = Some(true);
            return true;
        }
        if self.inv_start_altered() {
            self.c_start_lost = Some(true);
            return true;
        }
        let (r, a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        if r.is_empty() {
            return false;
        }
        if self.v116() && (a.is_empty() || a == b"X") {
            return false;
        }
        let x = self.tl_start == Some(1) && !a.ends_with(&r) && !a.starts_with(&r);
        self.c_start_lost = Some(x);
        x
    }

    fn start_retained(&mut self) -> bool {
        if self.v116() {
            if !self.overlaps_start_codon() {
                return false;
            }
            return if self.pre.snp { !self.snp_start_altered() } else { !self.ins_del_start_altered() };
        }
        (self.pre.insertion || self.pre.deletion) && self.overlaps_start_codon() && !self.ins_del_start_altered()
    }

    /// `_snp_start_altered` (VEP 116). Der Zwischenspeicher steht vorab auf 1,
    /// die frühen Ausstiege liefern aber 0: Wie in Perl liefert ein zweiter
    /// Aufruf dann 1.
    fn snp_start_altered(&mut self) -> bool {
        if let Some(x) = self.c_snp_start {
            return x;
        }
        self.c_snp_start = Some(true);
        if !is_unambiguous(&self.alt_vf_dash()) {
            return false;
        }
        let (cs, ce) = match (self.cdna_start, self.cdna_end) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return false,
        };
        let tl = self.tx.translateable.len() as i64;
        let mut u = self.utr5_and_tr();
        perl_substr_replace(&mut u, cs - 1, ce - cs + 1, &self.alt.feature_seq);
        if tl <= u.len() as i64 && (perl_substr(&u, -tl, 3) == b"ATG" || (self.pre.snp && mt_start(self.tx, &perl_substr(&u, -tl, 3)))) {
            self.c_snp_start = Some(false);
        }
        self.c_snp_start.unwrap()
    }

    fn synonymous(&mut self) -> bool {
        let (r, a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        if r.is_empty() {
            return false;
        }
        a == r && !self.stop_retained() && !(self.v116() && self.start_retained()) && !a.contains(&b'X') && !r.contains(&b'X')
    }

    fn missense(&mut self) -> bool {
        let (r, a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        if self.start_lost() || self.stop_lost() || self.stop_gained() || self.partial_codon() {
            return false;
        }
        if self.v116() && self.stop_retained() {
            return false;
        }
        r != a && r.len() == a.len()
    }

    fn inframe_insertion(&mut self) -> bool {
        let ca = self.codon_alleles();
        if self.start_lost() {
            return false;
        }
        let (rc, ac) = match ca {
            Some(x) => x,
            None => return false,
        };
        if ac.len() <= rc.len() {
            return false;
        }
        let (r, mut a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        if self.start_retained() && a.ends_with(&r) {
            return false;
        }
        if self.v116() && r == b"*" && a == b"*" {
            return false;
        }
        // $alt_pep =~ s/\*.+/\*/;
        if let Some(p) = a.iter().position(|&c| c == b'*') {
            if p + 1 < a.len() {
                a.truncate(p + 1);
            }
        }
        a.starts_with(&r) || a.ends_with(&r)
    }

    fn inframe_deletion(&mut self) -> bool {
        if self.partial_codon() {
            return false;
        }
        let (rc, ac) = match self.codon_alleles() {
            Some(x) => x,
            None => return false,
        };
        if ac.len() >= rc.len() {
            return false;
        }
        if self.v116() && self.pep_alleles().map(|x| x.0 == b"*").unwrap_or(false) {
            return false;
        }
        if rc.starts_with(&ac) || rc.ends_with(&ac) {
            return true;
        }
        let (r2, a2) = trim_sequences(&rc, &ac);
        a2.is_empty() && r2.len() % 3 == 0
    }

    fn stop_gained(&mut self) -> bool {
        if let Some(x) = self.c_stop_gained {
            return x;
        }
        self.c_stop_gained = Some(false);
        if self.stop_retained() {
            return false;
        }
        if self.v116() && self.stop_lost() {
            return false;
        }
        let (r, a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        let x = has_star(&a) && !has_star(&r);
        self.c_stop_gained = Some(x);
        x
    }

    pub(crate) fn stop_lost(&mut self) -> bool {
        let v116 = self.v116();
        if v116 && self.partial_codon() {
            return false;
        }
        if let Some(x) = self.c_stop_lost {
            return x;
        }
        self.c_stop_lost = Some(false);
        let x = match self.pep_alleles() {
            Some((r, a)) if !(v116 && a.contains(&b'X')) => !has_star(&a) && has_star(&r),
            _ => self.ins_del_stop_altered(),
        };
        self.c_stop_lost = Some(x);
        x
    }

    fn stop_retained(&mut self) -> bool {
        if self.v116() {
            return self.stop_retained_116();
        }
        if let Some(x) = self.c_stop_retained {
            return x;
        }
        self.c_stop_retained = Some(false);
        let pa = self.pep_alleles();
        let alt_pep: Option<Vec<u8>> = pa.as_ref().map(|x| x.1.clone());
        let x = match alt_pep {
            Some(ap) if !ap.is_empty() => {
                if ap[0] != b'*' {
                    return false;
                }
                if !self.tx.peptide.is_empty() && self.tl_start.map(|t| t > self.tx.peptide.len() as i64).unwrap_or(false) {
                    true
                } else {
                    let r = pa.unwrap().0;
                    if r.is_empty() {
                        return false;
                    }
                    r[0] == b'*'
                }
            }
            _ => (self.pre.insertion || self.pre.deletion) && self.overlaps_stop_codon() && !self.ins_del_stop_altered(),
        };
        self.c_stop_retained = Some(x);
        x
    }

    /// `stop_retained` aus VEP 116.
    fn stop_retained_116(&mut self) -> bool {
        if self.partial_codon() || self.stop_lost() {
            return false;
        }
        if let Some(x) = self.c_stop_retained {
            return x;
        }
        self.c_stop_retained = Some(false);
        let x = match self.pep_alleles() {
            Some((r, a)) if !a.is_empty() && !a.contains(&b'X') => self.ref_eq_alt_sequence(&r, &a),
            _ => (self.pre.insertion || self.pre.deletion) && self.overlaps_stop_codon_cil() && !self.ins_del_stop_altered_cil(),
        };
        self.c_stop_retained = Some(x);
        x
    }

    /// `ref_eq_alt_sequence` (VEP 116).
    fn ref_eq_alt_sequence(&self, r: &[u8], a: &[u8]) -> bool {
        if r == b"X" && a == b"X" {
            return false;
        }
        let pep = &self.tx.peptide;
        let (ts, te) = match (self.tl_start, self.tl_end) {
            (Some(s), Some(e)) => (s, e),
            _ => (0, 0),
        };
        if ts > pep.len() as i64 && a.first() == Some(&b'*') {
            return true;
        }
        let mut m = pep.clone();
        perl_substr_replace(&mut m, ts - 1, te - ts + 1, a);
        let n = pep.len();
        let first = m.len() >= n && &m[..n] == pep.as_slice() && m.len() > n && m[n] == b'*';
        let ir = r.iter().position(|&c| c == b'*');
        let second = ir.is_some() && ir == a.iter().position(|&c| c == b'*');
        first || second
    }

    /// `_overlaps_stop_codon_cil` (VEP 116): Überlappung mit dem Stoppcodon in
    /// genomischen Koordinaten, Insertionen um ihre Länge verlängert.
    fn overlaps_stop_codon_cil(&mut self) -> bool {
        if let Some(x) = self.c_ov_stop_cil {
            return x;
        }
        self.c_ov_stop_cil = Some(false);
        let tx = self.tx;
        if tx.cds_end_nf {
            return false;
        }
        let (mut vs, ve) = (self.v.start, self.v.end);
        if vs == 0 || ve == 0 {
            return false;
        }
        let fs = &self.alt.feature_seq;
        if ve < vs && !fs.is_empty() && fs.iter().all(|c| matches!(c, b'A' | b'C' | b'T' | b'G' | b'N')) {
            if tx.strand > 0 {
                vs += fs.len() as i64;
            } else {
                vs -= fs.len() as i64;
            }
        }
        let (crs, cre) = match tx.coding {
            Some(x) => x,
            None => return false,
        };
        let (s, e) = if tx.strand > 0 { (cre - 2, cre) } else { (crs, crs + 2) };
        let x = overlap(vs, ve, s, e);
        self.c_ov_stop_cil = Some(x);
        x
    }

    /// `_ins_del_stop_altered_cil` (VEP 116).
    fn ins_del_stop_altered_cil(&mut self) -> bool {
        if let Some(x) = self.c_ins_del_stop_cil {
            return x;
        }
        self.c_ins_del_stop_cil = Some(false);
        if !is_unambiguous(&self.alt_vf_dash()) || !self.overlaps_stop_codon_cil() {
            return false;
        }
        if !(self.pre.insertion || self.pre.deletion) {
            return false;
        }
        let (cs, ce, cds_s) = match (self.cdna_start, self.cdna_end, self.cds_start) {
            (Some(a), Some(b), Some(c)) if a != 0 && b != 0 && c != 0 => (a, b, c),
            _ => return false,
        };
        let r = self.stop_altered_at(cs, ce, cds_s);
        self.c_ins_del_stop_cil = Some(r);
        r
    }

    /// Gemeinsamer Kern von `_ins_del_stop_altered` und `..._cil`: Allel ins
    /// CDS+3'-UTR einsetzen und prüfen, ob am alten Stoppende noch ein Stopp steht.
    fn stop_altered_at(&self, cs: i64, ce: i64, cds_s: i64) -> bool {
        let tr = &self.tx.translateable;
        let mut u = tr.clone();
        if let Some(x) = self.tx.utr3() {
            u.extend_from_slice(x);
        }
        perl_substr_replace(&mut u, cds_s - 1, ce - cs + 1, &self.alt.feature_seq);
        if u.len() < tr.len() {
            true
        } else {
            let c = perl_substr(&u, tr.len() as i64 - 3, 3);
            let p = CodonTable(self.tx.table).translate(&c);
            !(p == b"*")
        }
    }

    fn ins_del_stop_altered(&mut self) -> bool {
        if let Some(x) = self.c_ins_del_stop {
            return x;
        }
        self.c_ins_del_stop = Some(false);
        if !is_unambiguous(&self.alt_vf_dash()) || !self.overlaps_stop_codon() {
            return false;
        }
        if !(self.pre.insertion || self.pre.deletion) {
            return false;
        }
        let (cs, ce, cds_s) = match (self.cdna_start, self.cdna_end, self.cds_start) {
            (Some(a), Some(b), Some(c)) if a != 0 && b != 0 && c != 0 => (a, b, c),
            _ => return false,
        };
        let r = self.stop_altered_at(cs, ce, cds_s);
        self.c_ins_del_stop = Some(r);
        r
    }

    pub(crate) fn frameshift(&mut self) -> bool {
        if self.partial_codon() {
            return false;
        }
        if self.v116() && self.stop_retained() {
            return false;
        }
        let (cs, ce) = match (self.cds_start, self.cds_end) {
            (Some(a), Some(b)) => (a, b),
            _ => return false,
        };
        // VEP 116: Beginnt der betroffene Bereich mit dem Stopp, bleibt der Leserahmen.
        if self.v116() && self.pep_alleles().map(|x| x.0.first() == Some(&b'*')).unwrap_or(false) {
            return false;
        }
        let var_len = ce - cs + 1;
        let al = self.v.a.len() as i64;
        (al - var_len).abs() % 3 != 0
    }

    pub(crate) fn partial_codon(&mut self) -> bool {
        if let Some(x) = self.c_partial {
            return x;
        }
        self.c_partial = Some(false);
        let ts = match self.tl_start {
            Some(t) => t,
            None => return false,
        };
        let cds_len = self.tx.translateable.len() as i64;
        let ccs = ts * 3 - 2;
        let last = cds_len - (ccs - 1);
        let x = last < 3 && last > 0;
        self.c_partial = Some(x);
        x
    }

    fn protein_altering(&mut self) -> bool {
        let (r, a) = match self.pep_alleles() {
            Some(x) => x,
            None => return false,
        };
        if a.len() == r.len() {
            return false;
        }
        if r.first() == Some(&b'*') || a.first() == Some(&b'*') {
            return false;
        }
        if a.starts_with(&r) || a.ends_with(&r) {
            return false;
        }
        if self.inframe_deletion() || self.start_lost() || self.frameshift() {
            return false;
        }
        true
    }

    fn within_cds(&self) -> bool {
        let n = self.tx.translateable.len() as i64;
        for s in &self.cds {
            if let Seg::Coord(a, b) = *s {
                if b > 0 && a <= n {
                    return true;
                }
            }
        }
        if self.tx.is_coding() && self.ie.within_frameshift_intron {
            let (cs, ce) = self.tx.coding.unwrap();
            return overlap(self.v.start, self.v.end, cs, ce);
        }
        false
    }

    fn within_cdna(&self) -> bool {
        let n = self.tx.len();
        for s in &self.cdna {
            if let Seg::Coord(a, b) = *s {
                if b > 0 && a <= n {
                    return true;
                }
            }
        }
        if self.ie.within_frameshift_intron {
            return self.pre.within_feature;
        }
        false
    }

    /// Berührt die Variante ein Exon außerhalb des CDS? Beginnt oder endet das CDS genau an einer
    /// Spleißstelle, liegt daneben ein Intron und kein UTR; VEP nennt trotzdem eine UTR-Folge.
    fn im_utr_exon(&self) -> bool {
        let Some((cs, ce)) = self.tx.coding else { return false };
        // Bei einer Einfügung zählen beide Nachbarbasen.
        self.ie.within_frameshift_intron || self.tx.exons.iter().any(|&(a, b)| (a < cs && overlap(self.min, self.max, a, b.min(cs - 1))) || (b > ce && overlap(self.min, self.max, a.max(ce + 1), b)))
    }

    fn before_coding(&self) -> bool {
        let (cs, _) = match self.tx.coding {
            Some(x) => x,
            None => return false,
        };
        let (s, e) = (self.v.start, self.v.end);
        if s == e + 1 && s == cs {
            return true;
        }
        overlap(s, e, self.tx.start, cs - 1)
    }

    fn after_coding(&self) -> bool {
        let (_, ce) = match self.tx.coding {
            Some(x) => x,
            None => return false,
        };
        let (s, e) = (self.v.start, self.v.end);
        if s == e + 1 && e == ce {
            return true;
        }
        overlap(s, e, ce + 1, self.tx.end)
    }

    fn coding_unknown(&mut self) -> bool {
        if self.v116() && self.pre.complete_overlap {
            return false;
        }
        if !self.within_cds() {
            return false;
        }
        let pa = self.pep_alleles();
        let alt_pep = self.alt.peptide.clone();
        let unk = match &alt_pep {
            None => true,
            Some(p) if p.is_empty() => true,
            Some(p) => p.contains(&b'X') || pa.is_none() || pa.as_ref().map(|x| x.0.contains(&b'X')).unwrap_or(false),
        };
        if !unk {
            return false;
        }
        !(self.frameshift()
            || self.inframe_deletion()
            || self.protein_altering()
            || self.start_retained()
            || self.start_lost()
            || self.stop_retained()
            || self.stop_lost())
    }

    /// VEP `within_mature_miRNA`; Einfügungen zählen, wenn sie im Abschnitt liegen.
    fn reife_mirna(&self) -> bool {
        self.tx.reif.iter().any(|&(s, e)| overlap(self.v.start, self.v.end, s, e))
    }

    fn non_coding_exon(&self) -> bool {
        if self.tx.is_coding() || (self.v116() && self.pre.complete_overlap) {
            return false;
        }
        self.ov_exons.iter().any(|&i| {
            let (es, ee) = self.tx.exons[i];
            overlap(self.v.start, self.v.end, es, ee)
        })
    }

    fn upstream(&self) -> bool {
        let tx = self.tx;
        if tx.strand > 0 {
            before_start(self.v, tx, UP_DOWN)
        } else {
            after_end(self.v, tx, UP_DOWN)
        }
    }

    fn downstream(&self) -> bool {
        let tx = self.tx;
        if tx.strand > 0 {
            after_end(self.v, tx, UP_DOWN)
        } else {
            before_start(self.v, tx, UP_DOWN)
        }
    }

    // ------------------------------------------------------------------

    /// Alle Folgen in der Prüfreihenfolge von VEP, gefiltert durch die
    /// `include`-Bedingungen aus Constants.pm.
    pub fn consequences(&mut self) -> Vec<&'static str> {
        let p = self.pre;
        let strand = self.tx.strand;
        let mut out: Vec<&'static str> = Vec::new();
        // Stufe 1: transcript_ablation (complete_overlap + deletion), dann Schluss.
        if p.complete_overlap && p.deletion {
            out.push("transcript_ablation");
            return out;
        }
        let wf = p.within_feature;
        if !wf {
            if self.upstream() {
                out.push("upstream_gene_variant");
            }
            if self.downstream() {
                out.push("downstream_gene_variant");
            }
            if out.is_empty() {
                out.push("intergenic_variant");
            }
            return out;
        }
        if p.intron_boundary {
            let ie = self.ie;
            let donor = if strand > 0 { ie.start_ss } else { ie.end_ss };
            let acceptor = if strand > 0 { ie.end_ss } else { ie.start_ss };
            let fifth = if strand > 0 { ie.fifth } else { ie.fifth_rev };
            let dregion = !fifth && if strand > 0 { ie.donor_region } else { ie.donor_region_rev };
            if donor {
                out.push("splice_donor_variant");
            }
            if acceptor {
                out.push("splice_acceptor_variant");
            }
            if fifth {
                out.push("splice_donor_5th_base_variant");
            }
            if dregion {
                out.push("splice_donor_region_variant");
            }
            if !(donor || acceptor || dregion || fifth) && ie.splice_region {
                out.push("splice_region_variant");
            }
        }
        if p.intron {
            let ppt = if strand > 0 { self.ie.ppt } else { self.ie.ppt_rev };
            // VEP 116: nur ohne Exon-Überlappung (include exon => 0).
            if ppt && !(self.v116() && p.exon) {
                out.push("splice_polypyrimidine_tract_variant");
            }
            if self.ie.intronic {
                out.push("intron_variant");
            }
        }
        if p.exon && p.utr {
            let five = if strand > 0 { self.before_coding() } else { self.after_coding() };
            let three = if strand > 0 { self.after_coding() } else { self.before_coding() };
            let wc = self.within_cdna() && (!self.spleiss_genau() || self.im_utr_exon());
            if five && wc {
                out.push("5_prime_UTR_variant");
            }
            if three && wc {
                out.push("3_prime_UTR_variant");
            }
        }
        if p.coding {
            if self.synonymous() {
                out.push("synonymous_variant");
            }
            if !p.insertion && !p.deletion && self.missense() {
                out.push("missense_variant");
            }
            if p.insertion && self.inframe_insertion() {
                out.push("inframe_insertion");
            }
            if p.deletion && self.inframe_deletion() {
                out.push("inframe_deletion");
            }
            if self.stop_gained() {
                out.push("stop_gained");
            }
            if self.stop_lost() {
                out.push("stop_lost");
            }
            if self.stop_retained() {
                out.push("stop_retained_variant");
            }
            if self.start_lost() {
                out.push("start_lost");
            }
            if self.start_retained() {
                out.push("start_retained_variant");
            }
            if !p.snp && self.frameshift() {
                out.push("frameshift_variant");
            }
            if self.partial_codon() {
                out.push("incomplete_terminal_codon_variant");
            }
            if self.coding_unknown() {
                out.push("coding_sequence_variant");
            }
            if self.protein_altering() {
                out.push("protein_altering_variant");
            }
        }
        if p.nmd {
            out.push("NMD_transcript_variant");
        }
        // VEP 116: coding_transcript_variant (include protein_coding, within_feature).
        if self.v116() && p.protein_coding && !self.coding_unknown() && p.complete_overlap && self.tx.is_coding() {
            out.push("coding_transcript_variant");
        }
        if !p.protein_coding {
            let reif = self.reife_mirna();
            let ncev = p.exon && !reif && self.non_coding_exon();
            if reif {
                out.push("mature_miRNA_variant");
            }
            if ncev {
                out.push("non_coding_transcript_exon_variant");
            }
            if !reif && !self.tx.is_coding() && !self.non_coding_exon() {
                out.push("non_coding_transcript_variant");
            }
        }
        if out.is_empty() {
            out.push("intergenic_variant");
        }
        out.sort_by_key(|t| rank(t));
        out.dedup();
        out
    }

    /// Ausgabefelder je Transkript (OutputFactory).
    pub fn output(&mut self, chrom: Option<&[u8]>) -> TxOut {
        let mut o = TxOut { consequences: self.consequences(), ..Default::default() };
        if let (true, Some(c)) = (self.pre.within_feature, chrom) {
            let sh = self.shift(c);
            o.hgvsc = self.hgvsc(c, &sh);
            o.hgvsp = self.hgvsp(&self.im_transkript(sh));
            self.wirkung_in_vcf_lage();
            if let Some(w) = self.wirkung.filter(|_| self.v.r.len() != 1 || self.v.a.len() != 1) {
                let neuer_stopp = self.pep_alleles().is_some_and(|(r, a)| has_star(&a) && !has_star(&r));
                let raster = |x: usize| !x.is_multiple_of(3);
                crate::hgvs::folge_anpassen(&mut o.consequences, w, neuer_stopp, self.v.r.is_empty() && raster(self.v.a.len()), self.v.a.is_empty() && raster(self.v.r.len()));
            }
        }
        if let (true, Some(c)) = (self.v116() && self.pre.within_feature, chrom) {
            crate::hgvs::codon_verloren(self.tx, self.v, c, &mut o.consequences);
            let mitten = self.refa.peptide.as_ref().is_some_and(|x| has_star(x));
            crate::hgvs::ohne_stopp(self.tx, self.v, mitten, &mut o.consequences);
            crate::hgvs::raster_passt(self.tx, self.v, &mut o.consequences);
            // Endet das CDS mitten im Codon (MT-CO3), nennt VEP die Rasterverschiebung nur auf dem Plusstrang.
            if o.consequences == ["stop_gained"] && self.v.r.is_empty() && !self.v.a.len().is_multiple_of(3) && crate::hgvs::schalter_folge_rand() {
                o.consequences.push("frameshift_variant");
            }
        }
        let p = self.pre;
        if p.exon {
            o.exon = self.exon_number();
        }
        if p.intron {
            o.intron = self.intron_number();
        }
        if o.consequences.iter().any(|c| *c == "upstream_gene_variant" || *c == "downstream_gene_variant") {
            let t = self.tx;
            let v = self.v;
            o.distance = [v.start - t.start, v.start - t.end, v.end - t.start, v.end - t.end].iter().map(|x| x.abs()).min();
        }
        if p.within_feature && p.exon {
            o.cdna_pos = Some(format_coords(self.cdna_start, self.cdna_end));
            if p.coding {
                o.amino_acids = self.pep_allele_string();
                o.codons = self.codon_allele_string();
                o.cds_pos = Some(format_coords(self.cds_start, self.cds_end));
                o.prot_pos = Some(format_coords(self.tl_start, self.tl_end));
            }
        }
        o
    }

    fn pep_allele_string(&self) -> Option<String> {
        let pep = self.alt.peptide.as_ref()?;
        let r = self.refa.peptide.as_ref()?;
        if pep.is_empty() || r.is_empty() {
            return None;
        }
        let ps = String::from_utf8_lossy(pep).to_string();
        let rs = String::from_utf8_lossy(r).to_string();
        Some(if rs != ps { format!("{rs}/{ps}") } else { ps })
    }

    fn codon_position(&self) -> Option<i64> {
        let cs = self.cdna_start?;
        let tcs = self.tx.cdna_coding_start?;
        let ph = self.tx.start_phase.max(0);
        Some((cs - tcs + ph).rem_euclid(3) + 1)
    }

    fn display_codon(&self, al: &Allel) -> Option<String> {
        let c = al.codon.as_ref()?;
        if c.is_empty() {
            return None;
        }
        let mut d: Vec<u8> = c.to_ascii_lowercase();
        if let Some(cp) = self.codon_position() {
            let fs = &al.feature_seq;
            if !fs.is_empty() {
                let pos = (cp - 1) as usize;
                let len = fs.len();
                if pos <= d.len() {
                    let end = (pos + len).min(d.len());
                    for x in &mut d[pos..end] {
                        *x = x.to_ascii_uppercase();
                    }
                }
            }
        }
        Some(String::from_utf8_lossy(&d).to_string())
    }

    fn codon_allele_string(&self) -> Option<String> {
        let a = self.display_codon(&self.alt)?;
        let r = self.display_codon(&self.refa)?;
        Some(format!("{r}/{a}"))
    }

    fn exon_number(&self) -> Option<String> {
        let mut nums: Vec<usize> = self
            .ov_exons
            .iter()
            .filter(|&&i| {
                let (s, e) = self.tx.exons[i];
                overlap(self.v.start, self.v.end, s, e)
            })
            .map(|&i| i + 1)
            .collect();
        num_string(&mut nums, self.tx.exons.len())
    }

    fn intron_number(&self) -> Option<String> {
        let mut nums: Vec<usize> = self
            .ov_introns
            .iter()
            .filter(|&&i| {
                let (s, e) = self.tx.introns[i];
                overlap(self.v.start, self.v.end, s, e)
            })
            .map(|&i| i + 1)
            .collect();
        num_string(&mut nums, self.tx.introns.len())
    }
}

/// Codon und Peptid eines Allels: `vf_seq` in Genomrichtung (leer = "-"),
/// `feature_seq` auf dem Strang des Transkripts, dazu Protein- und
/// CDS-Koordinaten der Variante (`TranscriptVariationAllele::codon/peptide`).
pub(crate) fn codon_pep(
    tx: &Tx,
    vf_seq: &[u8],
    seq: &[u8],
    tl: (Option<i64>, Option<i64>),
    cdsc: (Option<i64>, Option<i64>),
) -> (Option<Vec<u8>>, Option<Vec<u8>>) {
    let (ts, te) = match tl {
        (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
        _ => return (None, None),
    };
    let vf_seq_dash: Vec<u8> = if vf_seq.is_empty() { b"-".to_vec() } else { vf_seq.to_vec() };
    if !is_dna(&vf_seq_dash) {
        return (None, None);
    }
    let (cs, ce) = match cdsc {
        (Some(a), Some(b)) => (a, b),
        _ => return (None, None),
    };
    let codon_cds_start = ts * 3 - 2;
    let codon_cds_end = te * 3;
    let codon_len = codon_cds_end - codon_cds_start + 1;
    let vf_nt_len = ce - cs + 1;
    let allele_len = vf_seq.len() as i64;
    let tr = &tx.translateable;
    let cds: Vec<u8> = if allele_len != vf_nt_len {
        match alternate_cds(tx, seq, cs, ce) {
            Some(x) => x,
            None => return (None, None),
        }
    } else {
        let mut s = tr.clone();
        let a = (cs - 1) as usize;
        if cs < 1 || a > s.len() {
            return (None, None);
        }
        let b = (a + vf_nt_len as usize).min(s.len());
        s.splice(a..b, seq.iter().copied());
        s
    };
    let want = codon_len + (allele_len - vf_nt_len);
    let codon = perl_substr(&cds, codon_cds_start - 1, want);
    if codon.is_empty() {
        return (Some(b"-".to_vec()), Some(b"-".to_vec()));
    }
    if !is_unambiguous(&vf_seq_dash) {
        return (Some(codon), None);
    }
    let table = CodonTable(tx.table);
    let whole = codon.len() / 3 * 3;
    let mut pep = table.translate(&codon[..whole]);
    if ts == 1 && mt_start(tx, &codon) {
        pep[0] = b'M';
    }
    if whole < codon.len() && pep != b"*" {
        pep.push(b'X');
    }
    if pep.is_empty() {
        pep = b"-".to_vec();
    }
    (Some(codon), Some(pep))
}

/// `_get_alternate_cds`: CDS vor der Variante, Allel, CDS danach, 3'-UTR.
/// `_trim_incomplete_codon` lässt wegen `=` statt `==` alles ab drei Basen
/// unverändert; kürzer als drei Basen wird leer.
pub(crate) fn alternate_cds(tx: &Tx, seq: &[u8], cs: i64, ce: i64) -> Option<Vec<u8>> {
    let tr = &tx.translateable;
    if cs - 1 < 0 || (cs - 1) as usize > tr.len() || ce < 0 || ce as usize > tr.len() {
        return None;
    }
    let mut s = tr[..(cs - 1) as usize].to_vec();
    s.extend_from_slice(seq);
    s.extend_from_slice(&tr[ce as usize..]);
    if s.len() < 3 {
        s.clear();
    }
    if let Some(u) = tx.utr3() {
        s.extend_from_slice(u);
    }
    Some(s)
}

/// Schalter ANNO_NUM_DIREKT=0: EXON/INTRON, Positionen und Zahlenfelder
/// wie vorher mit format!.
pub(crate) fn schalter_num_direkt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_NUM_DIREKT").map(|v| v != "0").unwrap_or(true))
}

/// Hängt eine Zahl mit Vorzeichen an (wie `{}`).
pub(crate) fn zahl_i(o: &mut String, n: i64) {
    if n < 0 {
        o.push('-');
    }
    zahl_an(o, n.unsigned_abs());
}

/// Hängt eine Zahl in Dezimalschreibweise an.
pub(crate) fn zahl_an(o: &mut String, mut n: u64) {
    let mut b = [0u8; 20];
    let mut i = b.len();
    loop {
        i -= 1;
        b[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    // SAFETY: nur ASCII-Ziffern.
    o.push_str(unsafe { std::str::from_utf8_unchecked(&b[i..]) });
}

fn num_string(nums: &mut [usize], total: usize) -> Option<String> {
    if nums.is_empty() {
        return None;
    }
    nums.sort();
    if schalter_num_direkt() {
        // Ohne format! (chr21 callgrind: num_string 4,8 % der CSQ-Befehle).
        let mut o = String::with_capacity(16);
        zahl_an(&mut o, nums[0] as u64);
        if nums.len() > 1 {
            o.push('-');
            zahl_an(&mut o, nums[nums.len() - 1] as u64);
        }
        o.push('/');
        zahl_an(&mut o, total as u64);
        return Some(o);
    }
    let s = if nums.len() > 1 { format!("{}-{}", nums[0], nums[nums.len() - 1]) } else { nums[0].to_string() };
    Some(format!("{s}/{total}"))
}

fn before_start(v: &Var, t: &Tx, d: i64) -> bool {
    v.end >= t.start - d && v.end < t.start
}

fn after_end(v: &Var, t: &Tx, d: i64) -> bool {
    v.start <= t.end + d && v.start > t.end
}

pub fn intron_overlap(s: i64, e: i64, is: i64, ie: i64, insertion: bool) -> bool {
    overlap(s, e, is + 2, is + 7)
        || overlap(s, e, ie - 7, ie - 2)
        || overlap(s, e, is - 3, is - 1)
        || overlap(s, e, ie + 1, ie + 3)
        || (insertion && (s == is || e == ie || s == is + 2 || e == ie - 2))
}

pub fn format_coords(s: Option<i64>, e: Option<i64>) -> String {
    if schalter_num_direkt() {
        let mut o = String::with_capacity(24);
        match (s, e) {
            (Some(a), Some(b)) => {
                let (x, y) = if a > b { (b, a) } else { (a, b) };
                zahl_i(&mut o, x);
                if x != y {
                    o.push('-');
                    zahl_i(&mut o, y);
                }
            }
            (Some(a), None) => {
                zahl_i(&mut o, a);
                o.push_str("-?");
            }
            (None, Some(b)) => {
                o.push_str("?-");
                zahl_i(&mut o, b);
            }
            (None, None) => o.push('-'),
        }
        return o;
    }
    match (s, e) {
        (Some(a), Some(b)) => {
            if a > b {
                format!("{b}-{a}")
            } else if a == b {
                a.to_string()
            } else {
                format!("{a}-{b}")
            }
        }
        (Some(a), None) => format!("{a}-?"),
        (None, Some(b)) => format!("?-{b}"),
        (None, None) => "-".to_string(),
    }
}

/// Perl `substr($s, off, len)` für nichtnegative off; kürzt am Ende.
pub fn perl_substr(s: &[u8], off: i64, len: i64) -> Vec<u8> {
    let n = s.len() as i64;
    let mut a = off;
    if a < 0 {
        a += n;
    }
    if a < 0 || a > n || len <= 0 {
        return Vec::new();
    }
    let b = (a + len).min(n);
    s[a as usize..b as usize].to_vec()
}

/// Perl `substr($s, off, len) = $x` (4-Argument-Form sinngemäß).
pub fn perl_substr_replace(s: &mut Vec<u8>, off: i64, len: i64, x: &[u8]) {
    let n = s.len() as i64;
    if off < 0 || off > n {
        return;
    }
    let b = (off + len.max(0)).min(n);
    s.splice(off as usize..b as usize, x.iter().copied());
}

/// `Bio::EnsEMBL::Variation::Utils::Sequence::trim_sequences` (Anfang zuerst, dann Ende).
pub fn trim_sequences(r: &[u8], a: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let mut r = r.to_vec();
    let mut a = a.to_vec();
    while !r.is_empty() && !a.is_empty() && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
    }
    while !r.is_empty() && !a.is_empty() && r[r.len() - 1] == a[a.len() - 1] {
        r.pop();
        a.pop();
    }
    (r, a)
}
