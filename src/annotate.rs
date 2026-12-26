//! VCF annotieren: Folgen je Transkript als INFO/CSQ im Format von VEP.
//!
//! Die ersten 22 CSQ-Felder entsprechen `--fields` aus validation/ (gleiche
//! Reihenfolge wie die gnomAD-4.1-Annotation), damit die Ausgabe direkt mit
//! VEP verglichen werden kann.

use crate::csq::{rank, Regeln, Var};
use crate::fasta::Fasta;
use crate::hgvs::hgvsg;
use crate::index::Index;
use crate::tx::{read_gtf, RawTxPub};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::Path;

/// Wert in FLAGS: Das Indel liegt in einer Wiederholung und trifft in einer gleichwertigen Lage eine
/// Spleißstelle. Sie steht danach noch da, die Folge nennt sie deshalb nicht; bewiesen harmlos ist es nicht.
pub const SPLEISS_LAGE: &str = "splice_shifted";

pub const CSQ_FIELDS: &str = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|ALLELE_NUM|DISTANCE|STRAND|FLAGS|VARIANT_CLASS|HGVSg|CANONICAL|MANE_SELECT|MANE_PLUS_CLINICAL|ENSP";

#[derive(Clone)]
pub struct Optionen {
    pub gtf: String,
    pub fasta: String,
    pub input: String,
    pub output: String,
    pub regeln: Regeln,
    pub threads: usize,
    /// Datenpaket gnomAD (AWGPAK1), optional.
    pub gnomad: Option<String>,
    /// ClinVar-Tabelle (AWGTAB1 aus `anno-wgs-paket clinvar`), optional.
    pub clinvar: Option<String>,
    /// rsID-Tabelle (AWGTAB1 aus `anno-wgs-paket dbsnp`), optional.
    pub rsid: Option<String>,
    /// Kette GRCh37→GRCh38 (UCSC-Chain, gz), nötig für gnomAD/ClinVar/rsID bei GRCh37.
    pub kette: Option<String>,
}

#[derive(Default, Debug)]
pub struct Zaehler {
    pub zeilen: u64,
    pub allele: u64,
    pub uebersprungen: u64,
    pub eintraege: u64,
    /// Allele mit Treffer im gnomAD-Paket.
    pub gnomad_treffer: u64,
    /// Allele mit Treffer in der ClinVar-Tabelle.
    pub clinvar_treffer: u64,
    /// Allele mit rsID.
    pub rsid_treffer: u64,
    /// HCSQ-Angaben (Codon mit mehreren Varianten auf einem Haplotyp).
    pub hcsq: u64,
    /// Geschriebene Zeilen (muss `zeilen` gleichen; Protokoll).
    pub zeilen_aus: u64,
    /// Zeilen auf Chromosomen ohne Referenzsequenz (ohne CSQ weitergegeben).
    pub ohne_referenz: u64,
    /// Zeilen, deren REF nicht zur Referenzsequenz passt (ohne CSQ weitergegeben).
    pub ref_falsch: u64,
    /// Zeilen mit weniger als 8 Spalten oder ohne Zahl in POS (unverändert weitergegeben).
    pub unlesbar: u64,
    /// GRCh37: Allele nach GRCh38 übertragen / ohne Kette / über Blockgrenze oder
    /// Wiederholung mit Lücke / nur auf ALT-Contigs (dann ohne gnomAD, ClinVar, rsID).
    pub lift: [u64; 4],
    /// Davon (`allele`) Strukturvarianten: symbolische Allele und Bruchpunkte.
    pub sv: u64,
}

impl Zaehler {
    /// Zählungen für das Protokoll (genome.log.v1).
    pub fn json(&self) -> crate::protokoll::J {
        use crate::protokoll::J;
        let mut v = vec![
            ("lines_in", J::U(self.zeilen)),
            ("lines_out", J::U(self.zeilen_aus)),
            ("lines_without_reference", J::U(self.ohne_referenz)),
            ("alleles_annotated", J::U(self.allele)),
            ("alleles_skipped_symbolic", J::U(self.uebersprungen)),
            ("csq_entries", J::U(self.eintraege)),
            ("hcsq", J::U(self.hcsq)),
            ("gnomad_hits", J::U(self.gnomad_treffer)),
            ("clinvar_hits", J::U(self.clinvar_treffer)),
            ("rsid_hits", J::U(self.rsid_treffer)),
        ];
        if self.lift.iter().any(|&x| x > 0) {
            // nur bei GRCh37: das Protokoll von GRCh38-Läufen bleibt wie bisher
            v.push(("lifted_to_grch38", J::U(self.lift[0])));
            v.push(("lift_no_chain", J::U(self.lift[1])));
            v.push(("lift_block_boundary", J::U(self.lift[2])));
            v.push(("lift_alt_only", J::U(self.lift[3])));
        }
        // nur wenn es welche gibt
        for (n, x) in [("alleles_structural", self.sv), ("lines_ref_mismatch", self.ref_falsch), ("lines_unreadable", self.unlesbar)] {
            if x > 0 {
                v.push((n, J::U(x)));
            }
        }
        J::o(v)
    }

    /// Hinweise am Ende eines Laufs: Zeilen, die keine Annotation bekommen haben.
    pub fn hinweise(&self) -> Vec<String> {
        let mut v = Vec::new();
        if self.ref_falsch > 0 {
            v.push(crate::txt!(
                "{} lines without CSQ: REF does not match the reference (other build, or damaged line)",
                "{} Zeilen ohne CSQ: REF passt nicht zur Referenz (anderes Build oder beschädigte Zeile)",
                self.ref_falsch
            ));
        }
        if self.unlesbar > 0 {
            v.push(crate::txt!(
                "{} lines unchanged: fewer than 8 tab-separated columns, or POS is not a number",
                "{} Zeilen unverändert: weniger als 8 Spalten mit Tabulator oder POS ist keine Zahl",
                self.unlesbar
            ));
        }
        if self.ohne_referenz > 0 {
            v.push(crate::txt!(
                "{} lines without CSQ: their chromosome is missing in the reference",
                "{} Zeilen ohne CSQ: ihr Chromosom fehlt in der Referenz",
                self.ohne_referenz
            ));
        }
        v
    }
}

/// Wirkung je Folge (VEP Constants, IMPACT).
pub fn impact(term: &str) -> &'static str {
    match term {
        "transcript_ablation" | "splice_acceptor_variant" | "splice_donor_variant" | "stop_gained" | "frameshift_variant" | "stop_lost" | "start_lost"
        | "transcript_amplification" | "feature_elongation" | "feature_truncation" => "HIGH",
        "inframe_insertion" | "inframe_deletion" | "missense_variant" | "protein_altering_variant" => "MODERATE",
        "splice_donor_5th_base_variant" | "splice_region_variant" | "splice_donor_region_variant" | "splice_polypyrimidine_tract_variant"
        | "incomplete_terminal_codon_variant" | "start_retained_variant" | "stop_retained_variant" | "synonymous_variant" => "LOW",
        _ => "MODIFIER",
    }
}

/// Zeichen, die VEP in VCF-Werten maskiert (`;` `=` `,` `|` Leerzeichen).
fn esc(s: &str) -> String {
    if !s.bytes().any(|c| matches!(c, b';' | b'=' | b',' | b'|' | b' ' | b'%')) {
        return s.to_string();
    }
    let mut o = String::with_capacity(s.len() + 6);
    for c in s.chars() {
        match c {
            '%' => o.push_str("%25"),
            ';' => o.push_str("%3B"),
            '=' => o.push_str("%3D"),
            ',' => o.push_str("%2C"),
            '|' => o.push_str("%7C"),
            ' ' => o.push_str("%20"),
            _ => o.push(c),
        }
    }
    o
}

struct Chrom {
    name: String,
    seq: Vec<u8>,
    idx: Index,
    /// RefSeq-Kennung für HGVSg im erkannten Build
    acc: Option<&'static str>,
}

/// Was ein Lauf über das Build weiß: GRCh37 annotiert CSQ auf GRCh37 und sucht in den
/// GRCh38-Paketen über die Kette.
struct Lauf {
    build: crate::build::Build,
    kette: Option<crate::liftover::Kette>,
}

/// Namen, unter denen ein VCF-Chromosom in FASTA und GTF stehen kann: erst genau, dann mit
/// oder ohne "chr" und MT/M getauscht (b37 und hs37d5 "1"/"MT", GENCODE "chr1"/"chrM").
fn namen(c: &str) -> [String; 3] {
    let k = c.strip_prefix("chr").unwrap_or(c);
    let k = if k == "M" { "MT" } else { k };
    let mit = if k == "MT" { "chrM".to_string() } else { format!("chr{k}") };
    [c.to_string(), mit, k.to_string()]
}

/// Suchschlüssel eines Allels: Chromosom, Position, REF, ALT (minimal)
type Schluessel<'c> = (std::borrow::Cow<'c, str>, u32, Vec<u8>, Vec<u8>);

/// Wie die Allele einer Zeile in den GRCh38-Paketen gesucht werden.
#[derive(Clone, Copy)]
enum Schl<'a> {
    /// GRCh38: Chromosom und Position der Zeile
    Direkt,
    /// GRCh37: über die Kette, mit der GRCh37-Sequenz des Chromosoms
    Lift(&'a crate::liftover::Kette, &'a [u8]),
    /// GRCh37 ohne Referenzsequenz: keine Suche
    Keine,
}

impl Schl<'_> {
    fn neu<'a>(lauf: &'a Lauf, ch: Option<&'a Chrom>) -> Schl<'a> {
        match (&lauf.kette, ch) {
            (None, _) => Schl::Direkt,
            (Some(k), Some(ch)) => Schl::Lift(k, &ch.seq),
            (Some(_), None) => Schl::Keine,
        }
    }

    /// Suchschlüssel (Chromosom, Position, REF, ALT, minimal) eines Allels; zählt die
    /// Übertragung, wenn `z` gegeben ist.
    fn schluessel<'c>(self, c: &'c str, pos: u32, r: &[u8], a: &[u8], z: Option<&mut Zaehler>) -> Option<Schluessel<'c>> {
        use crate::liftover::Lift;
        match self {
            Schl::Direkt => {
                let (p, rr, aa) = crate::paket::minimal(pos, r, a);
                Some((std::borrow::Cow::Borrowed(c), p, rr, aa))
            }
            Schl::Keine => None,
            Schl::Lift(k, seq) => {
                let gut = |x: &[u8]| !x.is_empty() && x.iter().all(|b| b"ACGTN".contains(b));
                if !gut(r) || !gut(a) {
                    return None;
                }
                let l = k.variante(c, pos, r, a, seq);
                let i = match &l {
                    Lift::Ja(..) => 0,
                    Lift::Fehlt => 1,
                    Lift::Grenze => 2,
                    Lift::Alt => 3,
                };
                if let Some(z) = z {
                    z.lift[i] += 1;
                }
                match l {
                    Lift::Ja(c38, p, rr, aa) => Some((std::borrow::Cow::Owned(c38), p, rr, aa)),
                    _ => None,
                }
            }
        }
    }
}

/// Chromosom mit Sequenz und Transkripten laden; None, wenn die Referenz es nicht hat.
fn chrom_laden(fa: &mut Fasta, raw: &HashMap<String, Vec<RawTxPub>>, c: &str, build: crate::build::Build) -> std::io::Result<Option<Chrom>> {
    let n = namen(c);
    let Some(f) = n.iter().find(|x| fa.has(x)) else { return Ok(None) };
    fa.keep_only(f);
    let seq = fa.chrom(f)?.to_vec();
    // hg19-chrM (16.571 bp) ist nicht die rCRS, auf der GENCODE v19 und NC_012920.1 liegen
    let mt_fremd = build == crate::build::Build::GRCh37 && n[2] == "MT" && seq.len() != 16_569;
    let txs = if mt_fremd { vec![] } else { n.iter().find_map(|x| raw.get(x)).cloned().unwrap_or_default().into_iter().map(|r| r.build(&seq)).collect() };
    let acc = if mt_fremd { None } else { crate::hgvs::accession(build, c) };
    Ok(Some(Chrom { name: c.to_string(), seq, idx: Index::new(txs), acc }))
}

/// CSQ-Einträge für ein Allel.
/// Hängt einen CSQ-Wert an `o` an (mit "|" davor außer beim ersten): wie
/// `esc` und "-" bleibt leer (außer Allele), aber ohne eigene Zeichenkette.
#[inline]
fn feld(o: &mut String, k: usize, x: &str, maskieren: bool) {
    if k > 0 {
        o.push('|');
        if x == "-" {
            return;
        }
    }
    if !maskieren || !x.bytes().any(|c| matches!(c, b';' | b'=' | b',' | b'|' | b' ' | b'%')) {
        o.push_str(x);
        return;
    }
    for c in x.chars() {
        match c {
            '%' => o.push_str("%25"),
            ';' => o.push_str("%3B"),
            '=' => o.push_str("%3D"),
            ',' => o.push_str("%2C"),
            '|' => o.push_str("%7C"),
            ' ' => o.push_str("%20"),
            _ => o.push(c),
        }
    }
}

/// Schalter ANNO_CSQ_DIREKT=0: CSQ-Werte wieder über 27 Einzel-Strings.
fn schalter_csq_direkt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_CSQ_DIREKT").map(|v| v != "0").unwrap_or(true))
}

/// Einen CSQ-Eintrag an `out` anhängen (Einträge mit "," getrennt). `zahl` ist nur ein Puffer.
#[inline]
#[allow(clippy::too_many_arguments)]
fn eintrag(out: &mut String, allele: &str, tx: &crate::tx::Tx, o: &crate::csq::TxOut, allele_num: usize, class: &str, g: &str, flags: &str, zahl: &mut String) {
    use std::fmt::Write;
    if !out.is_empty() {
        out.push(',');
    }
    let worst = o.consequences.iter().min_by_key(|t| rank(t)).copied().unwrap_or("");
    let id_v: std::borrow::Cow<str> = if schalter_zeile_direkt() && !tx.version.is_empty() {
        let mut x = String::with_capacity(tx.id.len() + tx.version.len() + 1);
        x.push_str(&tx.id);
        x.push('.');
        x.push_str(&tx.version);
        x.into()
    } else if schalter_zeile_direkt() {
        (&tx.id[..]).into()
    } else {
        tx.id_v().into()
    };
    let s = |o: &mut String, k: usize, x: &Option<String>| feld(o, k, x.as_deref().unwrap_or(""), true);
    feld(out, 0, allele, false);
    out.push('|');
    for (j, t) in o.consequences.iter().enumerate() {
        if j > 0 {
            out.push('&');
        }
        out.push_str(t);
    }
    if o.consequences.len() == 1 && o.consequences[0] == "-" {
        out.pop();
    }
    feld(out, 2, impact(worst), false);
    feld(out, 3, &tx.gene_name, false);
    feld(out, 4, &tx.gene_id, false);
    feld(out, 5, "Transcript", false);
    feld(out, 6, &id_v, false);
    feld(out, 7, &tx.biotype, false);
    s(out, 8, &o.exon);
    s(out, 9, &o.intron);
    s(out, 10, &o.hgvsc);
    s(out, 11, &o.hgvsp);
    s(out, 12, &o.cdna_pos);
    s(out, 13, &o.cds_pos);
    s(out, 14, &o.prot_pos);
    s(out, 15, &o.amino_acids);
    s(out, 16, &o.codons);
    zahl.clear();
    if crate::csq::schalter_num_direkt() {
        crate::csq::zahl_an(zahl, allele_num as u64);
    } else {
        let _ = write!(zahl, "{allele_num}");
    }
    feld(out, 17, zahl, false);
    zahl.clear();
    if let Some(d) = o.distance {
        if crate::csq::schalter_num_direkt() {
            crate::csq::zahl_i(zahl, d);
        } else {
            let _ = write!(zahl, "{d}");
        }
    }
    feld(out, 18, zahl, false);
    zahl.clear();
    match tx.strand {
        1 => zahl.push('1'),
        -1 => zahl.push_str("-1"),
        x => {
            let _ = write!(zahl, "{x}");
        }
    }
    feld(out, 19, zahl, false);
    out.push('|');
    out.push_str(flags);
    feld(out, 21, class, false);
    feld(out, 22, g, true);
    feld(out, 23, if tx.canonical { "YES" } else { "" }, false);
    feld(out, 24, if tx.mane_select { &id_v } else { "" }, false);
    feld(out, 25, if tx.mane_plus_clinical { &id_v } else { "" }, false);
    feld(out, 26, &tx.protein_id, false);
}

/// CSQ-Einträge einer Strukturvariante, wie `annotate_allele_direkt`.
fn annotate_sv(ch: &Chrom, sv: &crate::sv::Sv, allele_num: usize, out: &mut String) -> usize {
    let v = crate::sv::als_var(sv, &ch.seq);
    let g = ch.acc.and_then(|acc| crate::sv::hgvsg(sv, v.as_ref(), &ch.seq, acc)).unwrap_or_default();
    let gleich = |c: &str| namen(c)[2] == namen(&ch.name)[2];
    let (mut n, mut zahl) = (0, String::new());
    for ti in ch.idx.near(sv.start, sv.end) {
        let tx = &ch.idx.txs[ti];
        let Some(o) = crate::sv::ausgabe(tx, sv, v.as_ref(), &ch.seq, gleich) else { continue };
        let f = flags(tx, o.spleiss_lage);
        let f = match (sv.ungenau, f) {
            (false, f) => f.to_string(),
            (true, "") => crate::sv::UNGENAU.to_string(),
            (true, f) => format!("{f}&{}", crate::sv::UNGENAU),
        };
        n += 1;
        eintrag(out, sv.name, tx, &o, allele_num, sv.name, &g, &f, &mut zahl);
    }
    if n == 0 {
        if !out.is_empty() {
            out.push(',');
        }
        let mut f = vec![String::new(); 27];
        (f[0], f[1], f[2]) = (sv.name.into(), "intergenic_variant".into(), "MODIFIER".into());
        (f[17], f[21], f[22]) = (allele_num.to_string(), sv.name.into(), esc(&g));
        if sv.ungenau {
            f[20] = crate::sv::UNGENAU.into();
        }
        out.push_str(&f.join("|"));
        n = 1;
    }
    n
}

/// Wie `annotate_allele`, schreibt aber jeden Eintrag direkt in `out`
/// (Einträge mit "," getrennt) und gibt die Anzahl Einträge zurück.
/// chr21 callgrind: annotate_line ohne Ctx 76k Befehle je Zeile.
fn annotate_allele_direkt(ch: &Chrom, v: &Var, allele_num: usize, regeln: Regeln, out: &mut String) -> usize {
    let allele = if v.a.is_empty() { "-".to_string() } else { String::from_utf8_lossy(&v.a).to_string() };
    let class = v.class();
    let g = ch.acc.and_then(|acc| hgvsg(&ch.seq, acc, v)).unwrap_or_default();
    let mut n = 0;
    let mut zahl = String::new();
    for ti in ch.idx.near(v.start, v.end) {
        let tx = &ch.idx.txs[ti];
        let o = crate::lage::ausgabe(tx, v, regeln, &ch.seq);
        if o.consequences == ["intergenic_variant"] {
            continue;
        }
        n += 1;
        eintrag(out, &allele, tx, &o, allele_num, class, &g, flags(tx, o.spleiss_lage), &mut zahl);
    }
    if n == 0 {
        if !out.is_empty() {
            out.push(',');
        }
        let mut f = vec![String::new(); 27];
        f[0] = allele;
        f[1] = "intergenic_variant".into();
        f[2] = "MODIFIER".into();
        f[17] = allele_num.to_string();
        f[21] = class.to_string();
        f[22] = esc(&g);
        out.push_str(&f.join("|"));
        n = 1;
    }
    n
}

/// Spalte FLAGS.
fn flags(tx: &crate::tx::Tx, spleiss_lage: bool) -> &'static str {
    match (tx.cds_start_nf, tx.cds_end_nf, spleiss_lage) {
        (false, false, false) => "",
        (true, false, false) => "cds_start_NF",
        (false, true, false) => "cds_end_NF",
        (true, true, false) => "cds_start_NF&cds_end_NF",
        (false, false, true) => SPLEISS_LAGE,
        (true, false, true) => "cds_start_NF&splice_shifted",
        (false, true, true) => "cds_end_NF&splice_shifted",
        (true, true, true) => "cds_start_NF&cds_end_NF&splice_shifted",
    }
}

fn annotate_allele(ch: &Chrom, v: &Var, allele_num: usize, regeln: Regeln, out: &mut Vec<String>) {
    let allele = if v.a.is_empty() { "-".to_string() } else { String::from_utf8_lossy(&v.a).to_string() };
    let class = v.class();
    let g = ch.acc.and_then(|acc| hgvsg(&ch.seq, acc, v)).unwrap_or_default();
    let mut any = false;
    for ti in ch.idx.near(v.start, v.end) {
        let tx = &ch.idx.txs[ti];
        let o = crate::lage::ausgabe(tx, v, regeln, &ch.seq);
        if o.consequences == ["intergenic_variant"] {
            continue;
        }
        any = true;
        let worst = o.consequences.iter().min_by_key(|t| rank(t)).copied().unwrap_or("");
        let s = |x: &Option<String>| esc(x.as_deref().unwrap_or(""));
        let f: [String; 27] = [
            allele.clone(),
            o.consequences.join("&"),
            impact(worst).to_string(),
            tx.gene_name.clone(),
            tx.gene_id.clone(),
            "Transcript".to_string(),
            tx.id_v(),
            tx.biotype.clone(),
            s(&o.exon),
            s(&o.intron),
            s(&o.hgvsc),
            s(&o.hgvsp),
            s(&o.cdna_pos),
            s(&o.cds_pos),
            s(&o.prot_pos),
            s(&o.amino_acids),
            s(&o.codons),
            allele_num.to_string(),
            o.distance.map(|d| d.to_string()).unwrap_or_default(),
            tx.strand.to_string(),
            flags(tx, o.spleiss_lage).to_string(),
            class.to_string(),
            esc(&g),
            if tx.canonical { "YES".into() } else { String::new() },
            if tx.mane_select { tx.id_v() } else { String::new() },
            if tx.mane_plus_clinical { tx.id_v() } else { String::new() },
            tx.protein_id.clone(),
        ];
        // Wie der VCF-Schreiber von VEP: ein Wert "-" bleibt leer (außer Allele).
        let f: Vec<&str> = f.iter().enumerate().map(|(k, x)| if k > 0 && x == "-" { "" } else { x.as_str() }).collect();
        out.push(f.join("|"));
    }
    if !any {
        let mut f = vec![String::new(); 27];
        f[0] = allele;
        f[1] = "intergenic_variant".into();
        f[2] = "MODIFIER".into();
        f[17] = allele_num.to_string();
        f[21] = class.to_string();
        f[22] = esc(&g);
        out.push(f.join("|"));
    }
}

/// Entfernt ein altes INFO/CSQ aus einer Zeile, die keine neue Annotation bekommt
/// (sonst passte es nicht mehr zum neuen CSQ-Kopf). Mit `ANNO_CSQ_ERSETZEN=0` unverändert.
fn ohne_csq(line: &str) -> String {
    if !schalter_csq_ersetzen() || !line.contains("CSQ=") {
        return line.to_string();
    }
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return line.to_string();
    }
    let rest: Vec<&str> = t[7].split(';').filter(|x| !x.starts_with("CSQ=")).collect();
    let info = if rest.is_empty() { ".".to_string() } else { rest.join(";") };
    let mut o: Vec<&str> = t.clone();
    o[7] = &info;
    o.join("\t")
}

/// Schalter ANNO_ZEILE_DIREKT=0: Ausgabezeile und Transkriptname wie vorher
/// über format!.
fn schalter_zeile_direkt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_ZEILE_DIREKT").map(|v| v != "0").unwrap_or(true))
}

/// Schalter ANNO_REF_PRUEFEN=0: REF nicht mit der Referenz vergleichen (wie VEP ohne
/// `--check_ref`): Eine Variante aus einem anderen Build bekäme sonst eine Folge, die
/// richtig aussieht und falsch ist.
fn schalter_ref_pruefen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_REF_PRUEFEN").map(|v| v != "0").unwrap_or(true))
}

/// Steht `r` ab `pos` in der Referenz? Nur A, C, G und T auf beiden Seiten zählen; in der
/// Referenz kommen auch N und Mehrdeutige (M, R) vor. Symbolische REF gelten als passend.
fn ref_passt(seq: &[u8], pos: i64, r: &[u8]) -> bool {
    let klar = |b: &u8| matches!(b, b'A' | b'C' | b'G' | b'T');
    if r.is_empty() || !r.iter().all(|b| klar(b) || *b == b'N') {
        return true;
    }
    // POS 0 und Länge + 1 stehen in VCF für die Telomere.
    if pos < 1 || pos as usize > seq.len() {
        return (pos == 0 || pos == seq.len() as i64 + 1) && r == b"N";
    }
    seq.get(pos as usize - 1..pos as usize - 1 + r.len()).is_some_and(|s| s.iter().zip(r).all(|(x, y)| x == y || !klar(x) || !klar(y)))
}

/// Schalter `ANNO_ALLEL_LINKS=0`: Allele kürzen wie VEP `--minimal`, erst links, dann rechts.
fn schalter_allel_links() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_ALLEL_LINKS").map(|x| x != "0").unwrap_or(true))
}

/// Eine VCF-Datenzeile annotieren; liefert die Zeile mit CSQ im INFO-Feld.
fn annotate_line(ch: &Chrom, line: &str, regeln: Regeln, z: &mut Zaehler) -> String {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        z.unlesbar += 1;
        return line.to_string();
    }
    let pos: i64 = match t[1].parse() {
        Ok(p) => p,
        Err(_) => {
            z.unlesbar += 1;
            return ohne_csq(line);
        }
    };
    let r = t[3].to_ascii_uppercase();
    if schalter_ref_pruefen() && !ref_passt(&ch.seq, pos, r.as_bytes()) {
        z.ref_falsch += 1;
        return ohne_csq(line);
    }
    let mut csq = Vec::new();
    let direkt = schalter_csq_direkt();
    let mut cs = if schalter_zeile_direkt() { String::with_capacity(4096) } else { String::new() };
    let mut ncs = 0usize;
    for (i, alt) in t[4].split(',').enumerate() {
        let a = alt.to_ascii_uppercase();
        if !r.bytes().all(|c| b"ACGTN".contains(&c)) || !a.bytes().all(|c| b"ACGTN".contains(&c)) || a.is_empty() || (schalter_ref_pruefen() && (r.is_empty() || a == r)) {
            if regeln == Regeln::V116 && crate::sv::schalter_sv() {
                if let Some(sv) = crate::sv::lesen(pos, alt, i, t[7], ch.seq.len() as i64) {
                    z.allele += 1;
                    z.sv += 1;
                    if direkt {
                        ncs += annotate_sv(ch, &sv, i + 1, &mut cs);
                    } else {
                        let mut x = String::new();
                        annotate_sv(ch, &sv, i + 1, &mut x);
                        csq.extend(x.split(',').map(String::from));
                    }
                    continue;
                }
            }
            // `*`, `.`, `<NON_REF>` und Strukturvarianten ohne END und SVLEN bekommen keine
            // Annotation; ALT gleich REF ist keine Variante.
            z.uebersprungen += 1;
            continue;
        }
        z.allele += 1;
        let mut v = Var::from_vcf(pos, r.as_bytes(), a.as_bytes());
        if regeln == Regeln::V116 && schalter_allel_links() {
            v.knapp();
            crate::lage::links(&mut v, &ch.seq);
        } else {
            v.minimise();
        }
        if direkt {
            ncs += annotate_allele_direkt(ch, &v, i + 1, regeln, &mut cs);
        } else {
            annotate_allele(ch, &v, i + 1, regeln, &mut csq);
        }
    }
    if !direkt {
        ncs = csq.len();
        cs = csq.join(",");
    }
    z.eintraege += ncs as u64;
    if ncs == 0 {
        return ohne_csq(line);
    }
    if schalter_zeile_direkt() && schalter_csq_ersetzen() {
        // Zeile in einem Zug: CSQ wird nur einmal kopiert (vorher zweimal,
        // chr21 callgrind: memcpy 11 % der CSQ-Befehle).
        let mut o = String::with_capacity(line.len() + cs.len() + 8);
        for x in &t[..7] {
            o.push_str(x);
            o.push('\t');
        }
        for x in t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("CSQ=")) {
            o.push_str(x);
            o.push(';');
        }
        o.push_str("CSQ=");
        o.push_str(&cs);
        for x in &t[8..] {
            o.push('\t');
            o.push_str(x);
        }
        return o;
    }
    // Eine vorhandene CSQ-Angabe wird ersetzt, nicht verdoppelt.
    let info = if !schalter_csq_ersetzen() {
        if t[7] == "." || t[7].is_empty() { format!("CSQ={cs}") } else { format!("{};CSQ={cs}", t[7]) }
    } else {
        let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("CSQ=")).collect();
        if alt_info.is_empty() { format!("CSQ={cs}") } else { format!("{};CSQ={cs}", alt_info.join(";")) }
    };
    let mut o = String::with_capacity(line.len() + info.len());
    for (k, x) in t.iter().enumerate() {
        if k > 0 {
            o.push('\t');
        }
        o.push_str(if k == 7 { &info } else { x });
    }
    o
}

/// INFO-Felder aus dem gnomAD-Paket (Number=A, "." ohne Treffer).
const GNOMAD_FELDER: [(&str, &str, &str); 15] = [
    ("gnomAD_AC", "Integer", "Alternate allele count, gnomAD joint v4.1 (exomes + genomes)"),
    ("gnomAD_AN", "Integer", "Total number of alleles, gnomAD joint v4.1"),
    ("gnomAD_AF", "Float", "Alternate allele frequency AC/AN, gnomAD joint v4.1"),
    ("gnomAD_nhomalt", "Integer", "Number of homozygous individuals, gnomAD joint v4.1"),
    ("gnomAD_FAF95", "Float", "Filtering allele frequency (95% CI), fafmax_faf95_max_joint, gnomAD joint v4.1"),
    ("gnomAD_grpmax", "String", "Genetic ancestry group with the highest AF, gnomAD joint v4.1"),
    ("gnomAD_FILTER", "String", "FILTER of gnomAD joint v4.1 (PASS, EXOMES_FILTERED, GENOMES_FILTERED, BOTH_FILTERED)"),
    ("gnomAD_AF_afr", "Float", "AF African/African American, gnomAD joint v4.1"),
    ("gnomAD_AF_amr", "Float", "AF Admixed American, gnomAD joint v4.1"),
    ("gnomAD_AF_asj", "Float", "AF Ashkenazi Jewish, gnomAD joint v4.1"),
    ("gnomAD_AF_eas", "Float", "AF East Asian, gnomAD joint v4.1"),
    ("gnomAD_AF_fin", "Float", "AF Finnish, gnomAD joint v4.1"),
    ("gnomAD_AF_mid", "Float", "AF Middle Eastern, gnomAD joint v4.1"),
    ("gnomAD_AF_nfe", "Float", "AF Non-Finnish European, gnomAD joint v4.1"),
    ("gnomAD_AF_sas", "Float", "AF South Asian, gnomAD joint v4.1"),
];

fn gnomad_header() -> Vec<String> {
    GNOMAD_FELDER
        .iter()
        .map(|(id, t, d)| format!("INFO=<ID={id},Number=A,Type={t},Description=\"{d}. Missing (.) if not in gnomAD with AC>0.\">"))
        .collect()
}

/// AF wie gnomAD mit sechs gültigen Stellen; 0 bei AC 0.
fn af_text(ac: u64, an: u64) -> String {
    if ac == 0 {
        "0".into()
    } else if an == 0 {
        ".".into()
    } else {
        crate::paket::fmt6(ac as f64 / an as f64)
    }
}

/// Werte der gnomAD-Felder für einen Eintrag, Reihenfolge wie GNOMAD_FELDER.
fn gnomad_werte(e: &crate::paket::Eintrag) -> [String; 15] {
    let mut v: [String; 15] = Default::default();
    v[0] = e.ac.to_string();
    v[1] = e.an.to_string();
    v[2] = af_text(e.ac, e.an);
    v[3] = e.nhomalt.to_string();
    v[4] = e.faf_text();
    v[5] = e.grpmax_text().to_string();
    v[6] = e.filter.split('|').next().unwrap_or(".").to_string();
    for g in 0..8 {
        v[7 + g] = af_text(e.gac[g], e.gan[g]);
    }
    v
}

/// ClinVar-Felder: Ausgabename, Schlüssel in ClinVar-INFO ("" = Spalte ID).
const CLINVAR_FELDER: [(&str, &str, &str); 9] = [
    ("ClinVar_ID", "", "ClinVar Variation ID"),
    ("ClinVar_CLNSIG", "CLNSIG", "ClinVar germline classification (CLNSIG)"),
    ("ClinVar_CLNREVSTAT", "CLNREVSTAT", "ClinVar review status (CLNREVSTAT)"),
    ("ClinVar_CLNDN", "CLNDN", "ClinVar disease name (CLNDN)"),
    ("ClinVar_CLNSIGCONF", "CLNSIGCONF", "ClinVar conflicting classifications (CLNSIGCONF)"),
    ("ClinVar_ONC", "ONC", "ClinVar oncogenicity classification (ONC)"),
    ("ClinVar_ONCREVSTAT", "ONCREVSTAT", "ClinVar oncogenicity review status (ONCREVSTAT)"),
    ("ClinVar_SCI", "SCI", "ClinVar somatic clinical impact (SCI)"),
    ("ClinVar_SCIREVSTAT", "SCIREVSTAT", "ClinVar somatic clinical impact review status (SCIREVSTAT)"),
];

fn clinvar_header() -> Vec<String> {
    CLINVAR_FELDER
        .iter()
        .map(|(id, _, d)| format!("INFO=<ID={id},Number=A,Type=String,Description=\"{d}, value as in the ClinVar VCF with ',' written as %2C; several ClinVar records for one allele joined by '&'. Missing (.) if not in ClinVar.\">"))
        .collect()
}

/// Hängt die ClinVar-Felder an eine Zeile; alte ClinVar_-Felder fallen weg.
fn clinvar_anhaengen(tb: &mut impl crate::tabelle::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let alts: Vec<&str> = t[4].split(',').collect();
    let mut spalten: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); CLINVAR_FELDER.len()];
    let mut treffer = false;
    for alt in &alts {
        let a = alt.to_ascii_uppercase();
        let zs = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            tb.suche(t[0], p, &rr, &aa)?
        } else {
            Vec::new()
        };
        if zs.is_empty() {
            spalten.iter_mut().for_each(|s| s.push(".".into()));
            continue;
        }
        treffer = true;
        z.clinvar_treffer += 1;
        for (k, (_, key, _)) in CLINVAR_FELDER.iter().enumerate() {
            let werte: Vec<String> = zs
                .iter()
                .map(|zl| {
                    let v: &[u8] = if key.is_empty() {
                        &zl.felder[0]
                    } else {
                        zl.felder[1].split(|&c| c == b';').find_map(|kv| kv.strip_prefix(key.as_bytes()).and_then(|x| x.strip_prefix(b"="))).unwrap_or(b".")
                    };
                    String::from_utf8_lossy(v).replace(',', "%2C")
                })
                .collect();
            spalten[k].push(if werte.iter().all(|w| w == ".") { ".".into() } else { werte.join("&") });
        }
    }
    let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("ClinVar_")).collect();
    let mut info = alt_info.join(";");
    if treffer {
        for (k, (id, _, _)) in CLINVAR_FELDER.iter().enumerate() {
            if spalten[k].iter().all(|w| w == ".") {
                continue;
            }
            if !info.is_empty() {
                info.push(';');
            }
            info.push_str(id);
            info.push('=');
            info.push_str(&spalten[k].join(","));
        }
    }
    if info.is_empty() {
        info.push('.');
    }
    let mut o: Vec<&str> = t.clone();
    o[7] = &info;
    Ok(o.join("\t"))
}

const RSID_HEADER: &str = "INFO=<ID=dbSNP,Number=A,Type=String,Description=\"dbSNP rsID of the allele (REF/ALT trimmed as in gnomAD); several joined by '&'. Missing (.) if not in dbSNP. An empty ID column is filled with these rsIDs.\">";

/// Schreibt INFO/dbSNP je ALT und füllt eine leere ID-Spalte; altes dbSNP= fällt weg.
fn rsid_anhaengen(tb: &mut impl crate::tabelle::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let mut je: Vec<String> = Vec::new();
    let mut alle: Vec<String> = Vec::new();
    for alt in t[4].split(',') {
        let a = alt.to_ascii_uppercase();
        let zs = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            tb.suche(t[0], p, &rr, &aa)?
        } else {
            Vec::new()
        };
        let mut ids: Vec<String> = Vec::new();
        for zl in &zs {
            for x in zl.felder[0].split(|&c| c == b';') {
                let id = format!("rs{}", String::from_utf8_lossy(x));
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        if !ids.is_empty() {
            z.rsid_treffer += 1;
        }
        for id in &ids {
            if !alle.contains(id) {
                alle.push(id.clone());
            }
        }
        je.push(if ids.is_empty() { ".".into() } else { ids.join("&") });
    }
    let mut info: Vec<String> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("dbSNP=")).map(|x| x.to_string()).collect();
    if !alle.is_empty() {
        info.push(format!("dbSNP={}", je.join(",")));
    }
    let info = if info.is_empty() { ".".to_string() } else { info.join(";") };
    let id = if t[2] == "." && !alle.is_empty() { alle.join(";") } else { t[2].to_string() };
    let mut o: Vec<&str> = t.clone();
    o[2] = &id;
    o[7] = &info;
    Ok(o.join("\t"))
}

/// Hängt die gnomAD-Felder an eine (schon annotierte) Zeile; alte gnomAD_-Felder fallen weg.
fn gnomad_anhaengen(pk: &mut impl crate::paket::Suche, line: String, z: &mut Zaehler) -> std::io::Result<String> {
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let alts: Vec<&str> = t[4].split(',').collect();
    let mut spalten: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); GNOMAD_FELDER.len()];
    let mut treffer = false;
    for alt in &alts {
        let a = alt.to_ascii_uppercase();
        let gefunden = if r.bytes().all(|c| b"ACGTN".contains(&c)) && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c)) {
            let (p, rr, aa) = crate::paket::minimal(pos, r.as_bytes(), a.as_bytes());
            pk.suche(t[0], p, &rr, &aa)?
        } else {
            None
        };
        match gefunden {
            Some(e) => {
                treffer = true;
                z.gnomad_treffer += 1;
                for (k, w) in gnomad_werte(&e).into_iter().enumerate() {
                    spalten[k].push(w);
                }
            }
            None => spalten.iter_mut().for_each(|s| s.push(".".into())),
        }
    }
    let alt_info: Vec<&str> = t[7].split(';').filter(|x| !x.is_empty() && *x != "." && !x.starts_with("gnomAD_")).collect();
    let mut info = alt_info.join(";");
    if treffer {
        for (k, (id, _, _)) in GNOMAD_FELDER.iter().enumerate() {
            if !info.is_empty() {
                info.push(';');
            }
            info.push_str(id);
            info.push('=');
            info.push_str(&spalten[k].join(","));
        }
    }
    if info.is_empty() {
        info.push('.');
    }
    if info == t[7] {
        return Ok(line);
    }
    let mut o = String::with_capacity(line.len() + info.len());
    for (k, x) in t.iter().enumerate() {
        if k > 0 {
            o.push('\t');
        }
        o.push_str(if k == 7 { &info } else { x });
    }
    Ok(o)
}

/// gnomAD, ClinVar und rsIDs in einem Durchgang an eine Zeile hängen: gleiche
/// Ausgabe wie `gnomad_anhaengen`, `clinvar_anhaengen` und `rsid_anhaengen`
/// nacheinander, aber die Zeile (mit langem CSQ) wird nur einmal zerlegt und
/// neu gebaut (HG002 ganz: 77 s Rechenzeit für das Anhängen).
fn alle_anhaengen(
    schl: Schl,
    mut pk: Option<&mut crate::paket::Sicht>,
    mut tb: Option<&mut crate::tabelle::Sicht>,
    mut rs: Option<&mut crate::tabelle::Sicht>,
    line: String,
    z: &mut Zaehler,
) -> std::io::Result<String> {
    use crate::paket::Suche as _;
    use crate::tabelle::Suche as _;
    let t: Vec<&str> = line.splitn(9, '\t').collect();
    if t.len() < 8 {
        return Ok(line);
    }
    let Ok(pos) = t[1].parse::<u32>() else { return Ok(line) };
    let r = t[3].to_ascii_uppercase();
    let r_ok = r.bytes().all(|c| b"ACGTN".contains(&c));
    let alts: Vec<&str> = t[4].split(',').collect();
    let mut g_sp: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); GNOMAD_FELDER.len()];
    let mut c_sp: Vec<Vec<String>> = vec![Vec::with_capacity(alts.len()); CLINVAR_FELDER.len()];
    let (mut g_tr, mut c_tr) = (false, false);
    let mut je: Vec<String> = Vec::new();
    let mut alle: Vec<String> = Vec::new();
    for alt in &alts {
        let a = alt.to_ascii_uppercase();
        let ok = r_ok && !a.is_empty() && a.bytes().all(|c| b"ACGTN".contains(&c));
        let m = if ok { schl.schluessel(t[0], pos, r.as_bytes(), a.as_bytes(), Some(z)) } else { None };
        if let Some(pk) = pk.as_deref_mut() {
            let gefunden = match &m {
                Some((c, p, rr, aa)) => pk.suche(c, *p, rr, aa)?,
                None => None,
            };
            match gefunden {
                Some(e) => {
                    g_tr = true;
                    z.gnomad_treffer += 1;
                    for (k, w) in gnomad_werte(&e).into_iter().enumerate() {
                        g_sp[k].push(w);
                    }
                }
                None => g_sp.iter_mut().for_each(|s| s.push(".".into())),
            }
        }
        if let Some(tb) = tb.as_deref_mut() {
            let zs = match &m {
                Some((c, p, rr, aa)) => tb.suche(c, *p, rr, aa)?,
                None => Vec::new(),
            };
            if zs.is_empty() {
                c_sp.iter_mut().for_each(|s| s.push(".".into()));
            } else {
                c_tr = true;
                z.clinvar_treffer += 1;
                for (k, (_, key, _)) in CLINVAR_FELDER.iter().enumerate() {
                    let werte: Vec<String> = zs
                        .iter()
                        .map(|zl| {
                            let v: &[u8] = if key.is_empty() {
                                &zl.felder[0]
                            } else {
                                zl.felder[1].split(|&c| c == b';').find_map(|kv| kv.strip_prefix(key.as_bytes()).and_then(|x| x.strip_prefix(b"="))).unwrap_or(b".")
                            };
                            String::from_utf8_lossy(v).replace(',', "%2C")
                        })
                        .collect();
                    c_sp[k].push(if werte.iter().all(|w| w == ".") { ".".into() } else { werte.join("&") });
                }
            }
        }
        if let Some(rs) = rs.as_deref_mut() {
            let zs = match &m {
                Some((c, p, rr, aa)) => rs.suche(c, *p, rr, aa)?,
                None => Vec::new(),
            };
            let mut ids: Vec<String> = Vec::new();
            for zl in &zs {
                for x in zl.felder[0].split(|&c| c == b';') {
                    let id = format!("rs{}", String::from_utf8_lossy(x));
                    if !ids.contains(&id) {
                        ids.push(id);
                    }
                }
            }
            if !ids.is_empty() {
                z.rsid_treffer += 1;
            }
            for id in &ids {
                if !alle.contains(id) {
                    alle.push(id.clone());
                }
            }
            je.push(if ids.is_empty() { ".".into() } else { ids.join("&") });
        }
    }
    let mut info = String::with_capacity(t[7].len() + 512);
    for x in t[7].split(';') {
        if x.is_empty() || x == "." || (pk.is_some() && x.starts_with("gnomAD_")) || (tb.is_some() && x.starts_with("ClinVar_")) || (rs.is_some() && x.starts_with("dbSNP=")) {
            continue;
        }
        if !info.is_empty() {
            info.push(';');
        }
        info.push_str(x);
    }
    let mut feld = |id: &str, w: &[String]| {
        if !info.is_empty() {
            info.push(';');
        }
        info.push_str(id);
        info.push('=');
        info.push_str(&w.join(","));
    };
    if g_tr {
        for (k, (id, _, _)) in GNOMAD_FELDER.iter().enumerate() {
            feld(id, &g_sp[k]);
        }
    }
    if c_tr {
        for (k, (id, _, _)) in CLINVAR_FELDER.iter().enumerate() {
            if !c_sp[k].iter().all(|w| w == ".") {
                feld(id, &c_sp[k]);
            }
        }
    }
    if !alle.is_empty() {
        feld("dbSNP", &je);
    }
    if info.is_empty() {
        info.push('.');
    }
    let id = if rs.is_some() && t[2] == "." && !alle.is_empty() { alle.join(";") } else { t[2].to_string() };
    if info == t[7] && id == t[2] {
        return Ok(line);
    }
    let mut o = String::with_capacity(line.len() + info.len());
    for (k, x) in t.iter().enumerate() {
        if k > 0 {
            o.push('\t');
        }
        o.push_str(match k {
            2 => &id,
            7 => &info,
            _ => x,
        });
    }
    Ok(o)
}

fn pos_von(l: &str) -> i64 {
    l.split('\t').nth(1).and_then(|x| x.parse().ok()).unwrap_or(0)
}

fn open_reader(p: &str) -> std::io::Result<Box<dyn BufRead>> {
    let f = File::open(p)?;
    Ok(if p.ends_with(".gz") || p.ends_with(".bgz") {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// VCF, VCF.gz oder BCF öffnen. Neben BGZF geht auch gewöhnliches gzip (`gzip datei.vcf`).
/// Fehlt am Ende einer BGZF-Datei der leere Schlussblock, ist sie vermutlich abgeschnitten:
/// Das lässt sich nur hier erkennen, denn an einer Blockgrenze sieht das Ende normal aus.
pub fn vcf_oeffnen(p: &Path, threads: usize) -> std::io::Result<gc_io::vcf::Reader> {
    // gc-io meldet auf Deutsch; die häufigsten zwei Fälle in der Sprache der Meldungen.
    vcf_reader(p, threads).map_err(|e| match e.to_string() {
        t if t.contains("Datenzeile vor #CHROM") => std::io::Error::new(e.kind(), crate::txt!("no VCF: data before the header line #CHROM", "kein VCF: Daten vor der Kopfzeile #CHROM")),
        t if t.contains("Datei endet vor #CHROM") => std::io::Error::new(e.kind(), crate::txt!("no VCF: the header line #CHROM is missing", "kein VCF: Die Kopfzeile #CHROM fehlt")),
        _ => e,
    })
}

fn vcf_reader(p: &Path, threads: usize) -> std::io::Result<gc_io::vcf::Reader> {
    let mut f = File::open(p)?;
    let mut kopf = [0u8; 4];
    let gz = f.read_exact(&mut kopf).is_ok() && kopf[..2] == [0x1f, 0x8b];
    if gz && kopf[3] & 4 == 0 {
        f.rewind()?;
        return gc_io::vcf::Reader::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)), threads);
    }
    if gz && !gc_io::bgzf::has_eof_marker(&mut f)? {
        let text = crate::txt!("{}: the end marker of the compressed file is missing, it is probably truncated", "{}: Die Endmarke der gepackten Datei fehlt, sie ist vermutlich abgeschnitten", p.display());
        crate::protokoll::warnung("read", &text);
        eprintln!("{}", crate::txt!("anno-wgs: warning: {text}", "anno-wgs: Warnung: {text}"));
    }
    gc_io::vcf::Reader::open(p, threads)
}

/// Zeilen eines Blocks parallel annotieren, Reihenfolge bleibt erhalten.
fn run_block(ch: &Chrom, lines: &[String], regeln: Regeln, threads: usize, z: &mut Zaehler) -> Vec<String> {
    let n = threads.max(1);
    if n == 1 || lines.len() < 64 {
        return lines.iter().map(|l| annotate_line(ch, l, regeln, z)).collect();
    }
    let chunk = lines.len().div_ceil(n);
    let parts: Vec<(Vec<String>, Zaehler)> = std::thread::scope(|s| {
        let hs: Vec<_> = lines
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    let mut zz = Zaehler::default();
                    let v: Vec<String> = c.iter().map(|l| annotate_line(ch, l, regeln, &mut zz)).collect();
                    (v, zz)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().expect("Thread")).collect()
    });
    let mut out = Vec::with_capacity(lines.len());
    for (v, zz) in parts {
        z.allele += zz.allele;
        z.uebersprungen += zz.uebersprungen;
        z.ref_falsch += zz.ref_falsch;
        z.unlesbar += zz.unlesbar;
        z.eintraege += zz.eintraege;
        out.extend(v);
    }
    out
}

/// Schalter `ANNO_CSQ_ERSETZEN=0`: vorhandenes INFO/CSQ bleibt stehen (doppelter Schlüssel wie bis 0.1.0).
fn schalter_csq_ersetzen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_CSQ_ERSETZEN").map(|v| v != "0").unwrap_or(true))
}

/// Schalter `ANNO_GCIO=0`: Ein- und Ausgabe nur als VCF-Text/gzip wie bis 0.1.0.
fn schalter_gcio() -> bool {
    std::env::var("ANNO_GCIO").map(|v| v != "0").unwrap_or(true)
}

fn csq_header(o: &Optionen) -> String {
    format!(
        "INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from anno-wgs {} (rules VEP {}). Format: {}\">",
        env!("CARGO_PKG_VERSION"),
        if o.regeln == Regeln::V105 { "105" } else { "116" },
        CSQ_FIELDS
    )
}

/// Ausgabeformat nach Dateiendung: .bcf, .vcf.gz/.bgz, sonst VCF-Text.
fn out_fmt(p: &str) -> gc_io::vcf::OutFmt {
    use gc_io::vcf::OutFmt;
    let p = p.strip_suffix(".part").unwrap_or(p);
    if p.ends_with(".bcf") {
        OutFmt::B
    } else if p.ends_with(".gz") || p.ends_with(".bgz") {
        OutFmt::Z
    } else {
        OutFmt::V
    }
}

/// Build festlegen (Referenz vor VCF, ohne Angabe GRCh38), Kette laden und beides protokollieren.
fn lauf_bauen(o: &Optionen, b_vcf: Option<crate::build::Build>, b_fa: Option<crate::build::Build>) -> std::io::Result<Lauf> {
    use crate::build::Build;
    use crate::protokoll::{self as pr, J};
    crate::build::gleich(&o.input, b_vcf, &o.fasta, b_fa)?;
    let build = b_fa.or(b_vcf).unwrap_or(Build::GRCh38);
    let grund = match (b_fa, b_vcf) {
        _ if !crate::build::schalter() => "build check off (ANNO_BUILD_PRUEFEN=0), GRCh38 assumed",
        (Some(_), _) => "lengths of the main chromosomes in the reference",
        (None, Some(_)) => "contig lengths in the VCF header",
        (None, None) => "no main chromosome with known length, GRCh38 assumed",
    };
    pr::entscheidung("annotate", "build", build.name(), grund, J::o(vec![]));
    let suche = o.gnomad.is_some() || o.clinvar.is_some() || o.rsid.is_some();
    let kette = if build == Build::GRCh37 && suche {
        let Some(k) = &o.kette else {
            return Err(std::io::Error::new(
                std::io::ErrorKind::NotFound,
                crate::txt!("GRCh37: gnomAD, ClinVar and rsIDs are on GRCh38 and need the chain grch37_to_grch38.over.chain.gz (in the pack folder or with --chain)", "GRCh37: gnomAD, ClinVar und rsIDs liegen auf GRCh38 und brauchen die Kette grch37_to_grch38.over.chain.gz (im Paketordner oder mit --kette)"),
            ));
        };
        let k = crate::liftover::Kette::lesen(k)?;
        pr::entscheidung("annotate", "liftover", "GRCh37 to GRCh38 for gnomAD/ClinVar/rsID lookups", "annotation packs are GRCh38; CSQ and HGVS stay on GRCh37", J::o(vec![]));
        Some(k)
    } else {
        None
    };
    Ok(Lauf { build, kette })
}

/// Zeigen beide Pfade auf dieselbe Datei? Die Ausgabe würde sonst die Eingabe überschreiben.
pub fn gleiche_datei(a: &str, b: &str) -> bool {
    matches!((std::fs::canonicalize(a), std::fs::canonicalize(b)), (Ok(a), Ok(b)) if a == b)
}

/// Annotieren. Die Ausgabe entsteht als `<Ausgabe>.part` und bekommt ihren Namen erst, wenn
/// sie vollständig ist: Eine halbe Datei nach einem Abbruch sähe sonst wie ein Ergebnis aus.
pub fn run(o: &Optionen) -> std::io::Result<Zaehler> {
    if o.output == "-" {
        return run_offen(o);
    }
    // Eine Pipe oder ein Gerät (/dev/null) lässt sich nicht umbenennen.
    if std::fs::metadata(&o.output).is_ok_and(|m| !m.is_file()) {
        return run_offen(o);
    }
    let teil = format!("{}.part", o.output);
    let r = run_offen(&Optionen { output: teil.clone(), ..o.clone() }).and_then(|z| std::fs::rename(&teil, &o.output).map(|_| z));
    if r.is_err() {
        let _ = std::fs::remove_file(&teil);
    }
    r
}

fn run_offen(o: &Optionen) -> std::io::Result<Zaehler> {
    if !schalter_gcio() {
        return run_text(o);
    }
    use crate::protokoll::{self as pr, J};
    let mut fa = Fasta::open(Path::new(&o.fasta))?;
    let b_fa = crate::build::pruefe(&o.fasta, fa.contigs())?;
    let t = std::time::Instant::now();
    let schritt = pr::beginn("transcripts");
    let mut raw: HashMap<String, Vec<RawTxPub>> = HashMap::new();
    let mut n_tx = 0u64;
    for r in read_gtf(Path::new(&o.gtf), &[])? {
        raw.entry(r.chrom().to_string()).or_default().push(r);
        n_tx += 1;
    }
    schritt.ende(J::o(vec![("transcripts", J::U(n_tx)), ("chromosomes", J::U(raw.len() as u64))]));
    if std::env::var("ANNO_ZEIT").is_ok_and(|v| v == "1") {
        eprintln!("anno-wgs: GTF read in {:.1} s", t.elapsed().as_secs_f64());
    }
    // VCF, VCF.gz und BCF; Datensätze kommen als VCF-Textzeilen.
    let mut rdr = vcf_oeffnen(Path::new(&o.input), o.threads.clamp(1, 4))?;
    let b_vcf = crate::build::pruefe(
        &o.input,
        rdr.header.lines.iter().filter(|l| l.key == "contig").filter_map(|l| Some((l.id()?, l.get("length")?.parse().ok()?))),
    )?;
    let lauf = lauf_bauen(o, b_vcf, b_fa)?;
    let mut header = rdr.header.clone();
    if schalter_csq_ersetzen() {
        header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("CSQ")));
    }
    header.push_meta(&csq_header(o))?;
    let haplo = crate::haplo::schalter() && !header.samples.is_empty();
    pr::entscheidung(
        "annotate",
        "HCSQ",
        if haplo { "on" } else { "off" },
        if !crate::haplo::schalter() {
            "switched off with ANNO_HAPLOTYP=0"
        } else if header.samples.is_empty() {
            "the VCF has no sample columns, so no haplotypes"
        } else {
            "the VCF has sample columns: variants in the same codon on the same haplotype are combined"
        },
        J::o(vec![("samples", J::U(header.samples.len() as u64))]),
    );
    let schritt = pr::beginn("packs");
    if haplo {
        header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("HCSQ")));
        header.push_meta(&format!(
            "INFO=<ID=HCSQ,Number=.,Type=String,Description=\"Combined effect of {} on the same haplotype (per sample; homozygous or same phase). Format: {}\">",
            match (crate::haplo::schalter_indel(), crate::haplo::schalter_raster()) {
                (false, _) => "SNVs in the same codon",
                (true, false) => "variants in the same codon",
                (true, true) => "variants in the same codon, or of frameshifts that restore the reading frame,",
            },
            crate::haplo::HCSQ_FIELDS
        ))?;
    }
    let mut pk = match &o.gnomad {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id().is_some_and(|i| i.starts_with("gnomAD_"))));
            for h in gnomad_header() {
                header.push_meta(&h)?;
            }
            Some(crate::paket::Paket::open(p)?)
        }
        None => None,
    };
    let mut tb = match &o.clinvar {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id().is_some_and(|i| i.starts_with("ClinVar_"))));
            for h in clinvar_header() {
                header.push_meta(&h)?;
            }
            Some(crate::tabelle::Tabelle::open(p)?)
        }
        None => None,
    };
    let mut rs = match &o.rsid {
        Some(p) => {
            header.lines.retain(|l| !(l.key == "INFO" && l.id() == Some("dbSNP")));
            header.push_meta(RSID_HEADER)?;
            Some(crate::tabelle::Tabelle::open(p)?)
        }
        None => None,
    };
    schritt.ende(J::o(vec![("gnomad", J::B(pk.is_some())), ("clinvar", J::B(tb.is_some())), ("rsid", J::B(rs.is_some()))]));
    let mut w = if o.output == "-" {
        gc_io::vcf::Writer::new(Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout())), header, gc_io::vcf::OutFmt::V, 1, 6)?
    } else {
        // Stufe der BGZF-Ausgabe (ANNO_GZ_STUFE, Messung in docs/entwicklung.de.md).
        let stufe = std::env::var("ANNO_GZ_STUFE").ok().and_then(|v| v.parse().ok()).unwrap_or(6);
        if matches!(out_fmt(&o.output), gc_io::vcf::OutFmt::Z) {
            pr::entscheidung("write", "compression", &format!("BGZF level {stufe}"), "level 6 is the default (ANNO_GZ_STUFE)", J::o(vec![("level", J::U(stufe as u64))]));
        }
        let f = BufWriter::with_capacity(1 << 20, File::create(&o.output)?);
        gc_io::vcf::Writer::new(Box::new(f), header, out_fmt(&o.output), o.threads.clamp(1, 4), stufe)?
    };
    let schritt = pr::beginn("annotate");
    if lauf.kette.is_some() && !schalter_pipeline() {
        return Err(std::io::Error::other(crate::txt!("GRCh37 with gnomAD, ClinVar or rsIDs runs only through the pipeline (leave out ANNO_PIPELINE=0)", "GRCh37 mit gnomAD, ClinVar oder rsIDs läuft nur über die Pipeline (ANNO_PIPELINE=0 weglassen)")));
    }
    if schalter_pipeline() {
        let z = pipeline(o, &lauf, rdr, w, fa, raw, haplo, pk.as_ref(), tb.as_ref(), rs.as_ref())?;
        schritt.ende(z.json());
        return Ok(z);
    }
    let mut z = Zaehler::default();
    let mut cur: Option<Chrom> = None;
    let mut block: Vec<String> = Vec::new();
    const BLOCK: usize = 20_000;
    let mut flush = |cur: &Option<Chrom>, block: &mut Vec<String>, w: &mut gc_io::vcf::Writer, z: &mut Zaehler| -> std::io::Result<()> {
        if block.is_empty() {
            return Ok(());
        }
        let zeilen = match cur {
            Some(ch) => {
                let mut v = run_block(ch, block, o.regeln, o.threads, z);
                if haplo {
                    z.hcsq += crate::haplo::anhaengen_mit(&ch.idx, Some((&ch.seq, o.regeln)), &mut v);
                }
                v
            }
            None => {
                z.ohne_referenz += block.len() as u64;
                block.iter().map(|l| ohne_csq(l)).collect()
            }
        };
        // In Stücken: die gleichzeitig entpackten gnomAD-Blöcke brauchen viel
        // Speicher (rund 10 MB je Block), 2.000 Zeilen berühren meist wenige.
        let mut zeilen = zeilen.into_iter().peekable();
        while zeilen.peek().is_some() {
            let stueck: Vec<String> = zeilen.by_ref().take(2000).collect();
            if crate::paket::vorladen_an() && (pk.is_some() || tb.is_some() || rs.is_some()) {
                let mut st: Vec<(&str, u32)> = Vec::new();
                for l in &stueck {
                    let t: Vec<&str> = l.splitn(6, '\t').collect();
                    let (Some(c), Some(Ok(pos)), Some(r), Some(alts)) = (t.first(), t.get(1).map(|p| p.parse::<u32>()), t.get(3), t.get(4)) else { continue };
                    for a in alts.split(',') {
                        st.push((c, crate::paket::minimal(pos, r.as_bytes(), a.as_bytes()).0));
                    }
                }
                if let Some(pk) = pk.as_mut() {
                    pk.vorladen(&st, o.threads)?;
                }
                if let Some(tb) = tb.as_mut() {
                    tb.vorladen(&st, o.threads)?;
                }
                if let Some(rs) = rs.as_mut() {
                    rs.vorladen(&st, o.threads)?;
                }
            }
            for l in stueck {
                let l = match pk.as_mut() {
                    Some(pk) => gnomad_anhaengen(pk, l, z)?,
                    None => l,
                };
                let l = match tb.as_mut() {
                    Some(tb) => clinvar_anhaengen(tb, l, z)?,
                    None => l,
                };
                let l = match rs.as_mut() {
                    Some(rs) => rsid_anhaengen(rs, l, z)?,
                    None => l,
                };
                spur_pruefen(&l);
                z.zeilen_aus += 1;
                w.write_line(l.as_bytes())?;
            }
        }
        block.clear();
        Ok(())
    };
    let mut buf = Vec::new();
    while rdr.read_line(&mut buf)? {
        let line = String::from_utf8_lossy(&buf).into_owned();
        z.zeilen += 1;
        let c = line.split('\t').next().unwrap_or("").to_string();
        if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
            flush(&cur, &mut block, &mut w, &mut z)?;
            cur = chrom_laden(&mut fa, &raw, &c, lauf.build)?;
        }
        // Ein Block endet nicht innerhalb eines Codons (HCSQ braucht beide Partner):
        // geleert wird erst vor einer Zeile, die mehr als 2 Basen hinter der letzten liegt.
        if block.len() >= BLOCK && (!haplo || crate::haplo::block_ende(&block, pos_von(&line))) {
            flush(&cur, &mut block, &mut w, &mut z)?;
        }
        block.push(line);
    }
    flush(&cur, &mut block, &mut w, &mut z)?;
    w.finish()?;
    schritt.ende(z.json());
    Ok(z)
}

/// Schalter `ANNO_PIPELINE=0`: Blöcke nacheinander wie bisher (CSQ auf allen
/// Threads, dann Pakete). Sonst arbeiten die Threads an ganzen Blöcken
/// gleichzeitig (CSQ, HCSQ und Pakete), während das Hauptprogramm liest und
/// ein eigener Thread in Eingabereihenfolge schreibt. Die Ausgabe ist gleich.
fn schalter_pipeline() -> bool {
    std::env::var("ANNO_PIPELINE").map(|v| v != "0").unwrap_or(true)
}

impl Zaehler {
    fn dazu(&mut self, o: &Zaehler) {
        self.zeilen += o.zeilen;
        self.allele += o.allele;
        self.uebersprungen += o.uebersprungen;
        self.ref_falsch += o.ref_falsch;
        self.unlesbar += o.unlesbar;
        self.eintraege += o.eintraege;
        self.gnomad_treffer += o.gnomad_treffer;
        self.clinvar_treffer += o.clinvar_treffer;
        self.rsid_treffer += o.rsid_treffer;
        self.hcsq += o.hcsq;
        self.sv += o.sv;
        self.zeilen_aus += o.zeilen_aus;
        self.ohne_referenz += o.ohne_referenz;
        for k in 0..4 {
            self.lift[k] += o.lift[k];
        }
    }
}

/// Zeiten je Schritt über alle Threads (ns), ausgegeben mit `ANNO_ZEIT=1`:
/// CSQ, HCSQ, gnomAD/ClinVar/rsID vorbereiten, Anhängen.
static ZEIT: [std::sync::atomic::AtomicU64; 6] = [const { std::sync::atomic::AtomicU64::new(0) }; 6];

fn zeit(k: usize, t: std::time::Instant) {
    ZEIT[k].fetch_add(t.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
}

/// Spur (`--trace`): eine geschriebene Zeile, deren Stelle (chr:pos) oder rsID
/// verfolgt wird, kommt mit den Spalten 1 bis 8 ins Protokoll (nie die Proben).
fn spur_pruefen(l: &str) {
    let spur = crate::protokoll::spur();
    if spur.is_empty() {
        return;
    }
    let t: Vec<&str> = l.splitn(9, '\t').collect();
    if t.len() < 8 {
        return;
    }
    let stelle = format!("{}:{}", t[0], t[1]);
    let rs: Vec<&str> = t[2].split(';').chain(t[7].split(';').filter_map(|f| f.strip_prefix("dbSNP="))).flat_map(|x| x.split(',')).collect();
    for s in spur {
        if *s == stelle || rs.iter().any(|r| r == s || s.strip_prefix("rs") == Some(*r)) {
            use crate::protokoll::J;
            let mut info: Vec<(&str, J)> = vec![("chrom", J::s(t[0])), ("pos", J::s(t[1])), ("id", J::s(t[2])), ("ref", J::s(t[3])), ("alt", J::s(t[4]))];
            for f in t[7].split(';') {
                let (k, v) = f.split_once('=').unwrap_or((f, ""));
                if k == "CSQ" || k == "HCSQ" || k == "dbSNP" || k.starts_with("gnomAD_") || k.starts_with("ClinVar_") {
                    info.push((k, J::s(v)));
                }
            }
            crate::protokoll::spur_ereignis(s, "output", J::o(info));
        }
    }
}

/// Lebenszeichen höchstens alle 10 s, Restzeit aus dem Anteil der Hauptchromosomen.
struct Fortschritt {
    gesamt: u64,
    fertig: u64,
    aktuell: u64,
    seit: f64,
    zuletzt: f64,
}

fn hauptchromosom(c: &str) -> bool {
    let k = c.strip_prefix("chr").unwrap_or(c);
    matches!(k, "X" | "Y" | "M" | "MT") || k.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n))
}

impl Fortschritt {
    fn neu(fa: &Fasta) -> Fortschritt {
        let mut gesamt = 0;
        for k in (1..=22).map(|n| n.to_string()).chain(["X", "Y", "M", "MT"].map(String::from)) {
            for c in [format!("chr{k}"), k.clone()] {
                gesamt += fa.len(&c).unwrap_or(0);
            }
        }
        let t = crate::protokoll::sek();
        Fortschritt { gesamt, fertig: 0, aktuell: 0, seit: t, zuletzt: t }
    }
    fn chromosom(&mut self, fa: &Fasta, c: &str) {
        self.fertig += self.aktuell;
        self.aktuell = if hauptchromosom(c) { fa.len(c).unwrap_or(0) } else { 0 };
    }
    fn melden(&mut self, line: &str, zeilen: u64) {
        let t = crate::protokoll::sek();
        if t - self.zuletzt < 10.0 || !crate::protokoll::aktiv() {
            return;
        }
        self.zuletzt = t;
        let pos = if self.aktuell > 0 { (pos_von(line).max(0) as u64).min(self.aktuell) } else { 0 };
        use crate::protokoll::J;
        let chrom = line.split('\t').next().unwrap_or("");
        crate::protokoll::fortschritt(
            "annotate",
            self.fertig + pos,
            self.gesamt.max(self.fertig + pos),
            self.seit,
            J::o(vec![("lines_read", J::U(zeilen)), ("at", J::s(format!("{chrom}:{}", pos_von(line))))]),
        );
    }
}

/// Ein Block vollständig: CSQ, HCSQ, dann gnomAD, ClinVar, rsIDs je Zeile.
#[allow(clippy::too_many_arguments)]
fn block_fertig(
    ch: Option<&Chrom>,
    block: &[String],
    o: &Optionen,
    lauf: &Lauf,
    haplo: bool,
    pk: Option<&crate::paket::Paket>,
    tb: Option<&crate::tabelle::Tabelle>,
    rs: Option<&crate::tabelle::Tabelle>,
) -> std::io::Result<(Vec<String>, Zaehler)> {
    let mut z = Zaehler::default();
    let t = std::time::Instant::now();
    let zeilen = match ch {
        Some(ch) => {
            let mut v = run_block(ch, block, o.regeln, 1, &mut z);
            zeit(0, t);
            let t = std::time::Instant::now();
            if haplo {
                z.hcsq += crate::haplo::anhaengen_mit(&ch.idx, Some((&ch.seq, o.regeln)), &mut v);
            }
            zeit(1, t);
            v
        }
        None => {
            z.ohne_referenz += block.len() as u64;
            block.iter().map(|l| ohne_csq(l)).collect()
        }
    };
    if pk.is_none() && tb.is_none() && rs.is_none() {
        return Ok((zeilen, z));
    }
    let schl = Schl::neu(lauf, ch);
    let (mut gs, mut cs, mut rss) = {
        let mut st_: Vec<(std::borrow::Cow<str>, u32)> = Vec::new();
        for l in &zeilen {
            let t: Vec<&str> = l.splitn(6, '\t').collect();
            let (Some(c), Some(Ok(pos)), Some(r), Some(alts)) = (t.first(), t.get(1).map(|p| p.parse::<u32>()), t.get(3), t.get(4)) else { continue };
            for a in alts.split(',') {
                if let Schl::Direkt = schl {
                    st_.push((std::borrow::Cow::Borrowed(c), crate::paket::minimal(pos, r.as_bytes(), a.as_bytes()).0));
                } else if let Some((c38, p, _, _)) = schl.schluessel(c, pos, r.to_ascii_uppercase().as_bytes(), a.to_ascii_uppercase().as_bytes(), None) {
                    st_.push((c38, p));
                }
            }
        }
        let st: Vec<(&str, u32)> = st_.iter().map(|(c, p)| (c.as_ref(), *p)).collect();
        let t = std::time::Instant::now();
        let g = pk.map(|p| p.sicht(&st)).transpose()?;
        zeit(2, t);
        let t = std::time::Instant::now();
        let c = tb.map(|t| t.sicht(&st)).transpose()?;
        zeit(3, t);
        let t = std::time::Instant::now();
        let r = rs.map(|t| t.sicht(&st)).transpose()?;
        zeit(4, t);
        (g, c, r)
    };
    let t = std::time::Instant::now();
    let mut out = Vec::with_capacity(zeilen.len());
    for l in zeilen {
        out.push(alle_anhaengen(schl, gs.as_mut(), cs.as_mut(), rss.as_mut(), l, &mut z)?);
    }
    zeit(5, t);
    Ok((out, z))
}

type Auftrag = (u64, Option<std::sync::Arc<Chrom>>, Vec<String>);
type Ergebnis = (u64, std::io::Result<(Vec<String>, Zaehler)>);

#[allow(clippy::too_many_arguments)]
fn pipeline(
    o: &Optionen,
    lauf: &Lauf,
    mut rdr: gc_io::vcf::Reader,
    mut w: gc_io::vcf::Writer,
    mut fa: Fasta,
    raw: HashMap<String, Vec<RawTxPub>>,
    haplo: bool,
    pk: Option<&crate::paket::Paket>,
    tb: Option<&crate::tabelle::Tabelle>,
    rs: Option<&crate::tabelle::Tabelle>,
) -> std::io::Result<Zaehler> {
    use std::sync::{mpsc, Arc, Mutex};
    const BLOCK: usize = 20_000;
    let n = o.threads.max(1);
    let (tx_in, rx_in) = mpsc::sync_channel::<Auftrag>(n * 2);
    let rx_in = Arc::new(Mutex::new(rx_in));
    let (tx_out, rx_out) = mpsc::sync_channel::<Ergebnis>(n * 2);
    std::thread::scope(|sc| -> std::io::Result<Zaehler> {
        for _ in 0..n {
            let (rx_in, tx_out) = (Arc::clone(&rx_in), tx_out.clone());
            sc.spawn(move || loop {
                let auftrag = rx_in.lock().unwrap().recv();
                let Ok((k, ch, block)) = auftrag else { break };
                if tx_out.send((k, block_fertig(ch.as_deref(), &block, o, lauf, haplo, pk, tb, rs))).is_err() {
                    break;
                }
            });
        }
        drop(tx_out);
        drop(rx_in);
        let schreiber = sc.spawn(move || -> std::io::Result<Zaehler> {
            let mut warte: std::collections::BTreeMap<u64, std::io::Result<(Vec<String>, Zaehler)>> = Default::default();
            let (mut naechster, mut z) = (0u64, Zaehler::default());
            for (k, r) in rx_out {
                warte.insert(k, r);
                while let Some(r) = warte.remove(&naechster) {
                    let (v, mut zz) = r?;
                    for l in v {
                        spur_pruefen(&l);
                        zz.zeilen_aus += 1;
                        w.write_line(l.as_bytes())?;
                    }
                    z.dazu(&zz);
                    naechster += 1;
                }
            }
            w.finish()?;
            Ok(z)
        });
        let mut z = Zaehler::default();
        let mut cur: Option<Arc<Chrom>> = None;
        let mut block: Vec<String> = Vec::new();
        let mut k = 0u64;
        let mut buf = Vec::new();
        let mut gesendet = true;
        let mut fs = Fortschritt::neu(&fa);
        let mut senden = |cur: &Option<Arc<Chrom>>, block: &mut Vec<String>| {
            if !block.is_empty() {
                gesendet &= tx_in.send((k, cur.clone(), std::mem::take(block))).is_ok();
                k += 1;
            }
        };
        while rdr.read_line(&mut buf)? {
            let line = String::from_utf8_lossy(&buf).into_owned();
            z.zeilen += 1;
            let c = line.split('\t').next().unwrap_or("").to_string();
            if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
                senden(&cur, &mut block);
                fs.chromosom(&fa, &c);
                cur = chrom_laden(&mut fa, &raw, &c, lauf.build)?.map(Arc::new);
            }
            // Blockgrenzen wie ohne Pipeline (HCSQ braucht beide Partner im Block).
            if block.len() >= BLOCK && (!haplo || crate::haplo::block_ende(&block, pos_von(&line))) {
                senden(&cur, &mut block);
                fs.melden(&line, z.zeilen);
            }
            block.push(line);
        }
        senden(&cur, &mut block);
        drop(senden);
        drop(tx_in);
        let zz = schreiber.join().unwrap()?;
        if !gesendet {
            return Err(std::io::Error::other("pipeline stopped"));
        }
        z.dazu(&zz);
        if std::env::var("ANNO_ZEIT").is_ok_and(|v| v == "1") {
            let s: Vec<String> = ["CSQ", "HCSQ", "gnomAD", "ClinVar", "rsID", "append"].iter().zip(&ZEIT).map(|(n, x)| format!("{n} {:.1} s", x.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9)).collect();
            eprintln!("anno-wgs: time per step (all threads): {}", s.join(", "));
        }
        Ok(z)
    })
}

fn run_text(o: &Optionen) -> std::io::Result<Zaehler> {
    if o.gnomad.is_some() || o.clinvar.is_some() || o.rsid.is_some() {
        return Err(std::io::Error::other(crate::txt!("--gnomad, --clinvar and --rsid need input and output with gc-io (ANNO_GCIO=0 is set)", "--gnomad, --clinvar und --rsid brauchen die Ein- und Ausgabe über gc-io (ANNO_GCIO=0 ist gesetzt)")));
    }
    let mut fa = Fasta::open(Path::new(&o.fasta))?;
    let b_fa = crate::build::pruefe(&o.fasta, fa.contigs())?;
    let mut build = b_fa.unwrap_or(crate::build::Build::GRCh38);
    // Alle Transkripte einmal lesen, je Chromosom erst bei Bedarf bauen.
    let mut raw: HashMap<String, Vec<RawTxPub>> = HashMap::new();
    for r in read_gtf(Path::new(&o.gtf), &[])? {
        raw.entry(r.chrom().to_string()).or_default().push(r);
    }
    let rdr = open_reader(&o.input)?;
    let mut w: Box<dyn Write> = if o.output == "-" {
        Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout()))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, File::create(&o.output)?))
    };
    let mut z = Zaehler::default();
    let mut cur: Option<Chrom> = None;
    let mut block: Vec<String> = Vec::new();
    const BLOCK: usize = 20_000;
    let flush = |cur: &Option<Chrom>, block: &mut Vec<String>, w: &mut Box<dyn Write>, z: &mut Zaehler| -> std::io::Result<()> {
        if block.is_empty() {
            return Ok(());
        }
        match cur {
            Some(ch) => {
                for l in run_block(ch, block, o.regeln, o.threads, z) {
                    w.write_all(l.as_bytes())?;
                    w.write_all(b"\n")?;
                }
            }
            None => {
                for l in block.iter() {
                    w.write_all(ohne_csq(l).as_bytes())?;
                    w.write_all(b"\n")?;
                }
            }
        }
        block.clear();
        Ok(())
    };
    for line in rdr.lines() {
        let line = line?;
        if line.starts_with("##") {
            if schalter_csq_ersetzen() && line.starts_with("##INFO=<ID=CSQ,") {
                continue;
            }
            if let Some(c) = crate::build::contig_zeile(&line) {
                let b_vcf = crate::build::pruefe(&o.input, [c])?;
                crate::build::gleich(&o.input, b_vcf, &o.fasta, b_fa)?;
                if let (None, Some(v)) = (b_fa, b_vcf) {
                    build = v;
                }
            }
            writeln!(w, "{line}")?;
            continue;
        }
        if line.starts_with('#') {
            writeln!(
                w,
                "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from anno-wgs {} (rules VEP {}). Format: {}\">",
                env!("CARGO_PKG_VERSION"),
                if o.regeln == Regeln::V105 { "105" } else { "116" },
                CSQ_FIELDS
            )?;
            writeln!(w, "{line}")?;
            continue;
        }
        z.zeilen += 1;
        let c = line.split('\t').next().unwrap_or("").to_string();
        if cur.as_ref().map(|x| x.name != c).unwrap_or(true) {
            flush(&cur, &mut block, &mut w, &mut z)?;
            cur = chrom_laden(&mut fa, &raw, &c, build)?;
        }
        block.push(line);
        if block.len() >= BLOCK {
            flush(&cur, &mut block, &mut w, &mut z)?;
        }
    }
    flush(&cur, &mut block, &mut w, &mut z)?;
    w.flush()?;
    Ok(z)
}

#[cfg(test)]
mod tests {
    use super::ohne_csq;

    #[test]
    fn altes_csq_faellt_weg() {
        assert_eq!(ohne_csq("chr1\t5\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;CSQ=x|y"), "chr1\t5\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL");
        assert_eq!(ohne_csq("chr1\t5\t.\tA\t*\t.\tPASS\tCSQ=x|y\tGT\t0/1"), "chr1\t5\t.\tA\t*\t.\tPASS\t.\tGT\t0/1");
        assert_eq!(ohne_csq("chr1\t5\t.\tA\tC\t.\tPASS\tDP=3"), "chr1\t5\t.\tA\tC\t.\tPASS\tDP=3");
    }
}
