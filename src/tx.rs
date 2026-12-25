//! Transkriptmodell: aus GENCODE/Ensembl-GTF gelesen, mit gespleißter Sequenz,
//! kodierender Sequenz und Protein, dazu die Abbildung Genom -> cDNA/CDS/Protein
//! nach dem Vorbild des Ensembl-TranscriptMappers (gleiche Lücken- und
//! Insertionsregeln, damit die Folgen wie in VEP berechnet werden).

use crate::seq::{revcomp, CodonTable};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct Tx {
    pub id: String,
    pub version: String,
    pub gene_id: String,
    pub gene_name: String,
    pub hgnc_id: String,
    pub biotype: String,
    pub chrom: String,
    pub strand: i8,
    pub start: i64,
    pub end: i64,
    /// Exons in Transkriptrichtung (Exon 1 zuerst), genomische Koordinaten.
    pub exons: Vec<(i64, i64)>,
    /// cDNA-Koordinate des 5'-Endes je Exon (Transkriptrichtung).
    pub exon_cdna: Vec<(i64, i64)>,
    /// Kodierende Region genomisch (inklusive Stoppcodon), wie Ensembl.
    pub coding: Option<(i64, i64)>,
    pub cdna_coding_start: Option<i64>,
    pub cdna_coding_end: Option<i64>,
    pub start_phase: i64,
    pub protein_id: String,
    pub canonical: bool,
    pub mane_select: bool,
    pub mane_plus_clinical: bool,
    pub basic: bool,
    pub tsl: String,
    pub ccds: String,
    pub cds_start_nf: bool,
    pub cds_end_nf: bool,
    /// GENCODE-Tag non_ATG_start: Ensembl führt dafür die SeqEdit initial_met (Met an Position 1).
    pub non_atg_start: bool,
    pub seleno: Vec<i64>,
    /// Biotyp miRNA: Abschnitte der reifen miRNA, genomisch.
    pub reif: Vec<(i64, i64)>,
    pub table: u8,
    pub spliced: Vec<u8>,
    pub translateable: Vec<u8>,
    pub peptide: Vec<u8>,
    /// Introns in Transkriptrichtung, genomisch (start <= end).
    pub introns: Vec<(i64, i64)>,
    pub has_frameshift_intron: bool,
    /// Zwischenspeicher für `exon_ord`: 0 = aufsteigend, 1 = absteigend,
    /// 2 = ungeordnet; zweiter Wert: Exons überlappen nicht (Enden steigen
    /// mit), dann darf `map_range` per Halbierung einsteigen.
    pub ord_art: std::sync::OnceLock<(u8, bool)>,
}

impl Tx {
    pub fn is_coding(&self) -> bool {
        self.cdna_coding_start.is_some()
    }

    pub fn is_empty(&self) -> bool {
        self.spliced.is_empty()
    }

    pub fn len(&self) -> i64 {
        self.spliced.len() as i64
    }

    pub fn id_v(&self) -> String {
        if self.version.is_empty() {
            self.id.clone()
        } else {
            format!("{}.{}", self.id, self.version)
        }
    }

    pub fn utr5(&self) -> Option<&[u8]> {
        let c = self.cdna_coding_start? as usize;
        if c <= 1 {
            None
        } else {
            Some(&self.spliced[..c - 1])
        }
    }

    pub fn utr3(&self) -> Option<&[u8]> {
        let c = self.cdna_coding_end? as usize;
        if c >= self.spliced.len() {
            None
        } else {
            Some(&self.spliced[c..])
        }
    }

    /// Wie `sorted_exons`, aber ohne Sortieren, wenn die Exons schon
    /// aufsteigend oder streng absteigend gespeichert sind (fast immer).
    /// chr21 callgrind: sorted_exons ~8 % der CSQ-Befehle.
    pub fn exon_ord(&self) -> ExOrd {
        let ex = &self.exons;
        if !schalter_exon_ord() {
            return ExOrd::V(self.sorted_exons());
        }
        if schalter_ord_merken() {
            return match self.ord_art().0 {
                0 => ExOrd::Auf(ex.len()),
                1 => ExOrd::Ab(ex.len()),
                _ => ExOrd::V(self.sorted_exons()),
            };
        }
        if ex.windows(2).all(|w| w[0].0 <= w[1].0) {
            ExOrd::Auf(ex.len())
        } else if ex.windows(2).all(|w| w[0].0 > w[1].0) {
            ExOrd::Ab(ex.len())
        } else {
            ExOrd::V(self.sorted_exons())
        }
    }

    fn ord_art(&self) -> (u8, bool) {
        *self.ord_art.get_or_init(|| {
            let ex = &self.exons;
            let art = if ex.windows(2).all(|w| w[0].0 <= w[1].0) {
                0
            } else if ex.windows(2).all(|w| w[0].0 > w[1].0) {
                1
            } else {
                2
            };
            let getrennt = match art {
                0 => ex.windows(2).all(|w| w[0].1 < w[1].0),
                1 => ex.windows(2).all(|w| w[1].1 < w[0].0),
                _ => false,
            };
            (art, getrennt)
        })
    }

    /// Exons genomisch aufsteigend sortiert, mit Index in Transkriptrichtung.
    pub fn sorted_exons(&self) -> Vec<usize> {
        let mut v: Vec<usize> = (0..self.exons.len()).collect();
        v.sort_by_key(|&i| self.exons[i].0);
        v
    }

    /// Genomische Position -> cDNA (nur exonisch).
    pub fn g2c(&self, g: i64) -> Option<i64> {
        for (i, &(s, e)) in self.exons.iter().enumerate() {
            if g >= s && g <= e {
                let c0 = self.exon_cdna[i].0;
                return Some(if self.strand > 0 { c0 + (g - s) } else { c0 + (e - g) });
            }
        }
        None
    }

    /// Abbildung Genom -> cDNA wie `Bio::EnsEMBL::Mapper::map_coordinates`,
    /// Ergebnis in cDNA-Reihenfolge.
    pub fn genomic2cdna(&self, start: i64, end: i64) -> Vec<Seg> {
        if start == end + 1 {
            return self.map_insert(start, end);
        }
        self.map_range(start, end)
    }

    fn map_range(&self, start0: i64, end: i64) -> Vec<Seg> {
        let mut res = Vec::new();
        let mut start = start0;
        let mut used = false;
        let mut last_end = 0;
        let ord = self.exon_ord();
        // Getrennte, geordnete Exons: per Halbierung zum ersten Exon, das
        // nicht vor start0 endet, und nach dem letzten überlappenden aufhören
        // (die übersprungenen Exons ändern nichts). chr21 callgrind:
        // genomic2cdna 8 % der CSQ-Befehle, meist Durchlaufen aller Exons.
        let schnell = schalter_ord_merken() && self.ord_art().1;
        let k0 = if schnell { partition_point_k(ord.len(), |k| self.exons[ord.get(k)].1 < start0) } else { 0 };
        for k in k0..ord.len() {
            let i = ord.get(k);
            let (s, e) = self.exons[i];
            if schnell && s > end {
                break;
            }
            if e < start0 || s > end {
                continue;
            }
            if start < s {
                res.push(Seg::Gap(start, s - 1));
                start = s;
            }
            let b = end.min(e);
            let (c1, c2) = if self.strand > 0 {
                let c0 = self.exon_cdna[i].0;
                (c0 + (start - s), c0 + (b - s))
            } else {
                let c0 = self.exon_cdna[i].0;
                (c0 + (e - b), c0 + (e - start))
            };
            res.push(Seg::Coord(c1, c2));
            used = true;
            last_end = e;
            start = e + 1;
        }
        if !used {
            res.push(Seg::Gap(start0, end));
        } else if last_end < end {
            res.push(Seg::Gap(last_end + 1, end));
        }
        if self.strand < 0 {
            res.reverse();
        }
        res
    }

    fn map_insert(&self, start: i64, end: i64) -> Vec<Seg> {
        // Ensembl tauscht und bildet die beiden flankierenden Basen ab.
        let coords = self.map_range(end, start);
        if coords.len() == 1 {
            return vec![match coords[0] {
                Seg::Coord(a, b) => Seg::Coord(b, a),
                Seg::Gap(a, b) => Seg::Gap(b, a),
            }];
        }
        if coords.len() != 2 {
            return coords;
        }
        // Bei Minusstrang sind die Teile schon umgedreht; Ensembl tauscht sie
        // zurück, sodass c1 der genomisch erste Teil ist.
        let (c1, c2) = if self.strand < 0 { (coords[1], coords[0]) } else { (coords[0], coords[1]) };
        let mut out = Vec::new();
        if let Seg::Coord(a, b) = c1 {
            // Koordinaten-Strang * Abfrage-Strang ist -1 genau beim Minusstrang.
            if self.strand < 0 {
                out.push(Seg::Coord(a, b - 1));
            } else {
                out.push(Seg::Coord(a + 1, b));
            }
        }
        if let Seg::Coord(a, b) = c2 {
            let m = if self.strand < 0 { Seg::Coord(a + 1, b) } else { Seg::Coord(a, b - 1) };
            if self.strand < 0 {
                out.insert(0, m);
            } else {
                out.push(m);
            }
        }
        out
    }

    /// Genom -> CDS wie `TranscriptMapper::genomic2cds`.
    pub fn genomic2cds(&self, start: i64, end: i64) -> Vec<Seg> {
        let (cs, ce) = match (self.cdna_coding_start, self.cdna_coding_end) {
            (Some(a), Some(b)) => (a, b),
            _ => return vec![Seg::Gap(start, end)],
        };
        let mut out = Vec::new();
        for seg in self.genomic2cdna(start, end) {
            match seg {
                Seg::Gap(..) => out.push(seg),
                Seg::Coord(s, e) => {
                    if e < cs || s > ce {
                        out.push(Seg::Gap(s, e));
                    } else {
                        let mut cds_s = s - cs + 1;
                        let mut cds_e = e - cs + 1;
                        if s < cs {
                            out.push(Seg::Gap(s, cs - 1));
                            cds_s = 1;
                        }
                        let mut end_gap = None;
                        if e > ce {
                            end_gap = Some(Seg::Gap(ce + 1, e));
                            cds_e = ce - cs + 1;
                        }
                        out.push(Seg::Coord(cds_s, cds_e));
                        if let Some(g) = end_gap {
                            out.push(g);
                        }
                    }
                }
            }
        }
        out
    }

    /// Genom -> Protein wie `TranscriptMapper::genomic2pep`.
    pub fn genomic2pep(&self, start: i64, end: i64) -> Vec<Seg> {
        let shift = if self.start_phase > 0 { self.start_phase } else { 0 };
        self.genomic2cds(start, end)
            .into_iter()
            .map(|s| match s {
                Seg::Coord(a, b) => Seg::Coord(perl_int_div(a + shift + 2, 3), perl_int_div(b + shift + 2, 3)),
                g => g,
            })
            .collect()
    }
}

/// Ganzzahl-Division wie Perl `int(x / 3)` (Richtung null).
pub fn perl_int_div(a: i64, b: i64) -> i64 {
    a / b
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Seg {
    Coord(i64, i64),
    Gap(i64, i64),
}

impl Seg {
    pub fn is_coord(&self) -> bool {
        matches!(self, Seg::Coord(..))
    }
}

/// Erstes/letztes Element einer Abbildung als (start, end) der Koordinate.
pub fn first_last(v: &[Seg]) -> (Option<i64>, Option<i64>) {
    let s = match v.first() {
        Some(Seg::Coord(a, _)) => Some(*a),
        _ => None,
    };
    let e = match v.last() {
        Some(Seg::Coord(_, b)) => Some(*b),
        _ => None,
    };
    (s, e)
}

#[derive(Default, Clone)]
struct RawTx {
    attrs: HashMap<String, String>,
    tags: Vec<String>,
    chrom: String,
    strand: i8,
    start: i64,
    end: i64,
    exons: Vec<(i64, i64, i64)>, // start, end, exon_number
    cds: Vec<(i64, i64, i64)>,   // start, end, frame
    stop: Vec<(i64, i64)>,
    sec: Vec<(i64, i64)>,
    protein_id: String,
    ccds: String,
}

fn parse_attrs(s: &str) -> (HashMap<String, String>, Vec<String>) {
    let mut m = HashMap::new();
    let mut tags = Vec::new();
    for part in s.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let (k, v) = match part.split_once(' ') {
            Some(x) => x,
            None => continue,
        };
        let v = v.trim().trim_matches('"').to_string();
        if k == "tag" {
            tags.push(v);
        } else {
            m.entry(k.to_string()).or_insert(v);
        }
    }
    (m, tags)
}

/// Erster Wert eines Attributs wie `parse_attrs` (ohne alle anzulegen).
fn attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    for part in s.split(';') {
        let part = part.trim();
        if let Some((k, v)) = part.split_once(' ') {
            if k == key && k != "tag" {
                return Some(v.trim().trim_matches('"'));
            }
        }
    }
    None
}

fn split_version(id: &str) -> (String, String) {
    match id.rsplit_once('.') {
        Some((a, b)) if b.chars().all(|c| c.is_ascii_digit()) => (a.to_string(), b.to_string()),
        _ => (id.to_string(), String::new()),
    }
}

/// GTF lesen (gz oder Text). `want` filtert Chromosomen (leer = alle).
/// Die Zeilen werden je Gruppe von Chromosomen gleichzeitig gelesen
/// (`ANNO_GTF_PARALLEL=0`: nacheinander wie bisher; gleiches Ergebnis).
pub fn read_gtf(path: &Path, want: &[String]) -> std::io::Result<Vec<RawTxPub>> {
    let mut f = File::open(path)?;
    // BGZF (z. B. das Paket-GTF) wird auf mehreren Threads entpackt.
    let mut kopf = [0u8; 14];
    let bgzf = {
        use std::io::{Read as _, Seek, SeekFrom};
        let n = f.read(&mut kopf)?;
        f.seek(SeekFrom::Start(0))?;
        n == 14 && kopf[..2] == [0x1f, 0x8b] && kopf[3] & 4 != 0 && &kopf[12..14] == b"BC"
    };
    let mut rdr: Box<dyn BufRead> = if bgzf {
        let t = std::thread::available_parallelism().map_or(4, |n| n.get()).clamp(1, 8);
        Box::new(gc_io::bgzf::MtReader::new(f, t))
    } else if path.extension().map(|e| e == "gz").unwrap_or(false) {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    };
    if std::env::var("ANNO_GTF_PARALLEL").is_ok_and(|v| v == "0") {
        let zeilen: Vec<String> = rdr.lines().collect::<std::io::Result<_>>()?;
        let (mut txs, order) = gtf_zeilen(zeilen.iter().map(|s| s.as_str()), want);
        return Ok(order.into_iter().filter_map(|id| txs.remove(&id).map(RawTxPub)).collect());
    }
    let mut text = String::new();
    rdr.read_to_string(&mut text)?;
    // In Stücke an Chromosomengrenzen teilen.
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).clamp(1, 16);
    let ziel = text.len() / (threads * 4) + 1;
    let mut stuecke: Vec<&str> = Vec::new();
    let (mut beginn, mut i) = (0usize, 0usize);
    let mut letztes: &str = "";
    while i < text.len() {
        let ende = text[i..].find('\n').map_or(text.len(), |k| i + k + 1);
        let chrom = text[i..ende].split('\t').next().unwrap_or("");
        if !text[i..].starts_with('#') && chrom != letztes {
            if i - beginn >= ziel {
                stuecke.push(&text[beginn..i]);
                beginn = i;
            }
            letztes = chrom;
        }
        i = ende;
    }
    stuecke.push(&text[beginn..]);
    let teile: Vec<(HashMap<String, RawTx>, Vec<String>)> = std::thread::scope(|sc| {
        let mut h = Vec::new();
        for k in 0..threads.min(stuecke.len()) {
            let stuecke = &stuecke;
            h.push(sc.spawn(move || stuecke.iter().skip(k).step_by(threads).map(|t| gtf_zeilen(t.lines(), want)).collect::<Vec<_>>()));
        }
        let mut je: Vec<Vec<_>> = h.into_iter().map(|x| x.join().unwrap()).collect();
        // Zurück in Dateireihenfolge.
        let mut out = Vec::with_capacity(stuecke.len());
        for q in 0..stuecke.len() {
            out.push(std::mem::take(&mut je[q % threads][q / threads]));
        }
        out
    });
    // Ein Transkript in zwei Stücken (gleiche ID auf zwei Chromosomen) wird
    // nacheinander zusammengeführt wie bisher: dann den alten Weg nehmen.
    let mut gesehen = std::collections::HashSet::new();
    if !teile.iter().all(|(_, o)| o.iter().all(|id| gesehen.insert(id.as_str()))) {
        let (mut txs, order) = gtf_zeilen(text.lines(), want);
        return Ok(order.into_iter().filter_map(|id| txs.remove(&id).map(RawTxPub)).collect());
    }
    let mut out = Vec::new();
    for (mut txs, order) in teile {
        out.extend(order.into_iter().filter_map(|id| txs.remove(&id).map(RawTxPub)));
    }
    Ok(out)
}

fn gtf_zeilen<'a>(zeilen: impl Iterator<Item = &'a str>, want: &[String]) -> (HashMap<String, RawTx>, Vec<String>) {
    let mut txs: HashMap<String, RawTx> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    for line in zeilen {
        if line.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = line.splitn(9, '\t').collect();
        if t.len() < 9 {
            continue;
        }
        if !want.is_empty() && !want.iter().any(|w| w == t[0]) {
            continue;
        }
        let feat = t[2];
        if !matches!(feat, "transcript" | "exon" | "CDS" | "stop_codon" | "Selenocysteine") {
            continue;
        }
        let tid = match attr(t[8], "transcript_id") {
            Some(x) => x,
            None => continue,
        };
        // Pseudoautosomale Kopien auf chrY (GENCODE "_PAR_Y") kennt der
        // Ensembl-Cache nicht.
        if tid.ends_with("_PAR_Y") {
            continue;
        }
        let s: i64 = t[3].parse().unwrap_or(0);
        let e: i64 = t[4].parse().unwrap_or(0);
        if !txs.contains_key(tid) {
            order.push(tid.to_string());
            txs.insert(tid.to_string(), RawTx::default());
        }
        let r = txs.get_mut(tid).unwrap();
        match feat {
            "transcript" => {
                let (attrs, tags) = parse_attrs(t[8]);
                r.attrs = attrs;
                r.tags = tags;
                r.chrom = t[0].to_string();
                r.strand = if t[6] == "-" { -1 } else { 1 };
                r.start = s;
                r.end = e;
            }
            "exon" => {
                let n: i64 = attr(t[8], "exon_number").and_then(|x| x.parse().ok()).unwrap_or(0);
                r.exons.push((s, e, n));
            }
            "CDS" => {
                let fr: i64 = t[7].parse().unwrap_or(0);
                r.cds.push((s, e, fr));
                if let Some(p) = attr(t[8], "protein_id") {
                    r.protein_id = p.to_string();
                }
                if let Some(c) = attr(t[8], "ccdsid") {
                    r.ccds = c.to_string();
                }
            }
            "stop_codon" => r.stop.push((s, e)),
            "Selenocysteine" => r.sec.push((s, e)),
            _ => {}
        }
    }
    (txs, order)
}

#[derive(Clone)]
pub struct RawTxPub(RawTx);

impl RawTxPub {
    pub fn chrom(&self) -> &str {
        &self.0.chrom
    }

    /// Transkript mit Sequenzen bauen. `chrom_seq` ist das ganze Chromosom.
    pub fn build(self, chrom_seq: &[u8]) -> Tx {
        let r = self.0;
        let (id, version) = split_version(r.attrs.get("transcript_id").map(|s| s.as_str()).unwrap_or(""));
        let (gene_id, _) = split_version(r.attrs.get("gene_id").map(|s| s.as_str()).unwrap_or(""));
        let mut exons: Vec<(i64, i64, i64)> = r.exons.clone();
        exons.sort_by_key(|x| x.2);
        let mut exons: Vec<(i64, i64)> = exons.into_iter().map(|(s, e, _)| (s, e)).collect();
        if exons.iter().all(|_| true) && exons.is_empty() {
            exons.push((r.start, r.end));
        }
        let strand = r.strand;
        // Falls exon_number fehlt: nach Strang sortieren.
        if exons.windows(2).any(|w| if strand > 0 { w[0].0 > w[1].0 } else { w[0].0 < w[1].0 }) {
            exons.sort_by_key(|x| if strand > 0 { x.0 } else { -x.0 });
        }
        let get = |s: i64, e: i64| -> Vec<u8> {
            let a = (s.max(1) - 1) as usize;
            let b = (e as usize).min(chrom_seq.len());
            if a >= b {
                return Vec::new();
            }
            chrom_seq[a..b].to_vec()
        };
        let mut spliced = Vec::new();
        let mut exon_cdna = Vec::new();
        for &(s, e) in &exons {
            let mut x = get(s, e);
            if strand < 0 {
                x = revcomp(&x);
            }
            let c0 = spliced.len() as i64 + 1;
            spliced.extend_from_slice(&x);
            exon_cdna.push((c0, spliced.len() as i64));
        }
        let mut introns = Vec::new();
        let mut has_fs = false;
        for w in exons.windows(2) {
            let (a, b) = if strand > 0 { (w[0].1 + 1, w[1].0 - 1) } else { (w[1].1 + 1, w[0].0 - 1) };
            if a <= b && (b - a).abs() <= 12 {
                has_fs = true;
            }
            introns.push((a, b));
        }
        let tags = &r.tags;
        let has = |t: &str| tags.iter().any(|x| x == t);
        let mut tx = Tx {
            id,
            version,
            gene_id,
            gene_name: r.attrs.get("gene_name").cloned().unwrap_or_default(),
            hgnc_id: r.attrs.get("hgnc_id").cloned().unwrap_or_default(),
            biotype: r.attrs.get("transcript_type").cloned().unwrap_or_default(),
            chrom: r.chrom.clone(),
            strand,
            start: r.start,
            end: r.end,
            exons,
            exon_cdna,
            coding: None,
            cdna_coding_start: None,
            cdna_coding_end: None,
            start_phase: -1,
            protein_id: r.protein_id.clone(),
            canonical: has("Ensembl_canonical"),
            mane_select: has("MANE_Select"),
            mane_plus_clinical: has("MANE_Plus_Clinical"),
            basic: has("basic"),
            tsl: r.attrs.get("transcript_support_level").cloned().unwrap_or_default(),
            ccds: r.ccds.clone(),
            cds_start_nf: has("cds_start_NF"),
            non_atg_start: has("non_ATG_start"),
            cds_end_nf: has("cds_end_NF"),
            seleno: Vec::new(),
            reif: Vec::new(),
            table: if r.chrom == "chrM" || r.chrom == "MT" { 2 } else { 1 },
            spliced,
            translateable: Vec::new(),
            peptide: Vec::new(),
            introns,
            has_frameshift_intron: has_fs,
            ord_art: Default::default(),
        };
        if tx.biotype == "miRNA" {
            tx.reif = crate::mirna::reife(&tx.chrom, chrom_seq.len(), strand, tx.start, tx.end);
        }
        if !r.cds.is_empty() {
            let mut lo = i64::MAX;
            let mut hi = i64::MIN;
            for &(s, e, _) in &r.cds {
                lo = lo.min(s);
                hi = hi.max(e);
            }
            for &(s, e) in &r.stop {
                lo = lo.min(s);
                hi = hi.max(e);
            }
            if r.stop.is_empty() && schalter_stopp_ergaenzen() {
                if let Some(g) = stopp_dahinter(&tx, if strand > 0 { (lo, hi) } else { (hi, lo) }, &r.cds) {
                    (lo, hi) = (lo.min(g), hi.max(g));
                }
            }
            tx.coding = Some((lo, hi));
            let (five, three) = if strand > 0 { (lo, hi) } else { (hi, lo) };
            tx.cdna_coding_start = tx.g2c(five);
            tx.cdna_coding_end = tx.g2c(three);
            // Phase des ersten kodierenden Abschnitts (GTF-Frame -> Ensembl-Phase).
            let first = if strand > 0 {
                r.cds.iter().min_by_key(|x| x.0)
            } else {
                r.cds.iter().max_by_key(|x| x.1)
            };
            if let Some(&(_, _, fr)) = first {
                if fr > 0 {
                    tx.start_phase = (3 - fr) % 3;
                }
            }
            if let (Some(cs), Some(ce)) = (tx.cdna_coding_start, tx.cdna_coding_end) {
                let mut t = Vec::new();
                if tx.start_phase > 0 {
                    t.extend(std::iter::repeat_n(b'N', tx.start_phase as usize));
                }
                t.extend_from_slice(&tx.spliced[(cs - 1) as usize..ce as usize]);
                tx.translateable = t;
            }
            for &(s, e) in &r.sec {
                let g = if strand > 0 { s } else { e };
                if let (Some(c), Some(cs)) = (tx.g2c(g), tx.cdna_coding_start) {
                    let pad = tx.start_phase.max(0);
                    tx.seleno.push((c - cs + pad) / 3 + 1);
                }
            }
            tx.peptide = ensembl_translate(&tx);
        }
        tx
    }
}

/// Schalter `ANNO_STOPP_ERGAENZEN=0`: Fehlt im GTF die Zeile `stop_codon`, endet das CDS vor dem Stopp.
fn schalter_stopp_ergaenzen() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_STOPP_ERGAENZEN").map(|v| v != "0").unwrap_or(true))
}

/// GENCODE zieht das Stoppcodon vom CDS ab, lässt aber bei einigen Transkripten mit `cds_end_NF` die
/// Zeile `stop_codon` weg (GENCODE 49: 12, etwa KCNIP2 und BMPR1B). Im Ensembl-Cache gehört das Codon
/// zum CDS. Letzte Base des Stopps am Genom, wenn im Raster direkt hinter dem CDS einer steht.
fn stopp_dahinter(tx: &Tx, (fuenf, drei): (i64, i64), cds: &[(i64, i64, i64)]) -> Option<i64> {
    let phase = cds.iter().find(|c| c.0 == fuenf || c.1 == fuenf)?.2;
    if (cds.iter().map(|c| c.1 - c.0 + 1).sum::<i64>() - phase) % 3 != 0 {
        return None;
    }
    let ende = tx.g2c(drei)?;
    let codon = tx.spliced.get(ende as usize..ende as usize + 3)?;
    let i = tx.exon_cdna.iter().position(|e| e.0 <= ende + 3 && ende + 3 <= e.1)?;
    let k = ende + 3 - tx.exon_cdna[i].0;
    CodonTable(tx.table).is_stop(codon).then(|| if tx.strand > 0 { tx.exons[i].0 + k } else { tx.exons[i].1 - k })
}

/// Protein wie `Bio::EnsEMBL::Transcript::translate`: unvollständiges Endcodon
/// abschneiden, Stopp am Ende entfernen, Startcodon als M, Selenocystein als U.
pub fn ensembl_translate(tx: &Tx) -> Vec<u8> {
    let table = CodonTable(tx.table);
    let mut m = tx.translateable.clone();
    let delta = m.len() % 3;
    m.truncate(m.len() - delta);
    if m.is_empty() {
        return Vec::new();
    }
    let mut p = table.translate(&m);
    let last = &m[m.len() - 3..];
    if table.is_stop(last) {
        p.pop();
    }
    // Alternativer Startcodon wird zu Met, aber nicht bei cds_start_NF: dort
    // steht im VEP-Cache die echte Aminosäure (Prüfsatz chr22, 14 Transkripte
    // mit CTG/TTG an Codon 1: alle NF zeigen L, alle non_ATG_start zeigen M).
    let nf_echt = tx.cds_start_nf && crate::csq::schalter_seqedits();
    if !p.is_empty() && p[0] != b'M' && table.is_start(&m[..3]) && !nf_echt {
        p[0] = b'M';
    }
    if tx.non_atg_start && !p.is_empty() && crate::csq::schalter_seqedits() {
        p[0] = b'M';
    }
    for &pos in &tx.seleno {
        let i = (pos - 1) as usize;
        if i < p.len() {
            p[i] = b'U';
        }
    }
    p
}

/// Exon-Reihenfolge genomisch aufsteigend (siehe `Tx::exon_ord`).
pub enum ExOrd {
    Auf(usize),
    Ab(usize),
    V(Vec<usize>),
}

impl ExOrd {
    #[inline]
    pub fn len(&self) -> usize {
        match self {
            ExOrd::Auf(n) | ExOrd::Ab(n) => *n,
            ExOrd::V(v) => v.len(),
        }
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    #[inline]
    pub fn get(&self, k: usize) -> usize {
        match self {
            ExOrd::Auf(_) => k,
            ExOrd::Ab(n) => n - 1 - k,
            ExOrd::V(v) => v[k],
        }
    }
}

/// Erstes k in 0..n mit !p(k) (p monoton: erst wahr, dann falsch).
fn partition_point_k(n: usize, p: impl Fn(usize) -> bool) -> usize {
    let (mut lo, mut hi) = (0, n);
    while lo < hi {
        let m = (lo + hi) / 2;
        if p(m) {
            lo = m + 1;
        } else {
            hi = m;
        }
    }
    lo
}

/// Schalter ANNO_ORD_MERKEN=0: Exon-Reihenfolge je Aufruf neu prüfen und in
/// `map_range` alle Exons durchlaufen (wie vorher).
pub(crate) fn schalter_ord_merken() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_ORD_MERKEN").map(|v| v != "0").unwrap_or(true))
}

/// Schalter ANNO_CDNA_ZAHL=0: Exons wieder je Aufruf sortieren (und
/// cDNA-Position über Zwischentext, src/hgvs.rs).
pub(crate) fn schalter_exon_ord() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_CDNA_ZAHL").map(|v| v != "0").unwrap_or(true))
}
