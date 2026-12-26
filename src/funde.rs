//! Funde einer annotierten VCF für den Berichtsteil: ClinVar pathogen/wahrscheinlich
//! pathogen, seltene Varianten mit hoher Wirkung, ACMG-SF-Gene, Zählungen je Folge und
//! Häufigkeit. Liest nur die fertige Ausgabe von `annotate` (CSQ, HCSQ, gnomAD_*,
//! ClinVar_*, dbSNP) und den Genotyp einer Probe; rechnet keine Annotation neu.

use crate::csq::rank;
use std::collections::BTreeMap;
use std::io::{self, Write};

/// Grenze für "selten": höchste gnomAD-Häufigkeit über alle Proben und in den fünf
/// großen Herkunftsgruppen unter 1 %.
pub const SELTEN: f64 = 0.01;
/// Ein Genotyp gilt als gut belegt ab dieser Tiefe, Genotypqualität und (heterozygot)
/// diesem Anteil der Variante an den Reads.
pub const MIN_DP: u32 = 10;
pub const MIN_GQ: f64 = 20.0;
pub const MIN_ANTEIL: f64 = 0.2;

/// Wann ein Fund in einem Gen der ACMG-SF-Liste zählt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Regel {
    /// eine Kopie genügt
    Eine,
    /// rezessiv: zwei Varianten oder homozygot
    Zwei,
    /// HFE: nur p.Cys282Tyr homozygot
    HfeC282y,
    /// TTN: nur verkürzende Varianten
    Verkuerzend,
    /// APOB, PCSK9: gelistet für familiäre Hypercholesterinämie, die nicht aus
    /// verkürzenden Varianten folgt
    NichtVerkuerzend,
    /// ABCD1: hemizygot, homozygot oder zwei Varianten
    XZwei,
}

/// ACMG SF v3.3 (2025), 84 Gene, doi:10.1016/j.gim.2025.101454, Tabelle 1.
pub const ACMG: &[(&str, Regel)] = {
    use Regel::*;
    &[
        ("ABCD1", XZwei), ("ACTA2", Eine), ("ACTC1", Eine), ("ACVRL1", Eine), ("APC", Eine), ("APOB", NichtVerkuerzend), ("ATP7B", Zwei), ("BAG3", Eine),
        ("BMPR1A", Eine), ("BRCA1", Eine), ("BRCA2", Eine), ("BTD", Zwei), ("CACNA1S", Eine), ("CALM1", Eine), ("CALM2", Eine), ("CALM3", Eine),
        ("CASQ2", Zwei), ("COL3A1", Eine), ("CYP27A1", Zwei), ("DES", Eine), ("DSC2", Eine), ("DSG2", Eine), ("DSP", Eine), ("ENG", Eine),
        ("FBN1", Eine), ("FLNC", Eine), ("GAA", Zwei), ("GLA", Eine), ("HFE", HfeC282y), ("HNF1A", Eine), ("KCNH2", Eine), ("KCNQ1", Eine),
        ("LDLR", Eine), ("LMNA", Eine), ("MAX", Eine), ("MEN1", Eine), ("MLH1", Eine), ("MSH2", Eine), ("MSH6", Eine), ("MUTYH", Zwei),
        ("MYBPC3", Eine), ("MYH11", Eine), ("MYH7", Eine), ("MYL2", Eine), ("MYL3", Eine), ("NF2", Eine), ("OTC", Eine), ("PALB2", Eine),
        ("PCSK9", NichtVerkuerzend), ("PKP2", Eine), ("PLN", Eine), ("PMS2", Eine), ("PRKAG2", Eine), ("PTEN", Eine), ("RB1", Eine), ("RBM20", Eine),
        ("RET", Eine), ("RPE65", Zwei), ("RYR1", Eine), ("RYR2", Eine), ("SCN5A", Eine), ("SDHAF2", Eine), ("SDHB", Eine), ("SDHC", Eine),
        ("SDHD", Eine), ("SMAD3", Eine), ("SMAD4", Eine), ("STK11", Eine), ("TGFBR1", Eine), ("TGFBR2", Eine), ("TMEM127", Eine), ("TMEM43", Eine),
        ("TNNC1", Eine), ("TNNI3", Eine), ("TNNT2", Eine), ("TP53", Eine), ("TPM1", Eine), ("TRDN", Zwei), ("TSC1", Eine), ("TSC2", Eine),
        ("TTN", Verkuerzend), ("TTR", Eine), ("VHL", Eine), ("WT1", Eine),
    ]
};

/// Ergebnis der ACMG-Regel für einen Fund.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Acmg {
    /// Gen nicht auf der Liste oder Variante nicht von der Regel erfasst
    Nein,
    /// Regel erfüllt
    Ja,
    /// zwei verschiedene Varianten im selben Gen, Phase unbekannt
    ZweiPhase,
    /// eine Kopie in einem rezessiven Gen: Anlageträger
    Traeger,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kopien {
    Het,
    Hom,
    Hemi,
    /// kein Genotyp in der VCF
    Unbekannt,
}

#[derive(Clone, Debug)]
pub struct Fund {
    pub chrom: String,
    pub pos: u64,
    pub r#ref: String,
    pub alt: String,
    pub rsid: String,
    pub gen: String,
    pub transkript: String,
    pub hgvsc: String,
    pub hgvsp: String,
    pub hgvsg: String,
    pub folge: String,
    pub impact: String,
    pub gt: String,
    pub kopien: Kopien,
    pub dp: Option<u32>,
    pub ad: Option<u32>,
    /// Reads aller Allele (Summe von AD); DP zählt je nach Programm auch andere
    pub ad_summe: Option<u32>,
    pub gq: Option<f64>,
    pub filter: String,
    /// der Caller führt den Aufruf als unsicher (INFO/UNSURE von call-wgs), mit Gründen (DOUBT)
    pub unsicher: bool,
    pub zweifel: String,
    pub af: Option<f64>,
    pub af_max: Option<f64>,
    pub nhom: Option<u32>,
    pub clinvar_id: String,
    pub clnsig: String,
    pub revstat: String,
    pub sterne: u8,
    pub krankheit: String,
    /// ClinVar pathogen oder wahrscheinlich pathogen (ein Eintrag genügt)
    pub plp: bool,
    /// selten und hohe Wirkung auf einem maßgeblichen proteinkodierenden Transkript
    pub hoch: bool,
    /// selten, ohne verändertes Protein, aber in gleichwertiger Lage an einer Spleißstelle (FLAGS `splice_shifted`)
    pub spleiss: bool,
    pub acmg: Acmg,
    /// gemeinsame Folge mit anderen Varianten auf demselben Haplotyp (HCSQ)
    pub gemeinsam: String,
}

impl Fund {
    /// Mindestens 5 % in einer Gruppe: spricht für sich gegen eine seltene Krankheit
    /// als Folge (Kriterium BA1 der ACMG/AMP-Regeln).
    pub fn haeufig(&self) -> bool {
        self.af_max.is_some_and(|x| x >= 0.05)
    }

    /// Weder nach den eigenen Grenzen noch nach dem Caller zweifelhaft.
    pub fn sicher(&self) -> bool {
        self.belegt() && !self.unsicher
    }

    /// Genotyp gut belegt: FILTER bestanden, Tiefe, Qualität und Anteil über den Grenzen.
    /// Fehlt eine Angabe in der VCF, gilt er nicht als belegt.
    pub fn belegt(&self) -> bool {
        let anteil = match (self.ad, self.ad_summe.or(self.dp)) {
            (Some(a), Some(d)) if d > 0 => a as f64 / d as f64,
            _ => 1.0,
        };
        self.kopien != Kopien::Unbekannt
            && matches!(self.filter.as_str(), "PASS" | ".")
            && self.dp.is_some_and(|d| d >= MIN_DP)
            && self.gq.is_some_and(|q| q >= MIN_GQ)
            && anteil >= MIN_ANTEIL
    }
}

/// Zählungen über alle Varianten der Probe.
#[derive(Default, Clone, Debug)]
pub struct Zahlen {
    pub zeilen: u64,
    /// Allele, die die Probe trägt
    pub allele: u64,
    pub snv: u64,
    pub ti: u64,
    pub tv: u64,
    pub het: u64,
    pub hom: u64,
    /// getragene Allele ohne Auswertung (symbolische ohne Häufigkeit, `*`, Contig ohne Transkripte)
    pub ohne_csq: u64,
    pub ohne_gnomad: u64,
    pub konflikt: u64,
    pub vus: u64,
    /// schwerste Folge je Allel über alle Transkripte
    pub folgen: BTreeMap<String, u64>,
    /// proteinverändernde Allele (maßgebliches Transkript) nach gnomAD-Häufigkeit:
    /// nicht in gnomAD, < 0,01 %, < 0,1 %, < 1 %, < 5 %, ab 5 %
    pub haeufigkeit: [u64; 6],
    /// Einträge in HCSQ für diese Probe
    pub gemeinsam: u64,
}

impl Zahlen {
    fn dazu(&mut self, o: &Zahlen) {
        self.zeilen += o.zeilen;
        self.allele += o.allele;
        self.snv += o.snv;
        self.ti += o.ti;
        self.tv += o.tv;
        self.het += o.het;
        self.hom += o.hom;
        self.ohne_csq += o.ohne_csq;
        self.ohne_gnomad += o.ohne_gnomad;
        self.konflikt += o.konflikt;
        self.vus += o.vus;
        self.gemeinsam += o.gemeinsam;
        for (k, n) in &o.folgen {
            *self.folgen.entry(k.clone()).or_default() += n;
        }
        for (a, b) in self.haeufigkeit.iter_mut().zip(o.haeufigkeit) {
            *a += b;
        }
    }
}

/// Spalten der Ausgabe-VCF, aus ihrem Kopf.
#[derive(Clone, Debug, Default)]
pub struct Kopf {
    csq: Vec<String>,
    /// Spalte der Probe (ab 9) und Name
    probe: Option<(usize, String)>,
    pub gnomad: bool,
    pub clinvar: bool,
    pub build37: bool,
    /// Der Caller kennzeichnet unsichere Aufrufe mit INFO/UNSURE
    pub unsure: bool,
}

/// Schalter ANNO_UNSICHER=0: INFO/UNSURE des Callers nicht auswerten.
fn schalter_unsicher() -> bool {
    std::env::var("ANNO_UNSICHER").map(|v| v != "0").unwrap_or(true)
}

impl Kopf {
    pub fn lesen(text: &str, probe: Option<&str>) -> Result<Kopf, String> {
        let csq = text
            .lines()
            .find(|l| l.starts_with("##INFO=<ID=CSQ,"))
            .and_then(|l| l.split("Format: ").nth(1))
            .map(|f| f.trim_end_matches(['"', '>']).split('|').map(|s| s.trim().to_string()).collect::<Vec<_>>())
            .unwrap_or_default();
        for f in ["Consequence", "IMPACT", "SYMBOL", "Feature", "BIOTYPE", "ALLELE_NUM", "HGVSc", "HGVSp", "HGVSg", "CANONICAL", "MANE_SELECT", "MANE_PLUS_CLINICAL", "DISTANCE", "Gene"] {
            if !csq.iter().any(|x| x == f) {
                return Err(format!("INFO/CSQ ohne Feld {f}: keine Ausgabe von anno-wgs annotate"));
            }
        }
        let spalten: Vec<&str> = text.lines().rfind(|l| l.starts_with("#CHROM")).unwrap_or("").split('\t').skip(9).collect();
        let probe = match probe {
            Some(n) => Some((9 + spalten.iter().position(|x| *x == n).ok_or_else(|| format!("Probe {n} fehlt in der VCF (vorhanden: {})", spalten.join(", ")))?, n.to_string())),
            None => spalten.first().map(|n| (9, n.to_string())),
        };
        let hat = |id: &str| text.contains(&format!("##INFO=<ID={id},"));
        let build37 = text.lines().any(|l| l.starts_with("##contig=<") && ["ID=1,", "ID=chr1,"].iter().any(|x| l.contains(x)) && l.contains("length=249250621"));
        Ok(Kopf { csq, probe, gnomad: hat("gnomAD_AF"), clinvar: hat("ClinVar_CLNSIG"), build37, unsure: hat("UNSURE") && schalter_unsicher() })
    }
    pub fn probe(&self) -> Option<&str> {
        self.probe.as_ref().map(|p| p.1.as_str())
    }
    fn feld(&self, n: &str) -> usize {
        self.csq.iter().position(|x| x == n).unwrap_or(usize::MAX)
    }
}

/// Je Eintrag (mit `&` verbunden) die Klassen; `/`, `|`, `;` trennen mehrere.
fn klassen(eintrag: &str) -> impl Iterator<Item = &str> {
    eintrag.split(['/', '|', ';'])
}

/// "Pathogenic", "Likely_pathogenic", auch mit ",_low_penetrance"; nicht
/// "Conflicting_classifications_of_pathogenicity".
pub fn ist_plp(eintrag: &str) -> bool {
    klassen(eintrag).any(|k| k.starts_with("Pathogenic") || k.starts_with("Likely_pathogenic"))
}

/// Sterne der ClinVar-Prüfstufe.
pub fn sterne(rev: &str) -> u8 {
    match rev.replace("%2C", ",").as_str() {
        "practice_guideline" => 4,
        "reviewed_by_expert_panel" => 3,
        "criteria_provided,_multiple_submitters,_no_conflicts" => 2,
        "criteria_provided,_single_submitter" | "criteria_provided,_conflicting_classifications" | "criteria_provided,_conflicting_interpretations" => 1,
        _ => 0,
    }
}

/// Ein CSQ-Eintrag, soweit für die Auswahl nötig.
struct Eintrag<'a> {
    f: Vec<&'a str>,
    rang: u32,
    /// 0 MANE Select, 1 MANE Plus Clinical, 2 kanonisch, 3 sonst
    klasse: u8,
    massgeblich: bool,
}

struct Spalten {
    folge: usize,
    impact: usize,
    symbol: usize,
    gen: usize,
    feature: usize,
    biotyp: usize,
    nummer: usize,
    hgvsc: usize,
    hgvsp: usize,
    hgvsg: usize,
    kanonisch: usize,
    mane: usize,
    mane_plus: usize,
    abstand: usize,
    flags: usize,
}

fn rang(folge: &str) -> u32 {
    folge.split('&').map(rank).min().unwrap_or(99)
}

/// Einträge eines Allels. Maßgeblich ist MANE oder das kanonische Transkript; hat ein
/// Gen keines davon (GENCODE v19), jedes proteinkodierende.
fn eintraege<'a>(csq: &'a str, nr: &str, s: &Spalten) -> Vec<Eintrag<'a>> {
    let mut v: Vec<Eintrag> = csq
        .split(',')
        .map(|e| e.split('|').collect::<Vec<_>>())
        .filter(|f| f.get(s.nummer) == Some(&nr))
        .map(|f| {
            let an = |i: usize| f.get(i).copied().unwrap_or("");
            let klasse = if !an(s.mane).is_empty() { 0 } else if !an(s.mane_plus).is_empty() { 1 } else if an(s.kanonisch) == "YES" { 2 } else { 3 };
            Eintrag { rang: rang(an(s.folge)), klasse, massgeblich: klasse < 3, f }
        })
        .collect();
    let mit: Vec<String> = v.iter().filter(|e| e.massgeblich).map(|e| e.f[s.gen].to_string()).collect();
    for e in &mut v {
        if !e.massgeblich && e.f[s.biotyp] == "protein_coding" && !mit.iter().any(|g| g == e.f[s.gen]) {
            e.massgeblich = true;
        }
    }
    v
}

/// Wie gut ein Eintrag die Variante erklärt. Vor der Klasse des Transkripts zählt das
/// Gen: eine Variante im Promotor von HBB gehört zu HBB, nicht zum unbenannten lncRNA,
/// in dessen Intron sie auch liegt. An 306.115 ClinVar-Einträgen sank die Zahl der
/// Fälle mit anderem Gen als GENEINFO damit von 164 auf 82.
fn stufe(e: &Eintrag, s: &Spalten) -> u8 {
    let protein = e.f[s.biotyp] == "protein_coding" || e.f[s.biotyp] == "nonsense_mediated_decay";
    let symbol = e.f[s.symbol];
    let benannt = !symbol.is_empty() && !symbol.starts_with("ENSG") && !symbol.starts_with("LINC") && !symbol.ends_with("-DT") && !symbol.contains("-AS");
    match (protein, e.rang) {
        (true, 0..=26) => 0,
        (false, 0..=27) if benannt => 1,
        (true, 27..=31) if benannt => 2,
        (_, 32..=33) if benannt => 3,
        (_, 0..=31) => 4,
        _ => 5,
    }
}

/// Der Eintrag, mit dem eine Variante gezeigt wird: maßgebliche Transkripte zuerst, unter
/// ihnen nach [`stufe`], neben Genen das nächste, dann MANE vor kanonisch, dann die
/// schwerere Folge.
fn bester<'a, 'b>(v: &'b [Eintrag<'a>], s: &Spalten, nur: impl Fn(&Eintrag) -> bool) -> Option<&'b Eintrag<'a>> {
    v.iter().filter(|e| nur(e)).min_by_key(|e| (!e.massgeblich, stufe(e, s), e.f[s.abstand].parse::<u32>().unwrap_or(0), e.klasse, e.rang))
}

struct Leser<'k> {
    k: &'k Kopf,
    s: Spalten,
}

fn ohne_praefix(h: &str) -> String {
    h.split_once(':').map_or(h, |x| x.1).replace("%3D", "=")
}

impl Leser<'_> {
    fn neu(k: &Kopf) -> Leser<'_> {
        let s = Spalten {
            folge: k.feld("Consequence"),
            impact: k.feld("IMPACT"),
            symbol: k.feld("SYMBOL"),
            gen: k.feld("Gene"),
            feature: k.feld("Feature"),
            biotyp: k.feld("BIOTYPE"),
            nummer: k.feld("ALLELE_NUM"),
            hgvsc: k.feld("HGVSc"),
            hgvsp: k.feld("HGVSp"),
            hgvsg: k.feld("HGVSg"),
            kanonisch: k.feld("CANONICAL"),
            mane: k.feld("MANE_SELECT"),
            mane_plus: k.feld("MANE_PLUS_CLINICAL"),
            abstand: k.feld("DISTANCE"),
            flags: k.feld("FLAGS"),
        };
        Leser { k, s }
    }

    fn zeile(&self, l: &str, z: &mut Zahlen, aus: &mut Vec<Fund>) {
        let t: Vec<&str> = l.split('\t').collect();
        if t.len() < 8 {
            return;
        }
        z.zeilen += 1;
        let alts: Vec<&str> = t[4].split(',').collect();
        // Genotyp der Probe: Kopien je Allel
        let (mut gt, mut dp, mut gq, mut ad) = ("", None, None, vec![]);
        if let Some((i, _)) = &self.k.probe {
            let werte: Vec<&str> = t.get(*i).copied().unwrap_or("").split(':').collect();
            for (k, w) in t.get(8).copied().unwrap_or("").split(':').zip(&werte) {
                match k {
                    "GT" => gt = w,
                    "DP" => dp = w.parse().ok(),
                    "GQ" => gq = w.parse().ok(),
                    "AD" => ad = w.split(',').map(|x| x.parse::<u32>().ok()).collect(),
                    _ => {}
                }
            }
        }
        let ad_summe = (!ad.is_empty() && ad.iter().all(Option::is_some)).then(|| ad.iter().flatten().sum::<u32>());
        dp = dp.or(ad_summe);
        let ga: Vec<&str> = if gt.is_empty() { vec![] } else { gt.split(['/', '|']).collect() };
        if self.k.probe.is_some() && !ga.iter().any(|a| !matches!(*a, "0" | "." | "")) {
            return;
        }
        let (mut csq, mut hcsq, mut rs) = ("", "", "");
        let mut g = [""; 8]; // AF, nhomalt, afr, amr, eas, nfe, sas
        let mut c = [""; 4]; // ID, CLNSIG, CLNREVSTAT, CLNDN
        let (mut unsicher, mut zweifel) = (false, "");
        for f in t[7].split(';') {
            let Some((k, v)) = f.split_once('=') else {
                unsicher |= f == "UNSURE" && self.k.unsure;
                continue;
            };
            match k {
                "CSQ" => csq = v,
                "HCSQ" => hcsq = v,
                "DOUBT" => zweifel = v,
                "dbSNP" => rs = v,
                "gnomAD_AF" => g[0] = v,
                "gnomAD_nhomalt" => g[1] = v,
                "gnomAD_AF_afr" => g[2] = v,
                "gnomAD_AF_amr" => g[3] = v,
                "gnomAD_AF_eas" => g[4] = v,
                "gnomAD_AF_nfe" => g[5] = v,
                "gnomAD_AF_sas" => g[6] = v,
                "ClinVar_ID" => c[0] = v,
                "ClinVar_CLNSIG" => c[1] = v,
                "ClinVar_CLNREVSTAT" => c[2] = v,
                "ClinVar_CLNDN" => c[3] = v,
                _ => {}
            }
        }
        // HCSQ: Feature|Sample|Haplotype|Positions|Codons|Amino_acids|Consequence|HGVSp
        // Sample zählt die Probenspalten ab 1, ist also nicht der Name der Probe.
        let nr_probe = self.k.probe.as_ref().map(|(i, _)| (i - 8).to_string());
        let gemeinsam: Vec<Vec<&str>> = hcsq.split(',').filter(|e| !e.is_empty()).map(|e| e.split('|').collect::<Vec<_>>()).filter(|e| e.len() >= 8 && nr_probe.as_deref().is_none_or(|p| e[1] == p)).collect();
        z.gemeinsam += gemeinsam.len() as u64;
        for (j, alt) in alts.iter().enumerate() {
            let nr = (j + 1).to_string();
            let n = ga.iter().filter(|a| **a == nr).count();
            if self.k.probe.is_some() && n == 0 {
                continue;
            }
            let kopien = match (self.k.probe.is_some(), n, ga.len()) {
                (false, ..) => Kopien::Unbekannt,
                (_, _, 1) => Kopien::Hemi,
                (_, n, m) if n == m => Kopien::Hom,
                _ => Kopien::Het,
            };
            z.allele += 1;
            match kopien {
                Kopien::Het => z.het += 1,
                Kopien::Hom => z.hom += 1,
                _ => {}
            }
            if t[3].len() == 1 && alt.len() == 1 && alt.bytes().all(|b| b.is_ascii_alphabetic()) {
                z.snv += 1;
                if matches!((t[3], *alt), ("A", "G") | ("G", "A") | ("C", "T") | ("T", "C")) {
                    z.ti += 1;
                } else {
                    z.tv += 1;
                }
            }
            let an = |x: &'_ str| -> String { x.split(',').nth(j).filter(|v| *v != ".").unwrap_or("").to_string() };
            let zahl = |x: &str| an(x).parse::<f64>().ok();
            let af = zahl(g[0]);
            let af_max = g[2..7].iter().filter_map(|x| zahl(x)).chain(af).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
            if self.k.gnomad && af.is_none() {
                z.ohne_gnomad += 1;
            }
            // schwerste Folge über alle Transkripte; Vorprüfung ohne die Einträge zu zerlegen
            let mut schwer: Option<(&str, u32)> = None;
            for e in csq.split(',') {
                let mut f = e.split('|');
                let Some(folge) = f.nth(self.s.folge) else { continue };
                if alts.len() > 1 && e.split('|').nth(self.s.nummer) != Some(nr.as_str()) {
                    continue;
                }
                for x in folge.split('&') {
                    let r = rank(x);
                    if schwer.is_none_or(|s| r < s.1) {
                        schwer = Some((x, r));
                    }
                }
            }
            // Zu Strukturvarianten fehlen Häufigkeiten: Ob eine selten ist, lässt sich hier nicht sagen.
            let symbolisch = alt.contains(['<', '[', ']']);
            let Some((folge, r)) = schwer.filter(|_| !csq.is_empty() && !symbolisch) else {
                z.ohne_csq += 1;
                continue;
            };
            match z.folgen.get_mut(folge) {
                Some(n) => *n += 1,
                None => {
                    z.folgen.insert(folge.to_string(), 1);
                }
            }
            let sig = an(c[1]);
            // proteinverändernd (Rang bis protein_altering_variant), in ClinVar oder an einer Spleißstelle verschiebbar
            if r > 14 && sig.is_empty() && !csq.contains(crate::annotate::SPLEISS_LAGE) {
                continue;
            }
            let v = eintraege(csq, &nr, &self.s);
            let impact = |e: &Eintrag, i: &[&str]| i.contains(&e.f[self.s.impact]);
            let kodierend = |e: &Eintrag| e.massgeblich && e.f[self.s.biotyp] == "protein_coding";
            // Gibt es für jede Kopie eine gemeinsame Folge mit anderen Varianten (HCSQ), zählt
            // deren Wirkung: zwei Rasterverschiebungen, die einander aufheben, sind nicht schwer.
            let schwer_wirkend = |e: &Eintrag| {
                let g: Vec<bool> = gemeinsam.iter().filter(|x| x[0] == e.f[self.s.feature]).map(|x| x[6].split('&').any(|f| crate::annotate::impact(f) == "HIGH")).collect();
                g.contains(&true) || (impact(e, &["HIGH"]) && (g.is_empty() || g.len() < n))
            };
            let hoch = bester(&v, &self.s, |e| kodierend(e) && schwer_wirkend(e));
            let veraendernd = hoch.or_else(|| bester(&v, &self.s, |e| kodierend(e) && impact(e, &["HIGH", "MODERATE"])));
            let spleiss = if veraendernd.is_some() { None } else { bester(&v, &self.s, |e| kodierend(e) && e.f.get(self.s.flags).is_some_and(|f| f.split('&').any(|x| x == crate::annotate::SPLEISS_LAGE))) };
            if veraendernd.is_some() {
                let k = match af {
                    None => 0,
                    Some(x) if x < 1e-4 => 1,
                    Some(x) if x < 1e-3 => 2,
                    Some(x) if x < 1e-2 => 3,
                    Some(x) if x < 5e-2 => 4,
                    _ => 5,
                };
                z.haeufigkeit[k] += 1;
            }
            let sigs: Vec<&str> = sig.split('&').collect();
            let plp = sigs.iter().any(|x| ist_plp(x));
            if !plp && sig.contains("Conflicting") {
                z.konflikt += 1;
            }
            if !plp && sigs.iter().any(|x| x.starts_with("Uncertain_significance")) {
                z.vus += 1;
            }
            let selten = af_max.is_none_or(|x| x < SELTEN);
            // Die Liste: P/LP immer; sonst seltene proteinverändernde Varianten
            if !plp && !(selten && (veraendernd.is_some() || spleiss.is_some())) {
                continue;
            }
            let Some(e) = (if plp { bester(&v, &self.s, |_| true) } else { veraendernd.or(spleiss) }) else { continue };
            let rev = an(c[2]);
            let revs: Vec<&str> = rev.split('&').collect();
            // Prüfstufe des P/LP-Eintrags, sonst des besten
            let st = sigs.iter().enumerate().filter(|(_, x)| !plp || ist_plp(x)).filter_map(|(i, _)| revs.get(i)).map(|x| sterne(x)).max().unwrap_or(0);
            let krankheit: Vec<String> = an(c[3])
                .split(['|', '&'])
                .filter(|x| !matches!(*x, "" | "not_provided" | "not_specified"))
                .map(|x| x.replace('_', " ").replace("%2C", ","))
                .fold(vec![], |mut v, x| {
                    if !v.contains(&x) {
                        v.push(x);
                    }
                    v
                });
            let feld = |i: usize| e.f.get(i).copied().unwrap_or("");
            aus.push(Fund {
                chrom: t[0].into(),
                pos: t[1].parse().unwrap_or(0),
                r#ref: t[3].into(),
                alt: alt.to_string(),
                rsid: Some(an(rs)).filter(|x| !x.is_empty()).unwrap_or_else(|| if t[2] == "." { String::new() } else { t[2].into() }),
                gen: feld(self.s.symbol).into(),
                transkript: feld(self.s.feature).into(),
                hgvsc: ohne_praefix(feld(self.s.hgvsc)),
                hgvsp: ohne_praefix(feld(self.s.hgvsp)),
                hgvsg: feld(self.s.hgvsg).into(),
                folge: feld(self.s.folge).into(),
                impact: feld(self.s.impact).into(),
                gt: gt.into(),
                kopien,
                dp,
                ad: ad.get(j + 1).copied().flatten(),
                ad_summe,
                gq,
                filter: t[6].into(),
                unsicher,
                zweifel: if unsicher { zweifel.into() } else { String::new() },
                af,
                af_max,
                nhom: an(g[1]).parse().ok(),
                clinvar_id: an(c[0]),
                clnsig: sig.replace("%2C", ","),
                revstat: rev.replace("%2C", ","),
                sterne: st,
                krankheit: krankheit.join("; "),
                plp,
                hoch: selten && hoch.is_some(),
                spleiss: selten && spleiss.is_some(),
                acmg: Acmg::Nein,
                gemeinsam: gemeinsam.iter().filter(|x| x[0] == feld(self.s.feature)).map(|x| format!("{} {}", x[6], ohne_praefix(x[7]))).collect::<Vec<_>>().join(" / "),
            });
        }
    }
}

/// ACMG-Regeln über alle P/LP-Funde: je Gen zusammen, weil rezessive Gene zwei brauchen.
pub fn acmg_setzen(v: &mut [Fund]) {
    let verkuerzt = |f: &Fund| f.impact == "HIGH";
    let mut je: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, f) in v.iter().enumerate().filter(|(_, f)| f.plp) {
        let Ok(k) = ACMG.binary_search_by(|x| x.0.cmp(&f.gen)) else { continue };
        let dabei = match ACMG[k].1 {
            Regel::HfeC282y => f.hgvsp == "p.Cys282Tyr",
            Regel::Verkuerzend => verkuerzt(f),
            Regel::NichtVerkuerzend => !verkuerzt(f),
            _ => true,
        };
        if dabei {
            je.entry(f.gen.clone()).or_default().push(i);
        }
    }
    for (gen, idx) in je {
        let regel = ACMG[ACMG.binary_search_by(|x| x.0.cmp(gen.as_str())).unwrap()].1;
        for &i in &idx {
            let doppelt = matches!(v[i].kopien, Kopien::Hom | Kopien::Hemi);
            v[i].acmg = match regel {
                Regel::Eine | Regel::Verkuerzend | Regel::NichtVerkuerzend => Acmg::Ja,
                _ if doppelt => Acmg::Ja,
                Regel::Zwei | Regel::XZwei if idx.len() > 1 => Acmg::ZweiPhase,
                _ => Acmg::Traeger,
            };
        }
    }
}

pub struct Ergebnis {
    pub kopf: Kopf,
    pub zahlen: Zahlen,
    /// in Reihenfolge der VCF
    pub funde: Vec<Fund>,
}

/// Annotierte VCF/BCF lesen. Blöcke von Zeilen laufen auf `threads` Arbeitern, das
/// Ergebnis bleibt in Dateireihenfolge.
pub fn sammeln(pfad: &str, probe: Option<&str>, threads: usize) -> io::Result<Ergebnis> {
    let falsch = |e: String| io::Error::new(io::ErrorKind::InvalidData, e);
    let mut r = crate::annotate::vcf_oeffnen(std::path::Path::new(pfad), threads.clamp(1, 4))?;
    let kopf = Kopf::lesen(&r.header.to_vcf_text(), probe).map_err(falsch)?;
    let n = threads.max(1);
    type Block = (Zahlen, Vec<Fund>);
    let mut teile: Vec<(usize, Block)> = vec![];
    let fehler = std::thread::scope(|sc| -> io::Result<()> {
        let (ein, aus) = std::sync::mpsc::sync_channel::<(usize, Vec<u8>)>(2 * n);
        let aus = std::sync::Arc::new(std::sync::Mutex::new(aus));
        let arbeiter: Vec<_> = (0..n)
            .map(|_| {
                let (aus, kopf) = (aus.clone(), &kopf);
                sc.spawn(move || {
                    let l = Leser::neu(kopf);
                    let mut v = vec![];
                    loop {
                        let Ok((i, b)) = aus.lock().unwrap().recv() else { return v };
                        let mut x: Block = Default::default();
                        for z in b.split(|c| *c == b'\n').filter(|z| !z.is_empty()) {
                            l.zeile(&String::from_utf8_lossy(z), &mut x.0, &mut x.1);
                        }
                        v.push((i, x));
                    }
                })
            })
            .collect();
        drop(aus);
        let (mut zeile, mut block, mut i) = (vec![], Vec::with_capacity(5 << 20), 0);
        let r = loop {
            match r.read_line(&mut zeile) {
                Ok(true) => {}
                Ok(false) => break Ok(()),
                Err(e) => break Err(e),
            }
            block.extend_from_slice(&zeile);
            block.push(b'\n');
            if block.len() > 4 << 20 {
                let _ = ein.send((i, std::mem::replace(&mut block, Vec::with_capacity(5 << 20))));
                i += 1;
            }
        };
        let _ = ein.send((i, block));
        drop(ein);
        for a in arbeiter {
            teile.extend(a.join().unwrap());
        }
        r
    });
    fehler?;
    teile.sort_by_key(|t| t.0);
    let (mut zahlen, mut funde) = (Zahlen::default(), vec![]);
    for (_, (z, f)) in teile {
        zahlen.dazu(&z);
        funde.extend(f);
    }
    acmg_setzen(&mut funde);
    Ok(Ergebnis { kopf, zahlen, funde })
}

pub const TSV_KOPF: &str = "category\tchrom\tpos\tref\talt\trsid\tgene\ttranscript\thgvsc\thgvsp\thgvsg\tconsequence\timpact\tgenotype\tzygosity\tdepth\talt_reads\tgenotype_quality\tfilter\twell_supported\tgnomad_af\tgnomad_af_max_group\tgnomad_homozygotes\tclinvar_id\tclinvar_classification\tclinvar_stars\tclinvar_review\tclinvar_conditions\tacmg_sf\tcombined_effect_same_codon";

pub fn zyg(k: Kopien) -> &'static str {
    match k {
        Kopien::Het => "het",
        Kopien::Hom => "hom",
        Kopien::Hemi => "hemi",
        Kopien::Unbekannt => "unknown",
    }
}

/// PREFIX.variants.tsv: alle P/LP-Funde und alle seltenen proteinverändernden Varianten.
/// `unsure`: zwei Spalten mehr, wenn der Caller unsichere Aufrufe kennzeichnet.
pub fn tsv<W: Write>(w: &mut W, v: &[Fund], unsure: bool) -> io::Result<()> {
    writeln!(w, "{TSV_KOPF}{}", if unsure { "\tcaller_unsure\tcaller_doubt" } else { "" })?;
    let o = |x: Option<String>| x.unwrap_or_else(|| ".".into());
    let l = |x: &str| if x.is_empty() { ".".to_string() } else { x.replace('\t', " ") };
    for f in v {
        let art = match (f.plp, f.hoch) {
            (true, true) => "clinvar_plp,rare_high",
            (true, false) => "clinvar_plp",
            (_, true) => "rare_high",
            _ if f.spleiss => "rare_splice_shifted",
            _ => "rare_moderate",
        };
        let acmg = match f.acmg {
            Acmg::Nein => ".",
            Acmg::Ja => "yes",
            Acmg::ZweiPhase => "two_variants_phase_unknown",
            Acmg::Traeger => "carrier",
        };
        write!(
            w,
            "{art}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{acmg}\t{}",
            f.chrom, f.pos, f.r#ref, f.alt, l(&f.rsid), l(&f.gen), l(&f.transkript), l(&f.hgvsc), l(&f.hgvsp), l(&f.hgvsg), l(&f.folge), l(&f.impact), l(&f.gt), zyg(f.kopien),
            o(f.dp.map(|x| x.to_string())), o(f.ad.map(|x| x.to_string())), o(f.gq.map(|x| x.to_string())), l(&f.filter), if f.belegt() { "yes" } else { "no" },
            o(f.af.map(|x| x.to_string())), o(f.af_max.map(|x| x.to_string())), o(f.nhom.map(|x| x.to_string())),
            l(&f.clinvar_id), l(&f.clnsig), if f.clnsig.is_empty() { ".".into() } else { f.sterne.to_string() }, l(&f.revstat), l(&f.krankheit), l(&f.gemeinsam)
        )?;
        if unsure {
            write!(w, "\t{}\t{}", if f.unsicher { "yes" } else { "no" }, l(&f.zweifel))?;
        }
        writeln!(w)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn acmg_liste() {
        assert_eq!(ACMG.len(), 84);
        assert!(ACMG.windows(2).all(|w| w[0].0 < w[1].0));
    }

    #[test]
    fn clinvar_klassen() {
        for x in ["Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic", "Pathogenic%2C_low_penetrance", "Pathogenic|drug_response", "Benign/Pathogenic"] {
            assert!(ist_plp(x), "{x}");
        }
        for x in ["Conflicting_classifications_of_pathogenicity", "Uncertain_significance", "Benign", "Likely_risk_allele", "drug_response", ""] {
            assert!(!ist_plp(x), "{x}");
        }
        assert_eq!(sterne("criteria_provided%2C_multiple_submitters%2C_no_conflicts"), 2);
        assert_eq!(sterne("no_assertion_criteria_provided"), 0);
    }
}
