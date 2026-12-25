//! `PREFIX.report.json` (Schema `genome.report.v1`), `PREFIX.html` und
//! `PREFIX.variants.tsv`: der Berichtsteil eines Laufs für den Gesamtbericht von
//! Genome. Er entsteht nur aus der annotierten VCF ([`crate::funde`]) und dem Kopf des
//! Protokolls. Texte sind Schlüssel mit Argumenten; die Texte auf Deutsch und Englisch
//! (Fluent-Schreibweise) liegen im Teil, so lässt sich jede Sprache ohne neuen Lauf
//! setzen. Aufbau wie in apoe-wgs.

use crate::funde::{self, Acmg, Ergebnis, Fund, Kopien, Zahlen};
use serde_json::{json, Map, Value};

pub const SCHEMA: &str = "genome.report.v1";
pub const REPO: &str = "https://github.com/pjlabsdev/anno-wgs";
/// Zeilen je Fundtabelle; die volle Liste steht in PREFIX.variants.tsv
pub const ZEILEN: usize = 40;

/// Messungen dieser Version; ein Test vergleicht die Zahlen mit den genannten Dateien.
pub const VALIDIERUNG: &[(&str, &str)] = &[("val-hgvsg", "validation/results/clinvar_hgvsg/README.md"), ("val-unseen", "validation/results/mirna_2026_12/README.md"), ("val-protein", "validation/results/protein_unabhaengig/README.md"), ("val-hcsq", "validation/results/haplotyp_hgdp1kg/README.md"), ("val-hcsq-indel", "validation/results/haplotyp_indel/README.md")];

/// (Schlüssel, Deutsch, Englisch); `{ $name }` ist ein Argument
const TEXTE: &[(&str, &str, &str)] = &[
    ("title", "Varianten im Genom: ClinVar, seltene Varianten und Folgen", "Variants in the genome: ClinVar, rare variants and consequences"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Ein Fund in dieser Liste ist kein Befund; vor jeder medizinischen Entscheidung gehört er von einem Labor bestätigt und ärztlich eingeordnet.", "Research use only (RUO). Not a medical device. A finding in this list is not a diagnosis; before any medical decision it must be confirmed by a laboratory and interpreted by a physician."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-meaning", "Bedeutung", "Meaning"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("sec-data", "Datenquellen", "Data sources"),
    ("acmg-none", "ACMG-SF-Gene (84 Gene, v3.3): kein meldepflichtiger Fund aus ClinVar", "ACMG SF genes (84 genes, v3.3): no reportable finding from ClinVar"),
    ("acmg-one", "ACMG-SF-Gen { $gene }: { $change }, { $zyg }, ClinVar { $class } ({ $stars } von 4 Sternen)", "ACMG SF gene { $gene }: { $change }, { $zyg }, ClinVar { $class } ({ $stars } of 4 stars)"),
    ("acmg-two", "ACMG-SF-Gen { $gene }: { $change }, { $zyg }, ClinVar { $class } ({ $stars } von 4 Sternen); eine zweite Variante liegt im selben Gen, ob auf dem anderen Chromosom, ist nicht bestimmt", "ACMG SF gene { $gene }: { $change }, { $zyg }, ClinVar { $class } ({ $stars } of 4 stars); a second variant lies in the same gene, whether on the other chromosome is not determined"),
    ("acmg-carrier", "Anlageträger in { $n } rezessiven ACMG-SF-Genen: { $list }", "Carrier in { $n } recessive ACMG SF genes: { $list }"),
    ("acmg-more", "Weitere { $n } Funde in ACMG-SF-Genen stehen in der Tabelle", "Further { $n } findings in ACMG SF genes are in the table"),
    ("plp-count", "{ $n } Varianten sind in ClinVar als pathogen oder wahrscheinlich pathogen eingestuft, davon { $strong } mit mindestens 2 Sternen und { $hom } homozygot oder hemizygot; { $common } sind mit mindestens 5 % in einer Bevölkerungsgruppe häufig, was gegen eine schwere seltene Krankheit als Folge spricht", "{ $n } variants are classified as pathogenic or likely pathogenic in ClinVar, { $strong } of them with at least 2 stars and { $hom } homozygous or hemizygous; { $common } are common with at least 5 % in one population group, which speaks against a severe rare disease as consequence"),
    ("no-clinvar", "Ohne ClinVar-Paket annotiert: keine Aussage zu bekannten krankheitsverursachenden Varianten", "Annotated without the ClinVar pack: no statement on known disease-causing variants"),
    ("high-count", "{ $n } weitere seltene Varianten (unter 1 % in gnomAD) mit hoher Wirkung auf ein Protein, davon { $hom } homozygot oder hemizygot", "{ $n } further rare variants (below 1 % in gnomAD) with a high impact on a protein, { $hom } of them homozygous or hemizygous"),
    ("high-count-nofreq", "{ $n } weitere Varianten mit hoher Wirkung auf ein Protein, davon { $hom } homozygot oder hemizygot; ohne gnomAD-Paket ist nicht bekannt, welche selten sind", "{ $n } further variants with a high impact on a protein, { $hom } of them homozygous or hemizygous; without the gnomAD pack it is not known which are rare"),
    ("splice-count", "{ $n } seltene Einfügungen oder Deletionen in Wiederholungen berühren eine Spleißstelle nur in einer gleichwertigen Schreibweise. Die Spleißstelle steht danach noch da, eine Wirkung ist damit nicht ausgeschlossen", "{ $n } rare insertions or deletions in repeats touch a splice site only in an equivalent notation. The splice site is still there afterwards, which does not rule out an effect"),
    ("weak", "{ $n } der Funde in den Tabellen sind schwach belegt (Filter, Tiefe, Genotypqualität oder Read-Anteil) und mit ? markiert", "{ $n } of the findings in the tables are weakly supported (filter, depth, genotype quality or share of reads) and marked with ?"),
    ("unsure-of", "{ $text }. Als unsicher gemeldet vom Variantencaller: { $n }", "{ $text }. Reported as unsure by the variant caller: { $n }"),
    ("unsure-one", "{ $text }. Der Variantencaller meldet diesen Aufruf als unsicher: { $why }", "{ $text }. The variant caller reports this call as unsure: { $why }"),
    ("why-SHARE", "weniger Reads mit der Variante, als zu einer Kopie passt", "fewer reads with the variant than fits one copy"),
    ("why-FEW", "zu wenige Reads, um eine zweite Kopie ohne die Variante auszuschließen", "too few reads to rule out a second copy without the variant"),
    ("why-LENGTH", "viele Reads zeigen eine andere Länge", "many reads show another length"),
    ("why-NEAR", "direkt neben einem unsicheren Indel", "next to an unsure indel"),
    ("why-COPIES", "der Genotyp passt nicht zur Zahl der Kopien dieses Chromosoms", "the genotype does not fit the number of copies of this chromosome"),
    ("why-other", "die Wahrscheinlichkeit für Variante oder Genotyp liegt unter der Grenze des Callers", "the probability of the variant or the genotype is below the limit of the caller"),
    ("total", "{ $n } Varianten annotiert ({ $snv } SNVs, { $indel } Indels und andere)", "{ $n } variants annotated ({ $snv } SNVs, { $indel } indels and others)"),
    ("table-acmg", "Funde in ACMG-SF-Genen", "Findings in ACMG SF genes"),
    ("table-plp", "ClinVar: pathogen oder wahrscheinlich pathogen (andere Gene)", "ClinVar: pathogenic or likely pathogenic (other genes)"),
    ("table-high", "Seltene Varianten mit hoher Wirkung, nicht als pathogen in ClinVar", "Rare variants with high impact, not pathogenic in ClinVar"),
    ("table-cut", "{ $shown } von { $n } Zeilen, die volle Liste steht in { $file }", "{ $shown } of { $n } rows, the full list is in { $file }"),
    ("table-full", "Alle { $n } Zeilen; mit Transkript, HGVSg und allen Werten in { $file }", "All { $n } rows; with transcript, HGVSg and all values in { $file }"),
    ("table-cons", "Varianten je Folge (schwerste Folge über alle Transkripte)", "Variants per consequence (most severe over all transcripts)"),
    ("chart-cons", "Folgen im kodierenden Bereich und an Spleißstellen", "Consequences in coding regions and at splice sites"),
    ("chart-freq", "Proteinverändernde Varianten nach Häufigkeit in gnomAD", "Protein-altering variants by frequency in gnomAD"),
    ("col-gene", "Gen", "Gene"),
    ("col-variant", "Variante", "Variant"),
    ("col-pos", "Position", "Position"),
    ("col-gt", "Genotyp", "Genotype"),
    ("col-class", "ClinVar", "ClinVar"),
    ("col-stars", "Sterne", "Stars"),
    ("col-disease", "Krankheit laut ClinVar", "Condition in ClinVar"),
    ("col-af", "Häufigkeit gnomAD", "Frequency gnomAD"),
    ("col-reads", "Reads Variante / alle", "Reads variant / all"),
    ("col-gq", "GQ", "GQ"),
    ("col-status", "ACMG-Regel", "ACMG rule"),
    ("col-cons", "Folge", "Consequence"),
    ("col-n", "Varianten", "Variants"),
    ("col-freq", "Häufigkeit", "Frequency"),
    ("zyg-het", "heterozygot", "heterozygous"),
    ("zyg-hom", "homozygot", "homozygous"),
    ("zyg-hemi", "hemizygot", "hemizygous"),
    ("zyg-unknown", "ohne Genotyp", "no genotype"),
    ("weakmark", "{ $zyg } ?", "{ $zyg } ?"),
    ("unsuremark", "{ $zyg } (unsicher)", "{ $zyg } (unsure)"),
    ("st-yes", "erfüllt", "met"),
    ("st-two", "zwei Varianten, Phase offen", "two variants, phase open"),
    ("st-carrier", "Anlageträger", "carrier"),
    ("af-none", "nicht in gnomAD", "not in gnomAD"),
    ("cl-p", "pathogen", "pathogenic"),
    ("cl-plp", "pathogen/wahrscheinlich pathogen", "pathogenic/likely pathogenic"),
    ("cl-lp", "wahrscheinlich pathogen", "likely pathogenic"),
    ("cl-low", "{ $class }, geringe Penetranz", "{ $class }, low penetrance"),
    ("cl-conf", "widersprüchlich", "conflicting"),
    ("cl-vus", "unklare Bedeutung", "uncertain significance"),
    ("cl-b", "gutartig", "benign"),
    ("cl-other", "andere", "other"),
    ("cl-none", "nicht in ClinVar", "not in ClinVar"),
    ("fr-0", "nicht in gnomAD", "not in gnomAD"),
    ("fr-1", "unter 0,01 %", "below 0.01 %"),
    ("fr-2", "0,01 bis 0,1 %", "0.01 to 0.1 %"),
    ("fr-3", "0,1 bis 1 %", "0.1 to 1 %"),
    ("fr-4", "1 bis 5 %", "1 to 5 %"),
    ("fr-5", "ab 5 %", "5 % and more"),
    ("qc-titv", "Verhältnis Transitionen zu Transversionen (Ti/Tv)", "Ratio of transitions to transversions (Ti/Tv)"),
    ("qc-titv-req", "ganzes Genom: 1,9 bis 2,2; darunter sprechen viele SNVs für Lesefehler", "whole genome: 1.9 to 2.2; below, many SNVs point to sequencing errors"),
    ("qc-novel", "Varianten nicht in gnomAD (%)", "Variants not in gnomAD (%)"),
    ("qc-novel-req", "ganzes Genom: höchstens 5 %; mehr deutet auf falsche Varianten", "whole genome: at most 5 %; more points to false variants"),
    ("qc-support", "Funde in den Tabellen gut belegt", "Findings in the tables well supported"),
    ("qc-support-req", "Filter bestanden, Tiefe ab { $dp }, GQ ab { $gq }, Anteil der Variante ab { $share } %", "filter passed, depth at least { $dp }, GQ at least { $gq }, share of the variant at least { $share } %"),
    ("qc-hethom", "Heterozygot zu homozygot", "Heterozygous to homozygous"),
    ("qc-nocsq", "Varianten ohne Annotation (symbolisch oder ohne Transkriptdaten)", "Variants without annotation (symbolic or without transcript data)"),
    ("qc-info", "zur Information", "for information"),
    ("mean-plp", "ClinVar sammelt Einstufungen von Laboren und Expertengruppen. Die Sterne nennen die Prüfstufe: 0 ohne Kriterien, 1 ein Einsender, 2 mehrere ohne Widerspruch, 3 Expertengruppe, 4 Leitlinie. Mit 0 oder 1 Stern ist die Einstufung wenig gesichert.", "ClinVar collects classifications from laboratories and expert panels. The stars give the review level: 0 without criteria, 1 one submitter, 2 several without conflict, 3 expert panel, 4 practice guideline. With 0 or 1 star the classification is weakly backed."),
    ("mean-carrier", "Die meisten Menschen tragen einige krankheitsverursachende Varianten in einer Kopie. Bei rezessiven Krankheiten bleibt das ohne Folge für die Person selbst; zählen kann es für die Familienplanung.", "Most people carry a few disease-causing variants in one copy. For recessive diseases this has no consequence for the person; it can matter for family planning."),
    ("mean-high", "Hohe Wirkung heißt: die Variante unterbricht nach den Regeln von VEP vermutlich ein Protein (Stopp, Leseraster, Spleißstelle, Start). Jeder Mensch hat etwa hundert solcher Varianten, die meisten ohne Krankheit.", "High impact means: by the rules of VEP the variant probably interrupts a protein (stop, reading frame, splice site, start). Every person has about a hundred such variants, most without disease."),
    ("mean-acmg", "Die ACMG-SF-Liste nennt Gene, bei denen ein Fund meist eine Vorsorge oder Behandlung nach sich zieht. Die Zuordnung hier folgt Gen, Einstufung und Zahl der Kopien; ob die Krankheit aus ClinVar zur Liste passt, muss geprüft werden.", "The ACMG SF list names genes in which a finding usually leads to prevention or treatment. The assignment here follows gene, classification and number of copies; whether the condition in ClinVar fits the list must be checked."),
    ("method-text", "anno-wgs bestimmt für jede Variante die Folgen auf alle Transkripte aus GENCODE nach den Regeln von Ensembl VEP 116 und die HGVS-Namen (Proteinnamen von Indels aus der veränderten Sequenz), dazu Häufigkeiten aus gnomAD joint v4.1 (exakt je Allel), Einstufungen aus ClinVar und rs-Nummern aus dbSNP. Alles läuft auf diesem Rechner. Gezeigt wird jede Variante mit dem Transkript MANE Select, sonst mit dem kanonischen; auf GRCh37 mit dem am stärksten betroffenen proteinkodierenden. Selten heißt unter 1 % in gnomAD insgesamt und in jeder der fünf großen Herkunftsgruppen.", "anno-wgs determines for every variant the consequences on all GENCODE transcripts by the rules of Ensembl VEP 116 and the HGVS names (protein names of indels from the changed sequence), with frequencies from gnomAD joint v4.1 (exact per allele), classifications from ClinVar and rs numbers from dbSNP. Everything runs on this computer. Each variant is shown on the MANE Select transcript, otherwise on the canonical one; on GRCh37 on the most affected protein-coding one. Rare means below 1 % in gnomAD overall and in each of the five large ancestry groups."),
    ("method-paper", "Software: { $link }", "Software: { $link }"),
    ("val-hgvsg", "HGVS-Namen gegen ClinVar 2025-05-04, chr21: 40.870 von 40.887 gleich; Ensembl VEP 116 an derselben Wahrheit: 40.491", "HGVS names against ClinVar 2025-05-04, chr21: 40,870 of 40,887 equal; Ensembl VEP 116 on the same truth: 40,491"),
    ("val-unseen", "Folgen gegen die Annotation von gnomAD 4.1 (VEP 105): chr13 0 Abweichungen auf 24.200.188 Paaren aus Variante und Transkript, chr17 52 auf 115.179.000, chrX 50 auf 34.092.528; alle betreffen reife miRNA. Die Namen sind dort alle gleich", "Consequences against the annotation of gnomAD 4.1 (VEP 105): chr13 0 differences in 24,200,188 pairs of variant and transcript, chr17 52 in 115,179,000, chrX 50 in 34,092,528; all concern mature miRNA. The names are all equal there"),
    ("val-protein", "Proteinnamen ohne VEP geprüft: simulierte Varianten auf allen Chromosomen, die meisten an Start- und Stoppcodons, ins Transkript eingesetzt und übersetzt, 0 von 35.369.172 Namen falsch; nach den Regeln von VEP 4.764.841", "Protein names checked without VEP: simulated variants on all chromosomes, most at start and stop codons, put into the transcript and translated, 0 of 35,369,172 names wrong; by the rules of VEP 4,764,841"),
    ("val-hcsq", "Mehrere SNVs im selben Codon auf einem Chromosom (HGDP + 1000 Genomes, chr21 und chr22): gemeinsame Folge in 15.998 von 15.998 und 5.128 von 5.128 Fällen richtig; Ensembl VEP 116 wertet jede Variante einzeln: 0 und 1 richtig", "Several SNVs in one codon on one chromosome (HGDP + 1000 Genomes, chr21 and chr22): combined effect right in 15,998 of 15,998 and 5,128 of 5,128 cases; Ensembl VEP 116 treats each variant alone: 0 and 1 right"),
    ("val-hcsq-indel", "Dasselbe mit Indels oder MNVs im Codon (HGDP + 1000 Genomes, chr19, ungesehen): 138 von 138 Fällen richtig. Mit Leserasterverschiebungen, die einander aufheben (chr16, ungesehen): 8.172 von 8.172; nach den Regeln von VEP je Variante einzeln: 0", "The same with indels or MNVs in the codon (HGDP + 1000 Genomes, chr19, unseen): 138 of 138 cases right. With frameshifts that cancel each other (chr16, unseen): 8,172 of 8,172; each variant alone by the rules of VEP: 0"),
    ("limit-calls", "anno-wgs prüft nicht, ob eine Variante echt ist; das hängt von der Variantensuche ab. Schwach belegte Genotypen sind mit ? markiert.", "anno-wgs does not check whether a variant is real; that depends on the variant calling. Weakly supported genotypes are marked with ?."),
    ("limit-absent", "Eine fehlende Variante heißt nicht, dass die Stelle unauffällig ist: Bereiche ohne ausreichende Reads, große Deletionen, Duplikationen und Repeat-Verlängerungen stehen nicht in dieser Liste.", "A missing variant does not mean that the site is normal: regions without enough reads, large deletions, duplications and repeat expansions are not in this list."),
    ("limit-clinvar", "Die Einstufungen haben den genannten ClinVar-Stand; ClinVar ändert sich wöchentlich (anno-wgs paket clinvar holt den neuesten Stand).", "The classifications have the ClinVar date given; ClinVar changes every week (anno-wgs paket clinvar fetches the newest one)."),
    ("limit-phase", "Ob zwei Varianten eines Gens auf demselben oder auf verschiedenen Chromosomen liegen, bestimmt dieser Bericht nicht.", "This report does not determine whether two variants of one gene lie on the same or on different chromosomes."),
    ("limit-37", "GRCh37: gnomAD- und ClinVar-Werte kommen über die Übertragung nach GRCh38; für einige Stellen fehlen sie.", "GRCh37: gnomAD and ClinVar values come from the lift to GRCh38; they are missing for some sites."),
    ("limit-nognomad", "Ohne gnomAD-Paket annotiert: Häufigkeiten fehlen, die Liste der seltenen Varianten enthält auch häufige.", "Annotated without the gnomAD pack: frequencies are missing, the list of rare variants also contains common ones."),
    ("limit-nosample", "Die VCF enthält keine Probe: alle Allele der Datei zählen, ohne Genotyp.", "The VCF contains no sample: all alleles of the file count, without genotype."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().is_none_or(|m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

fn t0(key: &str) -> Value {
    json!({"key": key})
}

/// Alle Texte einer Sprache in Fluent-Schreibweise.
pub fn ftl(de: bool) -> String {
    TEXTE.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// Ein Text mit seinen Argumenten aus den Fluent-Zeilen des Teils.
pub fn aufloesen(ftl: &str, t: &Value) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(String::from)) else {
        return format!("[{key}]");
    };
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() { aufloesen(ftl, v) } else { v.as_str().map(String::from).unwrap_or_else(|| v.to_string()) };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

pub fn crc(b: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(b);
    format!("{:08x}", c.sum())
}

/// Einstufung als Text; mehrere Einträge: der schwerste.
fn klasse(f: &Fund) -> Value {
    let s = &f.clnsig;
    let einzeln: Vec<&str> = s.split(['&', '/', '|', ';']).collect();
    let hat = |p: &str| einzeln.iter().any(|x| x.starts_with(p));
    let grund = match (hat("Pathogenic"), hat("Likely_pathogenic")) {
        (true, true) => "cl-plp",
        (true, _) => "cl-p",
        (_, true) => "cl-lp",
        _ if s.is_empty() => return t0("cl-none"),
        _ if s.contains("Conflicting") => "cl-conf",
        _ if hat("Uncertain_significance") => "cl-vus",
        _ if hat("Benign") || hat("Likely_benign") => "cl-b",
        _ => "cl-other",
    };
    if s.contains("low_penetrance") { tx("cl-low", json!({"class": t0(grund)})) } else { t0(grund) }
}

fn zyg(f: &Fund) -> Value {
    t0(&format!("zyg-{}", funde::zyg(f.kopien)))
}

/// Name einer Variante: c. und p., sonst g.
fn name(f: &Fund) -> String {
    match (f.hgvsc.is_empty(), f.hgvsp.is_empty()) {
        (false, false) => format!("{} {}", f.hgvsc, f.hgvsp),
        (false, true) => f.hgvsc.clone(),
        _ => Some(f.hgvsg.split_once(':').map_or(f.hgvsg.clone(), |x| x.1.to_string())).filter(|x| !x.is_empty()).unwrap_or_else(|| format!("{}>{}", f.r#ref, f.alt)),
    }
}

/// Lange Texte (große Indels, Krankheitslisten) für die Tabelle kürzen.
fn kurz(s: &str, n: usize) -> String {
    if s.chars().count() <= n { s.to_string() } else { format!("{}…", s.chars().take(n - 1).collect::<String>().trim_end()) }
}

fn haeufigkeit(f: &Fund) -> Value {
    match f.af {
        None => t0("af-none"),
        Some(x) if x >= 1e-3 => json!(format!("{:.2} %", 100.0 * x)),
        Some(x) => json!(format!("{:.4} %", 100.0 * x)),
    }
}

/// Zeilen aller drei Tabellen beginnen gleich: Gen, Variante, Position, Genotyp.
fn vorn(f: &Fund) -> Vec<Value> {
    let z = if f.belegt() { zyg(f) } else { tx("weakmark", json!({"zyg": zyg(f)})) };
    let z = if f.unsicher { tx("unsuremark", json!({"zyg": z})) } else { z };
    vec![json!(f.gen), json!(kurz(&name(f), 60)), json!(format!("{}:{}", f.chrom, f.pos)), z]
}

fn hinten(f: &Fund) -> Vec<Value> {
    let reads = match (f.ad, f.ad_summe.or(f.dp)) {
        (Some(a), Some(d)) => json!(format!("{a} / {d}")),
        (None, Some(d)) => json!(format!("- / {d}")),
        _ => Value::Null,
    };
    vec![haeufigkeit(f), reads, f.gq.map_or(Value::Null, |q| if q.fract() == 0.0 { json!(q as u64) } else { json!(q) })]
}

/// Zusammengesetzte Wahrheiten für Lauf-Qualität gelten nur für ganze Genome.
const GANZES_GENOM: u64 = 1_000_000;

pub struct Angaben<'a> {
    pub praefix: &'a str,
    /// (Name, Stand, Lizenz) der benutzten Daten
    pub log_kopf: Option<Value>,
    pub laufzeit: Option<f64>,
}

/// Der Berichtsteil. `tsv` ist der Inhalt von PREFIX.variants.tsv.
pub fn bauen(e: &Ergebnis, a: &Angaben, tsv: &[u8]) -> Value {
    let z: &Zahlen = &e.zahlen;
    let datei = |s: &str| format!("{}.{s}", std::path::Path::new(a.praefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
    let tsv_name = datei("variants.tsv");
    let doppelt = |f: &&&Fund| matches!(f.kopien, Kopien::Hom | Kopien::Hemi);

    let mut acmg: Vec<&Fund> = e.funde.iter().filter(|f| f.acmg != Acmg::Nein).collect();
    let mut plp: Vec<&Fund> = e.funde.iter().filter(|f| f.plp && f.acmg == Acmg::Nein).collect();
    let mut hoch: Vec<&Fund> = e.funde.iter().filter(|f| f.hoch && !f.plp).collect();
    // Reihenfolge: gut belegt zuerst, mehr Sterne, mehr Kopien, seltener, dann Ort
    let rang = |f: &Fund| (f.acmg == Acmg::Traeger, f.haeufig(), !f.sicher(), std::cmp::Reverse(f.sterne), !matches!(f.kopien, Kopien::Hom | Kopien::Hemi));
    let nach_af = |x: &Fund, y: &Fund| x.af.unwrap_or(0.0).total_cmp(&y.af.unwrap_or(0.0));
    acmg.sort_by(|x, y| rang(x).cmp(&rang(y)).then(x.gen.cmp(&y.gen)));
    plp.sort_by(|x, y| rang(x).cmp(&rang(y)).then(nach_af(x, y)));
    // bei hoher Wirkung zählen Kopien mehr als Sterne; gutartig laut ClinVar ans Ende
    let gutartig = |f: &Fund| klasse(f)["key"] == "cl-b";
    hoch.sort_by(|x, y| (gutartig(x), !x.sicher(), !doppelt(&x)).cmp(&(gutartig(y), !y.sicher(), !doppelt(&y))).then(nach_af(x, y)));

    let quelle = |p: &str| json!({"file": tsv_name, "path": p});
    // Zusatz zu einer Zählung: wie viele davon der Caller selbst als unsicher führt
    let davon = |text: Value, v: &mut dyn Iterator<Item = &Fund>| match v.filter(|f| f.unsicher).count() {
        0 => text,
        n => tx("unsure-of", json!({"text": text, "n": n})),
    };
    let grund = |f: &Fund| match f.zweifel.split(',').next().unwrap_or("") {
        g @ ("SHARE" | "FEW" | "LENGTH" | "NEAR" | "COPIES") => t0(&format!("why-{g}")),
        _ => t0("why-other"),
    };
    let stufe = |f: &Fund| if !f.sicher() { "none" } else if f.sterne >= 2 && !f.haeufig() { "certain" } else { "partial" };
    let mut aussagen = vec![];
    if !e.kopf.clinvar {
        aussagen.push(json!({"id": "clinvar", "text": t0("no-clinvar"), "certainty": {"level": "none"}}));
    } else {
        let erfuellt: Vec<&&Fund> = acmg.iter().filter(|f| f.acmg != Acmg::Traeger).collect();
        if erfuellt.is_empty() {
            aussagen.push(json!({"id": "acmg", "text": t0("acmg-none"), "certainty": {"level": "partial"}, "source": quelle("acmg_sf")}));
        }
        for f in erfuellt.iter().take(8) {
            let k = if f.acmg == Acmg::ZweiPhase { "acmg-two" } else { "acmg-one" };
            let text = tx(k, json!({"gene": f.gen, "change": kurz(&name(f), 60), "zyg": vorn(f)[3], "class": klasse(f), "stars": f.sterne}));
            let text = if f.unsicher { tx("unsure-one", json!({"text": text, "why": grund(f)})) } else { text };
            aussagen.push(json!({"id": format!("acmg_{}_{}", f.gen, f.pos), "text": text,
                "certainty": {"level": stufe(f)}, "source": quelle(&format!("{}:{}", f.chrom, f.pos))}));
        }
        if erfuellt.len() > 8 {
            aussagen.push(json!({"id": "acmg_more", "text": davon(tx("acmg-more", json!({"n": erfuellt.len() - 8})), &mut erfuellt[8..].iter().map(|f| **f)), "certainty": {"level": "partial"}, "source": quelle("acmg_sf")}));
        }
        let traeger: std::collections::BTreeSet<&str> = acmg.iter().filter(|f| f.acmg == Acmg::Traeger).map(|f| f.gen.as_str()).collect();
        if !traeger.is_empty() {
            aussagen.push(json!({"id": "acmg_carrier", "text": davon(tx("acmg-carrier", json!({"n": traeger.len(), "list": traeger.iter().copied().collect::<Vec<_>>().join(", ")})), &mut acmg.iter().copied().filter(|f| f.acmg == Acmg::Traeger)), "certainty": {"level": "partial"}, "source": quelle("acmg_sf")}));
        }
        let alle: Vec<&Fund> = e.funde.iter().filter(|f| f.plp).collect();
        aussagen.push(json!({"id": "clinvar", "text": davon(tx("plp-count", json!({"n": alle.len(), "strong": alle.iter().filter(|f| f.sterne >= 2).count(), "hom": alle.iter().filter(doppelt).count(), "common": alle.iter().filter(|f| f.haeufig()).count()})), &mut alle.iter().copied()), "certainty": {"level": "partial"}, "source": quelle("category=clinvar_plp")}));
    }
    aussagen.push(json!({"id": "high", "text": davon(tx(if e.kopf.gnomad { "high-count" } else { "high-count-nofreq" }, json!({"n": hoch.len(), "hom": hoch.iter().filter(|f| doppelt(f)).count()})), &mut hoch.iter().copied()), "certainty": {"level": "partial"}, "source": quelle("category=rare_high")}));
    let spleiss: Vec<&Fund> = e.funde.iter().filter(|f| f.spleiss && !f.plp).collect();
    if !spleiss.is_empty() {
        aussagen.push(json!({"id": "splice_shifted", "text": davon(tx("splice-count", json!({"n": spleiss.len()})), &mut spleiss.iter().copied()), "certainty": {"level": "partial"}, "source": quelle("category=rare_splice_shifted")}));
    }
    let gezeigt: Vec<&&Fund> = acmg.iter().chain(&plp).chain(&hoch).collect();
    let schwach = gezeigt.iter().filter(|f| !f.belegt()).count();
    if schwach > 0 {
        aussagen.push(json!({"id": "weak", "text": tx("weak", json!({"n": schwach})), "certainty": {"level": "none"}, "source": quelle("well_supported=no")}));
    }
    aussagen.push(json!({"id": "total", "text": tx("total", json!({"n": z.allele, "snv": z.snv, "indel": z.allele - z.snv})), "certainty": {"level": "certain"}, "source": quelle("")}));

    let spalten = |k: &[&str]| k.iter().map(|k| t0(k)).collect::<Vec<_>>();
    let unter = |n: usize| if n > ZEILEN { tx("table-cut", json!({"shown": ZEILEN, "n": n, "file": tsv_name})) } else { tx("table-full", json!({"n": n, "file": tsv_name})) };
    let tabelle = |id: &str, titel: &str, k: &[&str], v: &[&Fund], mitte: &dyn Fn(&Fund) -> Vec<Value>| {
        let zeilen: Vec<Vec<Value>> = v.iter().take(ZEILEN).map(|f| [vorn(f), mitte(f), hinten(f)].concat()).collect();
        json!({"id": id, "kind": "table", "title": t0(titel), "note": unter(v.len()), "total": v.len(), "columns": spalten(k), "rows": zeilen})
    };
    let krank = |f: &Fund| json!(kurz(&f.krankheit, 90));
    let mut ergebnisse = vec![];
    if !acmg.is_empty() {
        ergebnisse.push(tabelle("acmg", "table-acmg", &["col-gene", "col-variant", "col-pos", "col-gt", "col-status", "col-class", "col-stars", "col-disease", "col-af", "col-reads", "col-gq"], &acmg, &|f| {
            vec![t0(match f.acmg { Acmg::Ja => "st-yes", Acmg::ZweiPhase => "st-two", _ => "st-carrier" }), klasse(f), json!(f.sterne), krank(f)]
        }));
    }
    if !plp.is_empty() {
        ergebnisse.push(tabelle("clinvar", "table-plp", &["col-gene", "col-variant", "col-pos", "col-gt", "col-class", "col-stars", "col-disease", "col-af", "col-reads", "col-gq"], &plp, &|f| vec![klasse(f), json!(f.sterne), krank(f)]));
    }
    if !hoch.is_empty() {
        ergebnisse.push(tabelle("high", "table-high", &["col-gene", "col-variant", "col-pos", "col-gt", "col-cons", "col-class", "col-af", "col-reads", "col-gq"], &hoch, &|f| {
            // bei gemeinsamer Folge im Codon gilt diese, nicht die einzelne
            let folge = f.folge.split('&').next().unwrap_or("").replace('_', " ");
            vec![json!(if f.gemeinsam.is_empty() { folge } else { format!("{folge} ({})", f.gemeinsam.replace('_', " ")) }), klasse(f)]
        }));
    }
    let mut folgen: Vec<(&String, &u64)> = z.folgen.iter().collect();
    folgen.sort_by_key(|x| crate::csq::rank(x.0));
    let kodierend: Vec<_> = folgen.iter().filter(|x| crate::csq::rank(x.0) <= 23).collect();
    let text = |s: &str| s.replace('_', " ");
    ergebnisse.push(json!({"id": "consequences_chart", "kind": "chart", "title": t0("chart-cons"), "chart": {"type": "bar", "scale": "log",
        "x": {"label": t0("col-n"), "values": kodierend.iter().map(|x| x.1).collect::<Vec<_>>()}, "y": {"label": t0("col-cons"), "values": kodierend.iter().map(|x| text(x.0)).collect::<Vec<_>>()}}}));
    if e.kopf.gnomad {
        ergebnisse.push(json!({"id": "frequency_chart", "kind": "chart", "title": t0("chart-freq"), "chart": {"type": "bar", "scale": "linear",
            "x": {"label": t0("col-n"), "values": z.haeufigkeit}, "y": {"label": t0("col-freq"), "values": (0..6).map(|i| t0(&format!("fr-{i}"))).collect::<Vec<_>>()}}}));
    }
    ergebnisse.push(json!({"id": "consequences", "kind": "table", "detail": true, "title": t0("table-cons"), "columns": spalten(&["col-cons", "col-n"]), "rows": folgen.iter().map(|x| json!([text(x.0), x.1])).collect::<Vec<_>>()}));

    let rund = |x: f64| (x * 100.0).round() / 100.0;
    let ganz = z.allele >= GANZES_GENOM;
    let titv = (z.tv > 0).then(|| rund(z.ti as f64 / z.tv as f64));
    let neu = (e.kopf.gnomad && z.allele > 0).then(|| rund(100.0 * z.ohne_gnomad as f64 / z.allele as f64));
    let mut qual = vec![
        json!({"id": "titv", "label": t0("qc-titv"), "value": titv, "ok": titv.filter(|_| ganz).map(|x| (1.9..=2.2).contains(&x)), "requirement": t0("qc-titv-req")}),
        json!({"id": "not_in_gnomad", "label": t0("qc-novel"), "value": neu, "ok": neu.filter(|_| ganz).map(|x| x <= 5.0), "requirement": t0("qc-novel-req")}),
        json!({"id": "het_hom", "label": t0("qc-hethom"), "value": (z.hom > 0).then(|| rund(z.het as f64 / z.hom as f64)), "ok": Value::Null, "requirement": t0("qc-info")}),
        json!({"id": "no_annotation", "label": t0("qc-nocsq"), "value": z.ohne_csq, "ok": Value::Null, "requirement": t0("qc-info")}),
    ];
    if !gezeigt.is_empty() {
        qual.insert(2, json!({"id": "support", "label": t0("qc-support"), "value": format!("{} / {}", gezeigt.len() - schwach, gezeigt.len()), "ok": Value::Null,
            "requirement": tx("qc-support-req", json!({"dp": funde::MIN_DP, "gq": funde::MIN_GQ as u32, "share": (funde::MIN_ANTEIL * 100.0).round() as u32}))}));
    }
    let ok = qual.iter().all(|q| q["ok"].as_bool() != Some(false));

    let grenze = |k: &str, probe: bool| json!({"text": t0(k), "sample": probe});
    let mut grenzen = vec![grenze("limit-calls", false), grenze("limit-absent", false), grenze("limit-clinvar", false), grenze("limit-phase", false)];
    if e.kopf.build37 {
        grenzen.push(grenze("limit-37", true));
    }
    if !e.kopf.gnomad {
        grenzen.push(grenze("limit-nognomad", true));
    }
    if e.kopf.probe().is_none() {
        grenzen.push(grenze("limit-nosample", true));
    }
    let l = a.log_kopf.as_ref();
    let mut kopf = json!({
        "title": t0("title"),
        "tool": "anno-wgs",
        "version": env!("CARGO_PKG_VERSION"),
        "commit": crate::protokoll::commit(),
        "sample": e.kopf.probe(),
        "inputs": l.map_or(json!([]), |h| h["inputs"].clone()),
        "assembly": if e.kopf.build37 { "GRCh37" } else { "GRCh38" },
        "data": l.map_or(json!([]), |h| h["parameters"]["data"].clone()),
        "runtime_s": a.laufzeit.map(|t| (t * 10.0).round() / 10.0),
        "result": {"file": tsv_name, "schema": "anno-wgs.variants.v1", "crc32": crc(tsv)},
        "notice": t0("ruo"),
    });
    if kopf["data"].is_null() {
        kopf["data"] = json!([]);
    }
    let lit = |id: &str, apa: &str, doi: &str| json!({"id": id, "apa": apa, "doi": doi});
    let mut teil = Map::new();
    teil.insert("schema".into(), json!(SCHEMA));
    teil.insert("head".into(), kopf);
    teil.insert("findings".into(), json!(aussagen));
    teil.insert("results".into(), json!(ergebnisse));
    teil.insert("quality".into(), json!({"ok": ok, "items": qual}));
    teil.insert("meaning".into(), json!([t0("mean-acmg"), t0("mean-plp"), t0("mean-carrier"), t0("mean-high")]));
    teil.insert("method".into(), json!({"text": t0("method-text"), "paper": {"text": tx("method-paper", json!({"link": REPO})), "doi": "", "url": REPO}}));
    teil.insert("validation".into(), json!(VALIDIERUNG.iter().map(|(k, q)| json!({"id": &k[4..], "text": t0(k), "source": q})).collect::<Vec<_>>()));
    teil.insert("limits".into(), json!(grenzen));
    teil.insert("references".into(), json!([
        {"id": "anno-wgs", "apa": format!("Jungwirth, P. (2026). anno-wgs: variant annotation for whole genomes (Version {}) [Computer software].", env!("CARGO_PKG_VERSION")), "url": REPO},
        lit("vep", "McLaren, W., Gil, L., Hunt, S. E., et al. (2016). The Ensembl Variant Effect Predictor. Genome Biology, 17, 122.", "10.1186/s13059-016-0974-4"),
        lit("acmg_sf", "ACMG Secondary Findings Working Group (2025). ACMG SF v3.3 list for reporting of secondary findings in clinical exome and genome sequencing: A policy statement of the American College of Medical Genetics and Genomics (ACMG). Genetics in Medicine, 27(8), 101454.", "10.1016/j.gim.2025.101454"),
        lit("clinvar", "Landrum, M. J., Lee, J. M., Benson, M., et al. (2018). ClinVar: improving access to variant interpretations and supporting evidence. Nucleic Acids Research, 46(D1), D1062–D1067.", "10.1093/nar/gkx1153"),
        lit("gnomad", "Chen, S., Francioli, L. C., Goodrich, J. K., et al. (2024). A genomic mutational constraint map using variation in 76,156 human genomes. Nature, 625, 92–100.", "10.1038/s41586-023-06045-0"),
        lit("gencode", "Frankish, A., Carbonell-Sala, S., Diekhans, M., et al. (2023). GENCODE: reference annotation for the human and mouse genomes in 2023. Nucleic Acids Research, 51(D1), D942–D949.", "10.1093/nar/gkac1071"),
        lit("mane", "Morales, J., Pujar, S., Loveland, J. E., et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature, 604, 310–315.", "10.1038/s41586-022-04558-8"),
        lit("dbsnp", "Sherry, S. T., Ward, M.-H., Kholodov, M., et al. (2001). dbSNP: the NCBI database of genetic variation. Nucleic Acids Research, 29(1), 308–311.", "10.1093/nar/29.1.308"),
    ]));
    teil.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    let koerper = serde_json::to_string(&Value::Object(teil.clone())).unwrap();
    teil.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(koerper.as_bytes())}));
    Value::Object(teil)
}

/// Kopf und letzte Zeitmarke des Protokolls neben der Ausgabe.
pub fn protokoll(praefix: &str) -> Vec<Value> {
    std::fs::read_to_string(format!("{praefix}.log.jsonl")).map(|t| t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect()).unwrap_or_default()
}

/// Alle drei Dateien zu einer annotierten VCF schreiben; gibt ihre Namen zurück.
pub fn schreiben(vcf: &str, praefix: &str, probe: Option<&str>, threads: usize, laufzeit: Option<f64>) -> std::io::Result<Vec<String>> {
    let e = funde::sammeln(vcf, probe, threads)?;
    let mut tsv = vec![];
    funde::tsv(&mut tsv, &e.funde, e.kopf.unsure)?;
    let log = protokoll(praefix);
    let kopf = log.iter().find(|x| x["kind"] == "header").cloned();
    let laufzeit = laufzeit.or_else(|| log.iter().rev().find_map(|x| x["t"].as_f64()));
    let teil = bauen(&e, &Angaben { praefix, log_kopf: kopf, laufzeit }, &tsv);
    let mut namen = vec![];
    for (endung, inhalt) in [("variants.tsv", tsv), ("report.json", (serde_json::to_string_pretty(&teil).unwrap() + "\n").into_bytes()), ("html", crate::seite::bauen(&teil, &log).into_bytes())] {
        let p = format!("{praefix}.{endung}");
        std::fs::write(&p, inhalt).map_err(|x| std::io::Error::new(x.kind(), format!("{p}: {x}")))?;
        namen.push(std::path::Path::new(&p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
    }
    Ok(namen)
}

/// `anno-wgs report <aus.vcf.gz> [--sample NAME] [--prefix P] [--threads N]`
pub fn befehl(a: &[String]) {
    let falsch = || -> ! { crate::fehler::abbruch("NW-E001", "anno-wgs report <annotated.vcf[.gz]|.bcf> [--sample NAME] [--prefix PREFIX] [--threads N]") };
    let (mut vcf, mut probe, mut praefix) = (None, None, None);
    let mut threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut i = 0;
    while i < a.len() {
        let wert = || a.get(i + 1).cloned().unwrap_or_else(|| falsch());
        match a[i].as_str() {
            "--sample" => probe = Some(wert()),
            "--prefix" => praefix = Some(wert()),
            "--threads" => threads = wert().parse().ok().filter(|&n| n > 0).unwrap_or_else(|| falsch()),
            x if x.starts_with("--") || vcf.is_some() => falsch(),
            x => {
                vcf = Some(x.to_string());
                i += 1;
                continue;
            }
        }
        i += 2;
    }
    let Some(vcf) = vcf else { falsch() };
    let praefix = praefix.or_else(|| crate::protokoll::praefix_zu(&vcf)).unwrap_or_else(|| falsch());
    match schreiben(&vcf, &praefix, probe.as_deref(), threads, None) {
        Ok(n) => eprintln!("anno-wgs: {}", n.join(", ")),
        Err(e) => crate::fehler::abbruch(crate::fehler::code_fuer(&e), &format!("{vcf}: {e}")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argumente(s: &str) -> Vec<String> {
        let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v
    }

    /// Beide Sprachen haben jeden Text mit denselben Argumenten.
    #[test]
    fn texte_vollstaendig() {
        let mut da = std::collections::HashSet::new();
        for (k, d, e) in TEXTE {
            assert!(da.insert(*k), "{k} doppelt");
            assert_eq!(argumente(d), argumente(e), "{k}");
            assert!(!d.is_empty() && !e.is_empty() && !d.contains('\n') && !e.contains('\n'));
        }
    }

    /// Jede Zahl der Validierungstexte steht in der genannten Datei.
    #[test]
    fn validierung_steht_in_den_ergebnissen() {
        for (k, datei) in VALIDIERUNG {
            let soll = std::fs::read_to_string(format!("{}/{datei}", env!("CARGO_MANIFEST_DIR"))).unwrap().replace(['.', ',', ' '], "");
            let (_, d, e) = TEXTE.iter().find(|t| t.0 == *k).unwrap();
            for t in [d, e] {
                for n in t.split(|c: char| !(c.is_ascii_digit() || c == '.' || c == ',')).map(|x| x.trim_matches(['.', ',']).replace(['.', ','], "")).filter(|x| x.len() > 3) {
                    assert!(soll.contains(&n), "{k}: {n} steht nicht in {datei}");
                }
            }
        }
    }
}
