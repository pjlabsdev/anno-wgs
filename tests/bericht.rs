//! `anno-wgs report`: Funde, ACMG-Regeln, Genotyp-Belege und Auswahl des Transkripts an
//! einer kleinen, von Hand geschriebenen annotierten VCF.

use serde_json::Value;
use std::collections::HashMap;
use std::process::Command;

const CSQ: &str = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position|Amino_acids|Codons|ALLELE_NUM|DISTANCE|STRAND|FLAGS|VARIANT_CLASS|HGVSg|CANONICAL|MANE_SELECT|MANE_PLUS_CLINICAL|ENSP";

/// Ein CSQ-Eintrag: Folge, Wirkung, Gen, Biotyp, c., p., Allelnummer, Abstand, MANE.
#[allow(clippy::too_many_arguments)]
fn csq(folge: &str, wirkung: &str, gen: &str, biotyp: &str, c: &str, p: &str, nr: u32, abstand: &str, mane: bool) -> String {
    let t = format!("ENST_{gen}");
    let voll = |x: &str| if x.is_empty() { String::new() } else { format!("{t}:{x}") };
    format!("X|{folge}|{wirkung}|{gen}|ENSG_{gen}|Transcript|{t}|{biotyp}|||{}|{}||||||{nr}|{abstand}|1||SNV|NC_1:g.1A>G|{}|{}||", voll(c), voll(p), if mane { "YES" } else { "" }, if mane { &t } else { "" })
}

fn lauf(name: &str, kopf: &str, zeilen: &[String]) -> (Value, Vec<HashMap<String, String>>, String) {
    let d = std::env::temp_dir().join(format!("anno-bericht-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let vcf = d.join("aus.vcf");
    let info = |i: &str, n: &str| format!("##INFO=<ID={i},Number={n},Type=String,Description=\"x\">\n");
    let mut t = format!("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"y. Format: {CSQ}\">\n");
    for i in ["gnomAD_AF", "gnomAD_AF_afr", "ClinVar_ID", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN"] {
        t += &info(i, "A");
    }
    t += &format!("{kopf}\n{}\n", zeilen.join("\n"));
    std::fs::write(&vcf, t).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_anno-wgs")).arg("report").arg(&vcf).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let teil: Value = serde_json::from_str(&std::fs::read_to_string(d.join("aus.report.json")).unwrap()).unwrap();
    let tsv = std::fs::read_to_string(d.join("aus.variants.tsv")).unwrap();
    let html = std::fs::read_to_string(d.join("aus.html")).unwrap();
    let mut z = tsv.lines().map(|l| l.split('\t').map(String::from).collect::<Vec<_>>());
    let k = z.next().unwrap();
    let v = z.map(|w| k.iter().cloned().zip(w).collect()).collect();
    std::fs::remove_dir_all(&d).unwrap();
    (teil, v, html)
}

fn zeile(pos: u32, alt: &str, csq: &str, dazu: &str, gt: &str) -> String {
    format!("chr1\t{pos}\t.\tA\t{alt}\t50\tPASS\tCSQ={csq}{dazu}\tGT:DP:GQ:AD\t{gt}")
}

const PROBE: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1";
const PATH2: &str = ";ClinVar_ID=1;ClinVar_CLNSIG=Pathogenic;ClinVar_CLNREVSTAT=criteria_provided%2C_multiple_submitters%2C_no_conflicts;ClinVar_CLNDN=Krankheit_A|not_provided";

#[test]
fn funde_und_acmg_regeln() {
    // FLAGS nennt eine Spleißstelle in gleichwertiger Lage.
    let lage = |gen: &str| csq("splice_polypyrimidine_tract_variant&intron_variant", "LOW", gen, "protein_coding", "c.5-9del", "", 1, "", true).replace("|1||SNV|", "|1|splice_shifted|deletion|");
    let m = |gen: &str, p: &str| csq("missense_variant", "MODERATE", gen, "protein_coding", "c.1A>G", p, 1, "", true);
    let stopp = |gen: &str| csq("stop_gained", "HIGH", gen, "protein_coding", "c.4C>T", "p.Gln2Ter", 1, "", true);
    let het = "0/1:30:99:15,15";
    let (t, v, html) = lauf(
        "regeln",
        PROBE,
        &[
            zeile(10, "G", &stopp("BRCA1"), PATH2, het),
            zeile(20, "G", &m("MUTYH", "p.Tyr179Cys"), PATH2, het),
            zeile(30, "G", &m("ATP7B", "p.His1069Gln"), PATH2, "1/1:30:99:0,30"),
            zeile(40, "G", &m("HFE", "p.Cys282Tyr"), PATH2, het),
            zeile(41, "G", &m("HFE", "p.His63Asp"), PATH2, "1/1:30:99:0,30"),
            zeile(50, "G", &m("TTN", "p.Ala2Val"), PATH2, het),
            zeile(51, "G", &stopp("APOB"), PATH2, het),
            zeile(60, "G", &m("CASQ2", "p.Ala2Val"), PATH2, het),
            zeile(61, "G", &m("CASQ2", "p.Ala9Val"), PATH2, het),
            // schwach belegt, häufig, nicht getragen, nur widersprüchlich
            zeile(70, "G", &stopp("GENA"), ";gnomAD_AF=0.001;gnomAD_AF_afr=0.002", "0/1:30:99:28,2"),
            zeile(71, "G", &stopp("GENB"), ";gnomAD_AF=0.001;gnomAD_AF_afr=0.02", het),
            zeile(72, "G", &stopp("GENC"), PATH2, "0/0:30:99:30,0"),
            zeile(73, "G", &csq("intron_variant", "MODIFIER", "GEND", "protein_coding", "c.5+9A>G", "", 1, "", true), ";ClinVar_CLNSIG=Conflicting_classifications_of_pathogenicity", het),
            // selten, häufig
            zeile(80, "G", &lage("GENE"), "", het),
            zeile(81, "G", &lage("GENF"), ";gnomAD_AF=0.2;gnomAD_AF_afr=0.2", het),
        ],
    );
    let acmg: Vec<(&str, &str)> = v.iter().filter(|z| z["category"].starts_with("clinvar_plp")).map(|z| (z["pos"].as_str(), z["acmg_sf"].as_str())).collect();
    assert_eq!(
        acmg,
        [("10", "yes"), ("20", "carrier"), ("30", "yes"), ("40", "carrier"), ("41", "."), ("50", "."), ("51", "."), ("60", "two_variants_phase_unknown"), ("61", "two_variants_phase_unknown")]
    );
    assert_eq!(v[0]["clinvar_stars"], "2");
    assert_eq!(v[0]["clinvar_conditions"], "Krankheit A");
    let a = v.iter().find(|z| z["gene"] == "GENA").unwrap();
    assert_eq!((a["category"].as_str(), a["well_supported"].as_str()), ("rare_high", "no"));
    assert!(!v.iter().any(|z| ["GENB", "GENC", "GEND", "GENF"].contains(&z["gene"].as_str())));
    assert_eq!(v.iter().find(|z| z["gene"] == "GENE").unwrap()["category"], "rare_splice_shifted");
    assert!(t["findings"].as_array().unwrap().iter().any(|x| x["id"] == "splice_shifted"));

    // Teil: Prüfsumme, jeder Schlüssel in beiden Sprachen, Tabellen
    let mut koerper = t.clone();
    let summe = koerper.as_object_mut().unwrap().remove("checksum").unwrap();
    assert_eq!(summe["value"], anno_wgs::bericht::crc(serde_json::to_string(&koerper).unwrap().as_bytes()));
    fn schluessel(v: &Value, aus: &mut Vec<Value>) {
        match v {
            Value::Object(m) if m.get("key").is_some_and(|k| k.is_string()) => aus.push(v.clone()),
            Value::Object(m) => m.iter().filter(|(k, _)| *k != "messages").for_each(|(_, x)| schluessel(x, aus)),
            Value::Array(a) => a.iter().for_each(|x| schluessel(x, aus)),
            _ => {}
        }
    }
    let mut s = vec![];
    schluessel(&t, &mut s);
    assert!(s.len() > 50);
    for x in &s {
        for l in ["de", "en"] {
            let text = anno_wgs::bericht::aufloesen(t["messages"][l].as_str().unwrap(), x);
            assert!(!text.contains("{ $") && !text.starts_with('['), "{text}");
        }
    }
    let tabelle = |id: &str| t["results"].as_array().unwrap().iter().find(|r| r["id"] == id).unwrap().clone();
    assert_eq!(tabelle("acmg")["total"], 6);
    assert_eq!(tabelle("clinvar")["total"], 3);
    assert_eq!(tabelle("high")["total"], 1);
    assert_eq!(tabelle("acmg")["rows"][0][0], "ATP7B");
    assert_eq!(t["head"]["sample"], "P1");
    assert!(html.contains("p.Tyr179Cys") && html.contains("id=\"L-de\"") && !html.contains("{ $"));
}

/// Die gemeinsame Folge (HCSQ) entscheidet, ob eine Variante als schwer wirkend gilt.
#[test]
fn gemeinsame_folge_gilt() {
    let fs = |gen: &str| csq("frameshift_variant", "HIGH", gen, "protein_coding", "c.4del", "p.Gln2ArgfsTer9", 1, "", true);
    let m = |gen: &str| csq("missense_variant", "MODERATE", gen, "protein_coding", "c.4C>T", "p.Gln2Arg", 1, "", true);
    let h = |gen: &str, hap: &[u32], folge: &str| {
        format!(";HCSQ={}", hap.iter().map(|x| format!("ENST_{gen}|1|{x}|10&20|a/c|Q/R|{folge}|ENSP:p.Gln2Arg")).collect::<Vec<_>>().join(","))
    };
    let (het, hom) = ("0|1:30:99:15,15", "1|1:30:99:0,30");
    let (_, v, _) = lauf(
        "gemeinsam",
        PROBE,
        &[
            zeile(10, "G", &fs("GENA"), &h("GENA", &[2], "missense_variant"), het),
            zeile(20, "G", &fs("GENB"), &h("GENB", &[1, 2], "inframe_deletion"), hom),
            // nur eine von zwei Kopien hat den Partner, Angabe für ein anderes Transkript, keine Angabe
            zeile(30, "G", &fs("GENC"), &h("GENC", &[1], "missense_variant"), hom),
            zeile(40, "G", &fs("GEND"), &h("GENX", &[2], "missense_variant"), het),
            zeile(50, "G", &fs("GENE"), "", het),
            // einzeln mäßig, gemeinsam ein Stopp
            zeile(60, "G", &m("GENF"), &h("GENF", &[2], "stop_gained"), het),
        ],
    );
    let art: Vec<(&str, &str)> = v.iter().map(|z| (z["gene"].as_str(), z["category"].as_str())).collect();
    for (gen, soll) in [("GENA", "rare_moderate"), ("GENB", "rare_moderate"), ("GENC", "rare_high"), ("GEND", "rare_high"), ("GENE", "rare_high"), ("GENF", "rare_high")] {
        assert!(art.contains(&(gen, soll)), "{gen}: {art:?}");
    }
}

/// Zwei Allele an einer Stelle, je eigene Folge; Promotor eines Gens im Intron eines
/// unbenannten lncRNA; VCF ohne Probe.
#[test]
fn allele_transkript_und_ohne_probe() {
    let zwei = [csq("missense_variant", "MODERATE", "GENA", "protein_coding", "c.1A>G", "p.Ala1Val", 1, "", true), csq("stop_gained", "HIGH", "GENA", "protein_coding", "c.1A>T", "p.Ala1Ter", 2, "", true)].join(",");
    let promotor = [
        csq("intron_variant&non_coding_transcript_variant", "MODIFIER", "ENSG00000298932", "lncRNA", "n.5+1A>G", "", 1, "", true),
        csq("upstream_gene_variant", "MODIFIER", "HBD", "protein_coding", "", "", 1, "4000", true),
        csq("upstream_gene_variant", "MODIFIER", "HBB", "protein_coding", "", "", 1, "30", true),
    ]
    .join(",");
    let (_, v, _) = lauf("allele", PROBE, &[zeile(10, "G,T", &zwei, "", "0/2:30:99:15,0,15"), zeile(20, "G", &promotor, PATH2, "1:30:99:0,30")]);
    assert_eq!(v.len(), 2);
    assert_eq!((v[0]["alt"].as_str(), v[0]["hgvsp"].as_str(), v[0]["alt_reads"].as_str()), ("T", "p.Ala1Ter", "15"));
    assert_eq!((v[1]["gene"].as_str(), v[1]["zygosity"].as_str()), ("HBB", "hemi"));
    let ohne = format!("chr1\t10\t.\tA\tG,T\t.\t.\tCSQ={zwei}");
    let (t, v, _) = lauf("ohne", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", &[ohne]);
    assert_eq!(v.len(), 2);
    assert!(v.iter().all(|z| z["zygosity"] == "unknown" && z["well_supported"] == "no"));
    assert!(t["limits"].as_array().unwrap().iter().any(|l| l["text"]["key"] == "limit-nosample"));
}

/// Unsicher laut Caller (INFO/UNSURE): markiert, gezählt, nie als sicher; ohne die Angabe im
/// Kopf der VCF bleibt alles wie zuvor.
#[test]
fn unsicher_laut_caller() {
    let stopp = |gen: &str| csq("stop_gained", "HIGH", gen, "protein_coding", "c.4C>T", "p.Gln2Ter", 1, "", true);
    let het = "0/1:30:99:15,15";
    let zeilen = [
        zeile(10, "G", &stopp("BRCA1"), &format!("{PATH2};UNSURE;DOUBT=SHARE"), het),
        zeile(20, "G", &stopp("BRCA2"), PATH2, het),
        zeile(30, "G", &stopp("GENA"), ";UNSURE", het),
        zeile(40, "G", &stopp("GENB"), "", het),
    ];
    let kopf = format!("##INFO=<ID=UNSURE,Number=0,Type=Flag,Description=\"x\">\n##INFO=<ID=DOUBT,Number=1,Type=String,Description=\"x\">\n{PROBE}");
    let (t, v, html) = lauf("unsicher", &kopf, &zeilen);
    let sp = |k: &str| v.iter().map(|z| z[k].clone()).collect::<Vec<_>>();
    assert_eq!(sp("caller_unsure"), ["yes", "no", "yes", "no"]);
    assert_eq!(sp("caller_doubt"), ["SHARE", ".", ".", "."]);
    let aussage = |t: &Value, id: &str| {
        let a = t["findings"].as_array().unwrap().iter().find(|a| a["id"] == id).unwrap().clone();
        (anno_wgs::bericht::aufloesen(t["messages"]["de"].as_str().unwrap(), &a["text"]), a["certainty"]["level"].as_str().unwrap().to_string())
    };
    let (s, stufe) = aussage(&t, "acmg_BRCA1_10");
    assert!(s.contains("(unsicher)") && s.ends_with("weniger Reads mit der Variante, als zu einer Kopie passt"), "{s}");
    assert_eq!(stufe, "none");
    let (s, stufe) = aussage(&t, "acmg_BRCA2_20");
    assert!(!s.contains("unsicher"), "{s}");
    assert_eq!(stufe, "certain");
    for id in ["clinvar", "high"] {
        assert!(aussage(&t, id).0.ends_with("Als unsicher gemeldet vom Variantencaller: 1"), "{id}");
    }
    assert!(html.contains("(unsure)"));

    let (t, v, _) = lauf("ohne-unsicher", PROBE, &zeilen);
    assert!(v.iter().all(|z| !z.contains_key("caller_unsure")));
    assert_eq!(aussage(&t, "acmg_BRCA1_10").1, "certain");
}
