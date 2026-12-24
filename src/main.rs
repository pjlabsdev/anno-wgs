//! anno-wgs: Varianten-Annotation: Folgen auf Transkripte, HGVS, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::fehler::abbruch;
use anno_wgs::protokoll::{self as pr, J};

fn usage() -> ! {
    eprintln!(
        "anno-wgs {}\n\nAufruf:\n  anno-wgs annotate --gtf <gencode.gtf.gz> --fasta <ref.fa> -i <ein.vcf[.gz]|ein.bcf> -o <aus.vcf[.gz]|aus.bcf|-> [--paket <ordner>] [--gnomad <gnomad.agp>] [--clinvar <clinvar.awt>] [--rsid <rsid.awt>] [--kette <grch37_to_grch38.over.chain.gz>] [--regeln 116|105] [--threads N] [--log <prefix>] [--trace <chr:pos|rsID,...>] [--report] [--sample <name>]\n  anno-wgs report <annotiert.vcf[.gz]|.bcf> [--sample <name>] [--prefix <prefix>] [--threads N]\n  anno-wgs paket laden <ordner> [--rsid] [--grch37] [--ersetzen] [--quelle <url|ordner>]\n  anno-wgs paket pruefen <ordner> [--rsid] [--grch37] [--schnell] [--json]\n  anno-wgs paket liste [--json]\n  anno-wgs paket clinvar <ordner> [--quelle <url|clinvar.vcf.gz>]\n  anno-wgs diag <prefix>\n  anno-wgs mcp   (MCP-Server über stdio)\n  anno-wgs --version\n\nEingabe VCF, VCF.gz oder BCF; Ausgabe nach Endung (.bcf, .vcf.gz, sonst VCF).",
        env!("CARGO_PKG_VERSION")
    );
    std::process::exit(2);
}

/// falscher Aufruf: Aufrufzeilen und NW-E001
fn falsch(was: &str) -> ! {
    eprintln!("anno-wgs {}: siehe `anno-wgs` ohne Argumente für die Aufrufzeilen", env!("CARGO_PKG_VERSION"));
    abbruch("NW-E001", was)
}

/// Eine Eingabedatei muss da, nicht leer und kein Ordner sein.
fn pruefen(was: &str, p: &str) {
    if p == "-" {
        return;
    }
    match std::fs::metadata(p) {
        Err(e) => abbruch("NW-E010", &format!("{was} nicht gefunden: {p} ({e})")),
        Ok(m) if m.is_dir() => abbruch("NW-E012", &format!("{was} ist ein Ordner, keine Datei: {p}")),
        Ok(m) if m.len() == 0 => abbruch("NW-E011", &format!("{was} ist leer: {p}")),
        Ok(_) => {}
    }
}

fn main() {
    anno_wgs::zuteiler::vorrat_setzen();
    anno_wgs::fehler::panik_haken();
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("--version") | Some("-V") => println!("anno-wgs {} ({})", env!("CARGO_PKG_VERSION"), pr::commit()),
        Some("diag") => pr::diag(&a[2..]),
        Some("mcp") => anno_wgs::mcp::run(),
        Some("report") => anno_wgs::bericht::befehl(&a[2..]),
        Some("paket" | "pack") => anno_wgs::laden::befehl(&a[2..]),
        Some("annotate") => {
            let mut o = Optionen {
                gtf: String::new(),
                fasta: String::new(),
                input: String::new(),
                output: "-".into(),
                regeln: Regeln::V116,
                threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
                gnomad: None,
                clinvar: None,
                rsid: None,
                kette: None,
            };
            let mut paket: Option<String> = None;
            let mut log: Option<String> = None;
            let mut spur: Vec<String> = std::env::var("ANNO_TRACE").map(|v| v.split(',').filter(|x| !x.is_empty()).map(String::from).collect()).unwrap_or_default();
            let mut i = 2;
            let (mut bericht, mut probe) = (false, None);
            while i < a.len() {
                if a[i] == "--report" {
                    bericht = true;
                    i += 1;
                    continue;
                }
                let val = a.get(i + 1).cloned().unwrap_or_else(|| falsch(&format!("{} ohne Wert", a[i])));
                match a[i].as_str() {
                    "--gtf" => o.gtf = val,
                    "--fasta" => o.fasta = val,
                    "-i" | "--input" => o.input = val,
                    "-o" | "--output" => o.output = val,
                    "--regeln" | "--rules" => {
                        o.regeln = match val.as_str() {
                            "105" => Regeln::V105,
                            "116" => Regeln::V116,
                            _ => falsch(&format!("--regeln {val}: erlaubt sind 116 und 105")),
                        }
                    }
                    "--gnomad" => o.gnomad = Some(val),
                    "--clinvar" => o.clinvar = Some(val),
                    "--rsid" => o.rsid = Some(val),
                    "--kette" | "--chain" => o.kette = Some(val),
                    "--paket" | "--pack" => paket = Some(val),
                    "--threads" => o.threads = val.parse().ok().filter(|&n| n > 0).unwrap_or_else(|| falsch(&format!("--threads {val}: eine Zahl ab 1"))),
                    "--log" => log = Some(val),
                    "--sample" => probe = Some(val),
                    "--trace" => spur.extend(val.split(',').filter(|x| !x.is_empty()).map(String::from)),
                    x => falsch(&format!("unbekannte Option {x}")),
                }
                i += 2;
            }
            // Datenpaket-Ordner: Transkripte (*.gtf.gz), gnomad.agp, clinvar.awt und rsid.awt,
            // soweit nicht einzeln angegeben.
            let mut paket_wahl: Vec<(String, String)> = vec![];
            if let Some(d) = &paket {
                let d = std::path::Path::new(d);
                if d.is_file() {
                    abbruch("NW-E012", &format!("--paket erwartet den Paketordner, nicht eine Datei: {}", d.display()));
                }
                let mut gtf: Vec<String> = std::fs::read_dir(d)
                    .unwrap_or_else(|e| abbruch("NW-E010", &format!("Datenpaket {}: {e}", d.display())))
                    .filter_map(|e| e.ok().map(|e| e.path().to_string_lossy().into_owned()))
                    .filter(|p| p.ends_with(".gtf.gz"))
                    .collect();
                gtf.sort();
                // Transkripte zum Build der Referenz: GRCh37-Dateien (GENCODE v19 oder
                // Name mit grch37) nur für GRCh37, die übrigen nur für GRCh38.
                let b37 = !o.fasta.is_empty()
                    && anno_wgs::fasta::Fasta::open(std::path::Path::new(&o.fasta))
                        .ok()
                        .and_then(|fa| anno_wgs::build::erkenne(fa.contigs()).ok().flatten())
                        == Some(anno_wgs::build::Build::GRCh37)
                    && anno_wgs::build::schalter();
                let ist37 = |p: &str| {
                    let n = std::path::Path::new(p).file_name().map(|x| x.to_string_lossy().to_lowercase()).unwrap_or_default();
                    n.contains("gencode.v19.") || n.contains("grch37")
                };
                gtf.retain(|p| ist37(p) == b37);
                if o.gtf.is_empty() {
                    let n = gtf.len();
                    let bn = if b37 { "GRCh37" } else { "GRCh38" };
                    o.gtf = gtf.pop().unwrap_or_else(|| abbruch("NW-E013", &format!("keine Transkriptdatei *.gtf.gz für {bn} in {}", d.display())));
                    paket_wahl.push(("transcripts".into(), if n > 1 { format!("{n} *.gtf.gz für {bn} im Ordner, die nach Namen letzte gewählt") } else { format!("einzige *.gtf.gz für {bn} im Ordner") }));
                } else {
                    paket_wahl.push(("transcripts".into(), "mit --gtf angegeben".into()));
                }
                for (f, ziel) in [("gnomad.agp", &mut o.gnomad), ("clinvar.awt", &mut o.clinvar), ("rsid.awt", &mut o.rsid), ("grch37_to_grch38.over.chain.gz", &mut o.kette)] {
                    if ziel.is_some() {
                        paket_wahl.push((f.into(), "einzeln angegeben".into()));
                    } else if d.join(f).is_file() {
                        *ziel = Some(d.join(f).to_string_lossy().into_owned());
                        paket_wahl.push((f.into(), "im Paketordner gefunden".into()));
                    } else if f.ends_with(".chain.gz") {
                        paket_wahl.push((f.into(), "nicht im Paketordner (nur für GRCh37 mit gnomAD, ClinVar oder rsIDs nötig)".into()));
                    } else {
                        paket_wahl.push((f.into(), "nicht im Paketordner, Spalten entfallen".into()));
                    }
                }
            }
            if o.gtf.is_empty() || o.fasta.is_empty() || o.input.is_empty() {
                falsch("--gtf (oder --paket), --fasta und -i sind nötig");
            }
            let mut eingaben: Vec<(&str, String)> = vec![("input", o.input.clone()), ("transcripts", o.gtf.clone()), ("reference", o.fasta.clone())];
            if let Some(k) = &o.kette {
                eingaben.push(("chain", k.clone()));
            }
            for (r, p) in [("gnomad", &o.gnomad), ("clinvar", &o.clinvar), ("rsid", &o.rsid)] {
                if let Some(p) = p {
                    eingaben.push((r, p.clone()));
                    // die seltenen Blöcke liegen daneben (Zweiteilung)
                    let s = format!("{p}.selten");
                    if std::path::Path::new(&s).is_file() {
                        eingaben.push((r, s));
                    }
                }
            }
            for (r, p) in &eingaben {
                pruefen(r, p);
            }
            if bericht && o.output == "-" {
                falsch("--report braucht eine Ausgabedatei (-o), nicht die Standardausgabe");
            }
            if o.output != "-" {
                let ordner = std::path::Path::new(&o.output).parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(std::path::Path::new("."));
                if !ordner.is_dir() {
                    abbruch("NW-E020", &format!("Ausgabeordner fehlt: {}", ordner.display()));
                }
            }
            let praefix = if pr::schalter() { log.clone().or_else(|| pr::praefix_zu(&o.output)) } else { None };
            if let Some(p) = &praefix {
                if let Err(e) = pr::start(p) {
                    abbruch("NW-E020", &format!("{p}.log.jsonl: {e}"));
                }
            }
            pr::spur_setzen(spur.clone());
            let regeln = match o.regeln {
                Regeln::V105 => "105",
                Regeln::V116 => "116",
            };
            pr::kopf(
                "annotate",
                &a,
                J::o(vec![
                    ("rules", J::s(regeln)),
                    ("threads", J::U(o.threads as u64)),
                    ("output", J::s(std::path::Path::new(&o.output).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_else(|| o.output.clone()))),
                    ("pack_folder", J::B(paket.is_some())),
                    ("gnomad", J::B(o.gnomad.is_some())),
                    ("clinvar", J::B(o.clinvar.is_some())),
                    ("rsid", J::B(o.rsid.is_some())),
                    ("data", J::A([Some(&o.gtf), o.gnomad.as_ref(), o.clinvar.as_ref(), o.rsid.as_ref(), o.kette.as_ref()].into_iter().flatten().map(|p| anno_wgs::laden::stand(p)).collect())),
                    ("report", J::B(bericht)),
                    ("trace", J::A(spur.iter().map(J::s).collect())),
                ]),
                &eingaben.iter().map(|(r, p)| (*r, p.as_str())).collect::<Vec<_>>(),
            );
            for (was, grund) in &paket_wahl {
                pr::entscheidung("pack", was, if grund.starts_with("nicht") { "skipped" } else { "used" }, grund, J::o(vec![]));
            }
            let t0 = std::time::Instant::now();
            match run(&o) {
                Ok(z) => {
                    if z.zeilen != z.zeilen_aus {
                        pr::warnung("annotate", &format!("{} Zeilen gelesen, aber {} geschrieben", z.zeilen, z.zeilen_aus));
                    }
                    let mut aus = vec![];
                    if o.output != "-" {
                        aus.push(std::path::Path::new(&o.output).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default());
                    }
                    if let Some(p) = &praefix {
                        let n = std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
                        aus.push(format!("{n}.log.jsonl"));
                        aus.push(format!("{n}.log.txt"));
                    }
                    if bericht {
                        let p = log.clone().or_else(|| pr::praefix_zu(&o.output)).unwrap_or_default();
                        let s = pr::beginn("report");
                        match anno_wgs::bericht::schreiben(&o.output, &p, probe.as_deref(), o.threads, Some(pr::sek())) {
                            Ok(n) => {
                                s.ende(J::o(vec![]));
                                aus.extend(n);
                            }
                            Err(e) => abbruch(anno_wgs::fehler::code_fuer(&e), &format!("Bericht: {e}")),
                        }
                    }
                    pr::schluss(true, aus);
                    eprintln!(
                    "anno-wgs: {} Zeilen, {} Allele annotiert, {} übersprungen, {} CSQ-Einträge, {} gnomAD-Treffer, {} ClinVar-Treffer, {} rsIDs, {:.1} s",
                    z.zeilen,
                    z.allele,
                    z.uebersprungen,
                    z.eintraege,
                    z.gnomad_treffer,
                    z.clinvar_treffer,
                    z.rsid_treffer,
                    t0.elapsed().as_secs_f64()
                    )
                }
                Err(e) => abbruch(anno_wgs::fehler::code_fuer(&e), &e.to_string()),
            }
        }
        _ => usage(),
    }
}
