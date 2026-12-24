//! anno-wgs: Varianten-Annotation: Folgen auf Transkripte, HGVS, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;
use anno_wgs::fehler::abbruch;
use anno_wgs::protokoll::{self as pr, J};
use anno_wgs::txt;

fn usage() -> ! {
    eprintln!(
        "{}",
        txt!(
            "anno-wgs {}\n\nUsage:\n  anno-wgs annotate --pack <folder> --fasta <ref.fa> -i <in.vcf[.gz]|in.bcf> -o <out.vcf[.gz]|out.bcf|-> [--rsid <rsid.awt>] [--report] [--sample <name>]\n                    [--gtf <gencode.gtf.gz>] [--gnomad <gnomad.agp>] [--clinvar <clinvar.awt>] [--chain <grch37_to_grch38.over.chain.gz>]\n                    [--rules 116|105] [--threads N] [--log <prefix>] [--trace <chr:pos|rsID,...>]\n  anno-wgs report <annotated.vcf[.gz]|.bcf> [--sample <name>] [--prefix <prefix>] [--threads N]\n  anno-wgs pack load <folder> [--rsid] [--grch37] [--replace] [--source <url|folder>]\n  anno-wgs pack check <folder> [--rsid] [--grch37] [--quick] [--json]\n  anno-wgs pack list [--json]\n  anno-wgs pack clinvar <folder> [--source <url|clinvar.vcf.gz>]\n  anno-wgs diag <prefix>\n  anno-wgs mcp   (MCP server over stdio)\n  anno-wgs --version\n\nInput VCF, VCF.gz or BCF; output by file name (.bcf, .vcf.gz, otherwise VCF). ANNO_LANG=de: messages in German.",
            "anno-wgs {}\n\nAufruf:\n  anno-wgs annotate --pack <ordner> --fasta <ref.fa> -i <in.vcf[.gz]|in.bcf> -o <out.vcf[.gz]|out.bcf|-> [--rsid <rsid.awt>] [--report] [--sample <name>]\n                    [--gtf <gencode.gtf.gz>] [--gnomad <gnomad.agp>] [--clinvar <clinvar.awt>] [--chain <grch37_to_grch38.over.chain.gz>]\n                    [--rules 116|105] [--threads N] [--log <prefix>] [--trace <chr:pos|rsID,...>]\n  anno-wgs report <annotiert.vcf[.gz]|.bcf> [--sample <name>] [--prefix <prefix>] [--threads N]\n  anno-wgs pack load <ordner> [--rsid] [--grch37] [--replace] [--source <url|ordner>]\n  anno-wgs pack check <ordner> [--rsid] [--grch37] [--quick] [--json]\n  anno-wgs pack list [--json]\n  anno-wgs pack clinvar <ordner> [--source <url|clinvar.vcf.gz>]\n  anno-wgs diag <prefix>\n  anno-wgs mcp   (MCP-Server über stdio)\n  anno-wgs --version\n\nEingabe VCF, VCF.gz oder BCF; Ausgabe nach Endung (.bcf, .vcf.gz, sonst VCF). ANNO_LANG=en: Meldungen auf Englisch.\nDie deutschen Namen (paket laden, pruefen, liste, --paket, --regeln, --kette, --quelle, --ersetzen, --schnell) gelten ebenso.",
            env!("CARGO_PKG_VERSION")
        )
    );
    std::process::exit(2);
}

/// falscher Aufruf: Aufrufzeilen und NW-E001
fn falsch(was: &str) -> ! {
    eprintln!("{}", txt!("anno-wgs {}: run `anno-wgs` without arguments for the usage", "anno-wgs {}: siehe `anno-wgs` ohne Argumente für die Aufrufzeilen", env!("CARGO_PKG_VERSION")));
    abbruch("NW-E001", was)
}

/// Eine Eingabedatei muss da, nicht leer und kein Ordner sein.
fn pruefen(was: &str, p: &str) {
    if p == "-" {
        return;
    }
    match std::fs::metadata(p) {
        Err(e) => abbruch("NW-E010", &txt!("{was} not found: {p} ({e})", "{was} nicht gefunden: {p} ({e})")),
        Ok(m) if m.is_dir() => abbruch("NW-E012", &txt!("{was} is a folder, not a file: {p}", "{was} ist ein Ordner, keine Datei: {p}")),
        Ok(m) if m.len() == 0 => abbruch("NW-E011", &txt!("{was} is empty: {p}", "{was} ist leer: {p}")),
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
                let val = a.get(i + 1).cloned().unwrap_or_else(|| falsch(&txt!("{} without a value", "{} ohne Wert", a[i])));
                match a[i].as_str() {
                    "--gtf" => o.gtf = val,
                    "--fasta" => o.fasta = val,
                    "-i" | "--input" => o.input = val,
                    "-o" | "--output" => o.output = val,
                    "--regeln" | "--rules" => {
                        o.regeln = match val.as_str() {
                            "105" => Regeln::V105,
                            "116" => Regeln::V116,
                            _ => falsch(&txt!("--rules {val}: allowed are 116 and 105", "--regeln {val}: erlaubt sind 116 und 105")),
                        }
                    }
                    "--gnomad" => o.gnomad = Some(val),
                    "--clinvar" => o.clinvar = Some(val),
                    "--rsid" => o.rsid = Some(val),
                    "--kette" | "--chain" => o.kette = Some(val),
                    "--paket" | "--pack" => paket = Some(val),
                    "--threads" => o.threads = val.parse().ok().filter(|&n| n > 0).unwrap_or_else(|| falsch(&txt!("--threads {val}: a number from 1", "--threads {val}: eine Zahl ab 1"))),
                    "--log" => log = Some(val),
                    "--sample" => probe = Some(val),
                    "--trace" => spur.extend(val.split(',').filter(|x| !x.is_empty()).map(String::from)),
                    x => falsch(&txt!("unknown option {x}", "unbekannte Option {x}")),
                }
                i += 2;
            }
            // Datenpaket-Ordner: Transkripte (*.gtf.gz), gnomad.agp, clinvar.awt und rsid.awt,
            // soweit nicht einzeln angegeben.
            let mut paket_wahl: Vec<(String, String)> = vec![];
            if let Some(d) = &paket {
                let d = std::path::Path::new(d);
                if d.is_file() {
                    abbruch("NW-E012", &txt!("--pack expects the pack folder, not a file: {}", "--paket erwartet den Paketordner, nicht eine Datei: {}", d.display()));
                }
                let mut gtf: Vec<String> = std::fs::read_dir(d)
                    .unwrap_or_else(|e| abbruch("NW-E010", &txt!("data pack {}: {e}", "Datenpaket {}: {e}", d.display())))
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
                    o.gtf = gtf.pop().unwrap_or_else(|| abbruch("NW-E013", &txt!("no transcript file *.gtf.gz for {bn} in {}", "keine Transkriptdatei *.gtf.gz für {bn} in {}", d.display())));
                    paket_wahl.push(("transcripts".into(), if n > 1 { format!("{n} *.gtf.gz for {bn} in the folder, last by name taken") } else { format!("only *.gtf.gz for {bn} in the folder") }));
                } else {
                    paket_wahl.push(("transcripts".into(), "given with --gtf".into()));
                }
                for (f, ziel) in [("gnomad.agp", &mut o.gnomad), ("clinvar.awt", &mut o.clinvar), ("rsid.awt", &mut o.rsid), ("grch37_to_grch38.over.chain.gz", &mut o.kette)] {
                    if ziel.is_some() {
                        paket_wahl.push((f.into(), "given on its own".into()));
                    } else if d.join(f).is_file() {
                        *ziel = Some(d.join(f).to_string_lossy().into_owned());
                        paket_wahl.push((f.into(), "found in the pack folder".into()));
                    } else if f.ends_with(".chain.gz") {
                        paket_wahl.push((f.into(), "not in the pack folder (needed only for GRCh37 with gnomAD, ClinVar or rsIDs)".into()));
                    } else {
                        paket_wahl.push((f.into(), "not in the pack folder, its columns are left out".into()));
                    }
                }
            }
            if o.gtf.is_empty() || o.fasta.is_empty() || o.input.is_empty() {
                falsch(&txt!("--gtf (or --pack), --fasta and -i are required", "--gtf (oder --paket), --fasta und -i sind nötig"));
            }
            if anno_wgs::annotate::gleiche_datei(&o.input, &o.output) {
                abbruch("NW-E022", &txt!("output and input are the same file: {}", "Ausgabe und Eingabe sind dieselbe Datei: {}", o.input));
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
                falsch(&txt!("--report needs an output file (-o), not standard output", "--report braucht eine Ausgabedatei (-o), nicht die Standardausgabe"));
            }
            if o.output != "-" {
                let ordner = std::path::Path::new(&o.output).parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(std::path::Path::new("."));
                if !ordner.is_dir() {
                    abbruch("NW-E020", &txt!("output folder does not exist: {}", "Ausgabeordner fehlt: {}", ordner.display()));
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
                pr::entscheidung("pack", was, if grund.starts_with("not ") { "skipped" } else { "used" }, grund, J::o(vec![]));
            }
            let t0 = std::time::Instant::now();
            match run(&o) {
                Ok(z) => {
                    if z.zeilen != z.zeilen_aus {
                        pr::warnung("annotate", &format!("{} lines read, but {} written", z.zeilen, z.zeilen_aus));
                    }
                    for h in z.hinweise() {
                        pr::warnung("annotate", &h);
                        eprintln!("{}", txt!("anno-wgs: warning: {h}", "anno-wgs: Warnung: {h}"));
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
                            Err(e) => abbruch(anno_wgs::fehler::code_fuer(&e), &txt!("report: {e}", "Bericht: {e}")),
                        }
                    }
                    pr::schluss(true, aus);
                    eprintln!(
                        "{}",
                        txt!(
                            "anno-wgs: {} lines, {} alleles annotated, {} skipped, {} CSQ entries, {} gnomAD hits, {} ClinVar hits, {} rsIDs, {:.1} s",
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
                    );
                }
                Err(e) => abbruch(anno_wgs::fehler::code_fuer(&e), &e.to_string()),
            }
        }
        _ => usage(),
    }
}
