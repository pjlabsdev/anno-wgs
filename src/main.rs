//! anno-wgs: Varianten-Annotation: Folgen auf Transkripte, HGVS, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;

fn usage() -> ! {
    eprintln!(
        "anno-wgs {}\n\nAufruf:\n  anno-wgs annotate --gtf <gencode.gtf.gz> --fasta <ref.fa> -i <ein.vcf[.gz]|ein.bcf> -o <aus.vcf[.gz]|aus.bcf|-> [--gnomad <gnomad.agp>] [--regeln 116|105] [--threads N]\n  anno-wgs --version\n\nEingabe VCF, VCF.gz oder BCF; Ausgabe nach Endung (.bcf, .vcf.gz, sonst VCF).",
        env!("CARGO_PKG_VERSION")
    );
    std::process::exit(2);
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("--version") | Some("-V") => println!("anno-wgs {}", env!("CARGO_PKG_VERSION")),
        Some("annotate") => {
            let mut o = Optionen {
                gtf: String::new(),
                fasta: String::new(),
                input: String::new(),
                output: "-".into(),
                regeln: Regeln::V116,
                threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
                gnomad: None,
            };
            let mut i = 2;
            while i < a.len() {
                let val = a.get(i + 1).cloned().unwrap_or_else(|| usage());
                match a[i].as_str() {
                    "--gtf" => o.gtf = val,
                    "--fasta" => o.fasta = val,
                    "-i" | "--input" => o.input = val,
                    "-o" | "--output" => o.output = val,
                    "--regeln" | "--rules" => {
                        o.regeln = match val.as_str() {
                            "105" => Regeln::V105,
                            "116" => Regeln::V116,
                            _ => usage(),
                        }
                    }
                    "--gnomad" => o.gnomad = Some(val),
                    "--threads" => o.threads = val.parse().unwrap_or_else(|_| usage()),
                    _ => usage(),
                }
                i += 2;
            }
            if o.gtf.is_empty() || o.fasta.is_empty() || o.input.is_empty() {
                usage();
            }
            let t0 = std::time::Instant::now();
            match run(&o) {
                Ok(z) => eprintln!(
                    "anno-wgs: {} Zeilen, {} Allele annotiert, {} übersprungen, {} CSQ-Einträge, {} gnomAD-Treffer, {:.1} s",
                    z.zeilen,
                    z.allele,
                    z.uebersprungen,
                    z.eintraege,
                    z.gnomad_treffer,
                    t0.elapsed().as_secs_f64()
                ),
                Err(e) => {
                    eprintln!("anno-wgs: Fehler: {e}");
                    std::process::exit(1);
                }
            }
        }
        _ => usage(),
    }
}
