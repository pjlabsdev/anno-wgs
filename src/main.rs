//! anno-wgs: Varianten-Annotation: Folgen auf Transkripte, HGVS, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.

use anno_wgs::annotate::{run, Optionen};
use anno_wgs::csq::Regeln;

fn usage() -> ! {
    eprintln!(
        "anno-wgs {}\n\nAufruf:\n  anno-wgs annotate --gtf <gencode.gtf.gz> --fasta <ref.fa> -i <ein.vcf[.gz]|ein.bcf> -o <aus.vcf[.gz]|aus.bcf|-> [--paket <ordner>] [--gnomad <gnomad.agp>] [--clinvar <clinvar.awt>] [--rsid <rsid.awt>] [--regeln 116|105] [--threads N]\n  anno-wgs --version\n\nEingabe VCF, VCF.gz oder BCF; Ausgabe nach Endung (.bcf, .vcf.gz, sonst VCF).",
        env!("CARGO_PKG_VERSION")
    );
    std::process::exit(2);
}

fn main() {
    anno_wgs::zuteiler::vorrat_setzen();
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
                clinvar: None,
                rsid: None,
            };
            let mut paket: Option<String> = None;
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
                    "--clinvar" => o.clinvar = Some(val),
                    "--rsid" => o.rsid = Some(val),
                    "--paket" | "--pack" => paket = Some(val),
                    "--threads" => o.threads = val.parse().unwrap_or_else(|_| usage()),
                    _ => usage(),
                }
                i += 2;
            }
            // Datenpaket-Ordner: Transkripte (*.gtf.gz), gnomad.agp, clinvar.awt und rsid.awt,
            // soweit nicht einzeln angegeben.
            if let Some(d) = &paket {
                let d = std::path::Path::new(d);
                let mut gtf: Vec<String> = std::fs::read_dir(d)
                    .unwrap_or_else(|e| {
                        eprintln!("anno-wgs: Datenpaket {}: {e}", d.display());
                        std::process::exit(1)
                    })
                    .filter_map(|e| e.ok().map(|e| e.path().to_string_lossy().into_owned()))
                    .filter(|p| p.ends_with(".gtf.gz"))
                    .collect();
                gtf.sort();
                if o.gtf.is_empty() {
                    o.gtf = gtf.pop().unwrap_or_default();
                }
                for (f, ziel) in [("gnomad.agp", &mut o.gnomad), ("clinvar.awt", &mut o.clinvar), ("rsid.awt", &mut o.rsid)] {
                    if ziel.is_none() && d.join(f).is_file() {
                        *ziel = Some(d.join(f).to_string_lossy().into_owned());
                    }
                }
            }
            if o.gtf.is_empty() || o.fasta.is_empty() || o.input.is_empty() {
                usage();
            }
            let t0 = std::time::Instant::now();
            match run(&o) {
                Ok(z) => eprintln!(
                    "anno-wgs: {} Zeilen, {} Allele annotiert, {} übersprungen, {} CSQ-Einträge, {} gnomAD-Treffer, {} ClinVar-Treffer, {} rsIDs, {:.1} s",
                    z.zeilen,
                    z.allele,
                    z.uebersprungen,
                    z.eintraege,
                    z.gnomad_treffer,
                    z.clinvar_treffer,
                    z.rsid_treffer,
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
