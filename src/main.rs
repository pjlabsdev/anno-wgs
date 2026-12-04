//! anno-wgs: Varianten-Annotation: Folgen auf Transkripte, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.
//!
//! Grundgerüst. Die Verfahren entstehen zuerst in Genome 4 (pjlabsdev/Genome4)
//! und werden hierher ausgegliedert, sobald sie gegen ihr Original gemessen sind.

fn main() {
    let arg = std::env::args().nth(1);
    match arg.as_deref() {
        Some("--version") | Some("-V") => println!("anno-wgs {}", env!("CARGO_PKG_VERSION")),
        _ => {
            println!("anno-wgs {}: Varianten-Annotation: Folgen auf Transkripte, dbSNP, ClinVar und gnomAD-Häufigkeiten, lokal ohne Netz.", env!("CARGO_PKG_VERSION"));
            println!("Noch in Entwicklung, siehe README.");
        }
    }
}
