//! anno-wgs: Varianten-Annotation (Folgen auf Transkripte, HGVS, dbSNP, ClinVar, gnomAD).

pub mod annotate;
pub mod bericht;
pub mod build;
pub mod csq;
pub mod fasta;
pub mod fehler;
pub mod funde;
pub mod haplo;
pub mod hgvs;
pub mod index;
pub mod laden;
pub mod netz;
pub mod lage;
pub mod liftover;
pub mod mcp;
pub mod mirna;
pub mod paket;
pub mod protokoll;
pub mod pruefung;
pub mod rans;
pub mod seite;
pub mod seq;
pub mod spalte;
pub mod sprache;
pub mod sv;
pub mod svpruefung;
pub mod tabelle;
pub mod tx;
pub mod zuteiler;

#[global_allocator]
static ZUTEILER: zuteiler::Zuteiler = zuteiler::Zuteiler;
