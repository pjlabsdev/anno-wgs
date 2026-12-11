//! anno-wgs: Varianten-Annotation (Folgen auf Transkripte, HGVS, dbSNP, ClinVar, gnomAD).

pub mod annotate;
pub mod build;
pub mod csq;
pub mod fasta;
pub mod fehler;
pub mod haplo;
pub mod hgvs;
pub mod index;
pub mod liftover;
pub mod mcp;
pub mod paket;
pub mod protokoll;
pub mod rans;
pub mod seq;
pub mod spalte;
pub mod tabelle;
pub mod tx;
pub mod zuteiler;

#[global_allocator]
static ZUTEILER: zuteiler::Zuteiler = zuteiler::Zuteiler;
