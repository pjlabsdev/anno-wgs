//! Reife miRNA. VEP nimmt ihre Lage im Vorläufer aus der Ensembl-Datenbank; im
//! GENCODE-GTF fehlt sie. Die eingebaute Tabelle (pakete/mirna.tsv) stammt aus RefSeq,
//! das die Koordinaten von miRBase führt. `ANNO_MIRNA=0`: ohne `mature_miRNA_variant`.

use crate::build::Build;
use std::collections::HashMap;
use std::sync::OnceLock;

const TABELLE: &str = include_str!("../pakete/mirna.tsv");

/// (GRCh38?, Chromosom ohne "chr", Strang) → Abschnitte nach Beginn sortiert
type Tabelle = HashMap<(bool, &'static str, i8), Vec<(i64, i64)>>;

fn tabelle() -> &'static Tabelle {
    static T: OnceLock<Tabelle> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = Tabelle::new();
        for l in TABELLE.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            let zahl = |i: usize| f[i].parse::<i64>().expect("pakete/mirna.tsv");
            t.entry((f[0] == "38", f[1], if f[2] == "-" { -1 } else { 1 })).or_default().push((zahl(3), zahl(4)));
        }
        t
    })
}

/// Reife miRNA, die ganz im Transkript `start..=end` auf `chrom` liegen. Das Build ergibt
/// sich aus der Länge des Chromosoms; ohne bekanntes Build gibt es keine.
pub fn reife(chrom: &str, laenge: usize, strand: i8, start: i64, end: i64) -> Vec<(i64, i64)> {
    static AN: OnceLock<bool> = OnceLock::new();
    if !*AN.get_or_init(|| std::env::var("ANNO_MIRNA").map_or(true, |v| v != "0")) {
        return Vec::new();
    }
    let Ok(Some(b)) = crate::build::erkenne([(chrom, laenge as u64)]) else { return Vec::new() };
    let name = chrom.strip_prefix("chr").unwrap_or(chrom);
    let Some(v) = tabelle().get(&(b == Build::GRCh38, name, strand)) else { return Vec::new() };
    let ab = v.partition_point(|x| x.0 < start);
    v[ab..].iter().take_while(|x| x.0 <= end).filter(|x| x.1 <= end).copied().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mir155() {
        // MIR155 (ENST00000385060), chr21: 5p und 3p
        let l38 = 46_709_983;
        assert_eq!(reife("chr21", l38, 1, 25_573_980, 25_574_044), [(25_573_983, 25_574_006), (25_574_022, 25_574_043)]);
        assert!(reife("chr21", l38, -1, 25_573_980, 25_574_044).is_empty(), "anderer Strang");
        assert!(reife("chr21", 1000, 1, 25_573_980, 25_574_044).is_empty(), "unbekanntes Build");
        // dieselbe miRNA auf GRCh37
        assert_eq!(reife("21", 48_129_895, 1, 26_946_292, 26_946_356).len(), 2);
    }
}
