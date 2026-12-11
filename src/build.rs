//! Genome-Build der Eingaben prüfen. anno-wgs annotiert nur GRCh38: GENCODE-Transkripte, gnomAD,
//! ClinVar und die RefSeq-Kennungen für HGVSg gelten für GRCh38. Eine VCF oder FASTA auf GRCh37
//! (hs37d5, hg19) oder einem anderen Build würde sonst ohne Warnung an falschen Stellen annotiert.
//! Erkannt wird an den Längen der Hauptchromosomen (Namen mit und ohne "chr"); Contigs ohne Länge
//! und andere Contigs (ALT, Decoy, chrM) zählen nicht. ANNO_BUILD_PRUEFEN=0 schaltet die Prüfung ab.

/// Längen der Hauptchromosomen 1-22, X, Y: (Name ohne "chr", GRCh38, GRCh37)
const LAENGEN: [(&str, u64, u64); 24] = [
    ("1", 248_956_422, 249_250_621),
    ("2", 242_193_529, 243_199_373),
    ("3", 198_295_559, 198_022_430),
    ("4", 190_214_555, 191_154_276),
    ("5", 181_538_259, 180_915_260),
    ("6", 170_805_979, 171_115_067),
    ("7", 159_345_973, 159_138_663),
    ("8", 145_138_636, 146_364_022),
    ("9", 138_394_717, 141_213_431),
    ("10", 133_797_422, 135_534_747),
    ("11", 135_086_622, 135_006_516),
    ("12", 133_275_309, 133_851_895),
    ("13", 114_364_328, 115_169_878),
    ("14", 107_043_718, 107_349_540),
    ("15", 101_991_189, 102_531_392),
    ("16", 90_338_345, 90_354_753),
    ("17", 83_257_441, 81_195_210),
    ("18", 80_373_285, 78_077_248),
    ("19", 58_617_616, 59_128_983),
    ("20", 64_444_167, 63_025_520),
    ("21", 46_709_983, 48_129_895),
    ("22", 50_818_468, 51_304_566),
    ("X", 156_040_895, 155_270_560),
    ("Y", 57_227_415, 59_373_566),
];

fn schalter() -> bool {
    std::env::var("ANNO_BUILD_PRUEFEN").map(|v| v != "0").unwrap_or(true)
}

/// erstes Hauptchromosom, dessen Länge nicht GRCh38 ist, als Fehlertext; None: alles GRCh38 oder
/// keine Länge bekannt
pub fn abweichung<'a>(contigs: impl IntoIterator<Item = (&'a str, u64)>) -> Option<String> {
    for (name, len) in contigs {
        let n = name.strip_prefix("chr").unwrap_or(name);
        let Some(&(_, l38, l37)) = LAENGEN.iter().find(|x| x.0 == n) else { continue };
        if len == l38 {
            continue;
        }
        return Some(if len == l37 {
            format!("{name} hat {len} bp wie in GRCh37 (hs37d5, hg19), GRCh38 hat {l38} bp")
        } else {
            format!("{name} hat {len} bp, weder GRCh38 ({l38}) noch GRCh37 ({l37}): anderes Build")
        });
    }
    None
}

/// Fehler, wenn `quelle` (VCF oder FASTA) nicht auf GRCh38 liegt
pub fn pruefe<'a>(quelle: &str, contigs: impl IntoIterator<Item = (&'a str, u64)>) -> std::io::Result<()> {
    if !schalter() {
        return Ok(());
    }
    match abweichung(contigs) {
        None => Ok(()),
        Some(m) => Err(std::io::Error::other(format!(
            "{quelle}: {m}. anno-wgs annotiert nur GRCh38 (GENCODE, gnomAD, ClinVar); Varianten zuerst auf GRCh38 bringen (z. B. aus einem GRCh38-BAM neu rufen)"
        ))),
    }
}

/// Contig-Längen aus einer VCF-Kopfzeile "##contig=<ID=chr1,length=248956422,...>"
pub fn contig_zeile(line: &str) -> Option<(&str, u64)> {
    let inner = line.strip_prefix("##contig=<")?.strip_suffix('>')?;
    let mut id = None;
    let mut len = None;
    for kv in inner.split(',') {
        match kv.split_once('=') {
            Some(("ID", v)) => id = Some(v),
            Some(("length", v)) => len = v.parse().ok(),
            _ => {}
        }
    }
    Some((id?, len?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds() {
        assert_eq!(abweichung([("chr1", 248_956_422), ("chrM", 16_569), ("chr21", 46_709_983)]), None);
        assert_eq!(abweichung([("chr1_KI270706v1_random", 175_055)]), None);
        assert!(abweichung([("1", 249_250_621)]).unwrap().contains("GRCh37"));
        assert!(abweichung([("chr17", 81_195_210)]).unwrap().contains("GRCh37"));
        assert!(abweichung([("chr1", 248_387_328)]).unwrap().contains("anderes Build"));
        assert_eq!(contig_zeile("##contig=<ID=chr1,length=248956422,assembly=GRCh38>"), Some(("chr1", 248_956_422)));
        assert_eq!(contig_zeile("##contig=<ID=chr1>"), None);
    }
}
