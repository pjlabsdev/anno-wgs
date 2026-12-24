//! Genome-Build der Eingaben erkennen. anno-wgs annotiert GRCh38 und GRCh37: GRCh38 mit den
//! GRCh38-Transkripten und -Paketen, GRCh37 mit GENCODE v19 (Transkripte auf GRCh37) und für
//! gnomAD, ClinVar und rsIDs über die Kette GRCh37→GRCh38 (siehe liftover.rs). Erkannt wird an den
//! Längen der Hauptchromosomen (Namen mit und ohne "chr"); Contigs ohne Länge und andere Contigs
//! (ALT, Decoy, chrM) zählen nicht. Ein anderes Build oder VCF und FASTA auf verschiedenen Builds
//! brechen ab (NW-E016), sonst würde ohne Warnung an falschen Stellen annotiert.
//! ANNO_BUILD_PRUEFEN=0 schaltet die Prüfung ab (dann gilt GRCh38).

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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Build {
    GRCh38,
    GRCh37,
}

impl Build {
    pub fn name(self) -> &'static str {
        match self {
            Build::GRCh38 => "GRCh38",
            Build::GRCh37 => "GRCh37",
        }
    }
}

pub fn schalter() -> bool {
    std::env::var("ANNO_BUILD_PRUEFEN").map(|v| v != "0").unwrap_or(true)
}

/// Build aus den Längen der Hauptchromosomen. Ok(None): keine Länge eines Hauptchromosoms
/// bekannt. Err: eine Länge passt zu keinem Build, oder GRCh37 und GRCh38 gemischt.
pub fn erkenne<'a>(contigs: impl IntoIterator<Item = (&'a str, u64)>) -> Result<Option<Build>, String> {
    let mut b: Option<(Build, String)> = None;
    for (name, len) in contigs {
        let n = name.strip_prefix("chr").unwrap_or(name);
        let Some(&(_, l38, l37)) = LAENGEN.iter().find(|x| x.0 == n) else { continue };
        let neu = if len == l38 {
            Build::GRCh38
        } else if len == l37 {
            Build::GRCh37
        } else {
            return Err(crate::txt!("{name} has {len} bp, neither GRCh38 ({l38}) nor GRCh37 ({l37}): another build", "{name} hat {len} bp, weder GRCh38 ({l38}) noch GRCh37 ({l37}): anderes Build"));
        };
        match &b {
            None => b = Some((neu, name.to_string())),
            Some((alt, an)) if *alt != neu => {
                return Err(crate::txt!("{an} matches {}, {name} matches {}: contigs of two builds are mixed", "{an} passt zu {}, {name} zu {}: Contigs aus zwei Builds gemischt", alt.name(), neu.name()));
            }
            _ => {}
        }
    }
    Ok(b.map(|x| x.0))
}

/// Build von `quelle` (VCF oder FASTA); Fehler (Art Unsupported, NW-E016) bei anderem Build.
/// Mit ANNO_BUILD_PRUEFEN=0 immer Ok(None).
pub fn pruefe<'a>(quelle: &str, contigs: impl IntoIterator<Item = (&'a str, u64)>) -> std::io::Result<Option<Build>> {
    if !schalter() {
        return Ok(None);
    }
    erkenne(contigs).map_err(|m| {
        std::io::Error::new(
            std::io::ErrorKind::Unsupported,
            crate::txt!("{quelle}: {m}. anno-wgs annotates GRCh38 and GRCh37 (hs37d5, b37, hg19); convert the variants to one of them first", "{quelle}: {m}. anno-wgs annotiert GRCh38 und GRCh37 (hs37d5, b37, hg19); Varianten zuerst auf eines davon bringen"),
        )
    })
}

/// VCF und FASTA müssen auf demselben Build liegen.
pub fn gleich(vcf: &str, b_vcf: Option<Build>, fasta: &str, b_fa: Option<Build>) -> std::io::Result<()> {
    match (b_vcf, b_fa) {
        (Some(v), Some(f)) if v != f => Err(std::io::Error::new(
            std::io::ErrorKind::Unsupported,
            crate::txt!("{vcf} is on {}, the reference {fasta} on {}: both must be of the same build", "{vcf} liegt auf {}, die Referenz {fasta} auf {}: beide müssen zum selben Build gehören", v.name(), f.name()),
        )),
        _ => Ok(()),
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
        assert_eq!(erkenne([("chr1", 248_956_422), ("chrM", 16_569), ("chr21", 46_709_983)]), Ok(Some(Build::GRCh38)));
        assert_eq!(erkenne([("chr1_KI270706v1_random", 175_055)]), Ok(None));
        assert_eq!(erkenne([("1", 249_250_621), ("MT", 16_569)]), Ok(Some(Build::GRCh37)));
        assert_eq!(erkenne([("chr17", 81_195_210), ("chrM", 16_571)]), Ok(Some(Build::GRCh37)));
        assert!(erkenne([("chr1", 248_387_328)]).unwrap_err().starts_with("chr1 "));
        assert!(erkenne([("chr1", 248_956_422), ("chr2", 243_199_373)]).is_err_and(|m| m.contains("GRCh38") && m.contains("GRCh37") && m.contains("chr2")));
        assert!(gleich("a.vcf", Some(Build::GRCh37), "b.fa", Some(Build::GRCh38)).is_err());
        assert!(gleich("a.vcf", None, "b.fa", Some(Build::GRCh38)).is_ok());
        assert_eq!(contig_zeile("##contig=<ID=chr1,length=248956422,assembly=GRCh38>"), Some(("chr1", 248_956_422)));
        assert_eq!(contig_zeile("##contig=<ID=chr1>"), None);
    }
}
