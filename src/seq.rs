//! Sequenz-Hilfen: Gegenstrang, Codontabellen, Übersetzung, Dreibuchstaben-Code.
//!
//! Die Übersetzung folgt BioPerl `Bio::Tools::CodonTable::translate`, weil VEP
//! damit rechnet: mehrdeutige Codons ergeben eine Aminosäure nur, wenn alle
//! Auflösungen gleich übersetzen, sonst `X`; ein Rest unter drei Basen wird
//! nicht übersetzt.

/// Gegenstrang einer DNA-Sequenz (Großbuchstaben, N bleibt N).
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| comp(b)).collect()
}

pub fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    }
}

/// NCBI-Codontabelle 1 (Standard), Reihenfolge TCAG je Position.
const TABLE1: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const START1: &[u8; 64] = b"---M---------------M---------------M----------------------------";
/// NCBI-Codontabelle 2 (Mitochondrien der Wirbeltiere).
const TABLE2: &[u8; 64] = b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG";
const START2: &[u8; 64] = b"--------------------------------MMMM---------------M------------";

fn base_idx(b: u8) -> Option<usize> {
    match b {
        b'T' | b't' | b'U' | b'u' => Some(0),
        b'C' | b'c' => Some(1),
        b'A' | b'a' => Some(2),
        b'G' | b'g' => Some(3),
        _ => None,
    }
}

fn expand(b: u8) -> &'static [u8] {
    match b.to_ascii_uppercase() {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        b'N' => b"ACGT",
        _ => b"",
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CodonTable(pub u8);

impl CodonTable {
    fn tab(&self) -> (&'static [u8; 64], &'static [u8; 64]) {
        if self.0 == 2 {
            (TABLE2, START2)
        } else {
            (TABLE1, START1)
        }
    }

    /// Ein Codon übersetzen, mit Auflösung von Mehrdeutigkeiten wie BioPerl.
    pub fn codon(&self, c: &[u8]) -> u8 {
        let (t, _) = self.tab();
        if c.len() != 3 {
            return b'X';
        }
        if let (Some(a), Some(b), Some(d)) = (base_idx(c[0]), base_idx(c[1]), base_idx(c[2])) {
            return t[a * 16 + b * 4 + d];
        }
        let (e0, e1, e2) = (expand(c[0]), expand(c[1]), expand(c[2]));
        if e0.is_empty() || e1.is_empty() || e2.is_empty() {
            return b'X';
        }
        // Alle Auflösungen übersetzen; eine Aminosäure, sonst D/N -> B,
        // E/Q -> Z, sonst X (BioPerl `_translate_ambiguous_codon`).
        let mut seen: Vec<u8> = Vec::new();
        for &x in e0 {
            for &y in e1 {
                for &z in e2 {
                    let v = t[base_idx(x).unwrap() * 16 + base_idx(y).unwrap() * 4 + base_idx(z).unwrap()];
                    if !seen.contains(&v) {
                        seen.push(v);
                    }
                }
            }
        }
        match seen.len() {
            1 => seen[0],
            2 if seen.contains(&b'D') && seen.contains(&b'N') => b'B',
            2 if seen.contains(&b'E') && seen.contains(&b'Q') => b'Z',
            _ => b'X',
        }
    }

    pub fn is_stop(&self, c: &[u8]) -> bool {
        c.len() == 3 && self.codon(c) == b'*'
    }

    pub fn is_start(&self, c: &[u8]) -> bool {
        let (_, s) = self.tab();
        if c.len() != 3 {
            return false;
        }
        match (base_idx(c[0]), base_idx(c[1]), base_idx(c[2])) {
            (Some(a), Some(b), Some(d)) => s[a * 16 + b * 4 + d] == b'M',
            _ => false,
        }
    }

    /// Ganze Sequenz übersetzen; ein Rest unter drei Basen fällt weg.
    pub fn translate(&self, s: &[u8]) -> Vec<u8> {
        s.as_chunks::<3>().0.iter().map(|c| self.codon(c)).collect()
    }
}

/// Dreibuchstaben-Code wie `Bio::SeqUtils::seq3`.
pub fn seq3(p: &[u8]) -> String {
    let mut out = String::with_capacity(p.len() * 3);
    for &a in p {
        out.push_str(match a {
            b'A' => "Ala",
            b'B' => "Asx",
            b'C' => "Cys",
            b'D' => "Asp",
            b'E' => "Glu",
            b'F' => "Phe",
            b'G' => "Gly",
            b'H' => "His",
            b'I' => "Ile",
            b'J' => "Xle",
            b'K' => "Lys",
            b'L' => "Leu",
            b'M' => "Met",
            b'N' => "Asn",
            b'O' => "Pyl",
            b'P' => "Pro",
            b'Q' => "Gln",
            b'R' => "Arg",
            b'S' => "Ser",
            b'T' => "Thr",
            b'U' => "Sec",
            b'V' => "Val",
            b'W' => "Trp",
            b'Y' => "Tyr",
            b'Z' => "Glx",
            b'*' => "Ter",
            _ => "Xaa",
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uebersetzen() {
        let t = CodonTable(1);
        assert_eq!(t.translate(b"ATGTAAGC"), b"M*".to_vec());
        assert_eq!(t.codon(b"GCN"), b'A');
        assert_eq!(t.codon(b"NNA"), b'X');
        assert_eq!(t.codon(b"RAY"), b'B');
        assert_eq!(t.codon(b"SAR"), b'Z');
        assert_eq!(CodonTable(2).codon(b"TGA"), b'W');
        assert_eq!(CodonTable(2).codon(b"AGA"), b'*');
        assert!(t.is_start(b"CTG"));
        assert_eq!(revcomp(b"ACGTN"), b"NACGT".to_vec());
        assert_eq!(seq3(b"M*X"), "MetTerXaa");
    }
}
