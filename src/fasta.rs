//! Referenzgenom: FASTA mit .fai-Index, chromosomenweise in den Speicher geladen.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
struct FaiEntry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

/// Zugriff auf eine indizierte FASTA-Datei. Chromosomen werden beim ersten
/// Zugriff ganz gelesen und in Großbuchstaben gehalten.
pub struct Fasta {
    path: PathBuf,
    fai: HashMap<String, FaiEntry>,
    cache: HashMap<String, Vec<u8>>,
}

impl Fasta {
    pub fn open(path: &Path) -> std::io::Result<Fasta> {
        let mut fai_path = path.as_os_str().to_owned();
        fai_path.push(".fai");
        let f = File::open(PathBuf::from(fai_path))?;
        let mut fai = HashMap::new();
        for line in BufReader::new(f).lines() {
            let line = line?;
            let t: Vec<&str> = line.split('\t').collect();
            if t.len() < 5 {
                continue;
            }
            let p = |i: usize| t[i].parse::<u64>().unwrap_or(0);
            fai.insert(
                t[0].to_string(),
                FaiEntry { len: p(1), offset: p(2), line_bases: p(3), line_bytes: p(4) },
            );
        }
        Ok(Fasta { path: path.to_path_buf(), fai, cache: HashMap::new() })
    }

    /// alle Contigs mit Länge (aus der .fai)
    pub fn contigs(&self) -> impl Iterator<Item = (&str, u64)> {
        self.fai.iter().map(|(n, e)| (n.as_str(), e.len))
    }

    pub fn has(&self, chrom: &str) -> bool {
        self.fai.contains_key(chrom)
    }

    pub fn len(&self, chrom: &str) -> Option<u64> {
        self.fai.get(chrom).map(|e| e.len)
    }

    /// Ganzes Chromosom (Großbuchstaben).
    pub fn chrom(&mut self, chrom: &str) -> std::io::Result<&[u8]> {
        if !self.cache.contains_key(chrom) {
            let e = self
                .fai
                .get(chrom)
                .cloned()
                .ok_or_else(|| std::io::Error::new(std::io::ErrorKind::NotFound, crate::txt!("chromosome {chrom} is missing in the reference", "Chromosom {chrom} fehlt in der Referenz")))?;
            let mut f = File::open(&self.path)?;
            f.seek(SeekFrom::Start(e.offset))?;
            let lines = e.len.div_ceil(e.line_bases.max(1));
            let raw_len = (lines * e.line_bytes) as usize;
            let mut raw = Vec::with_capacity(raw_len);
            f.take(raw_len as u64).read_to_end(&mut raw)?;
            let mut s = Vec::with_capacity(e.len as usize);
            for &b in &raw {
                if b == b'\n' || b == b'\r' {
                    continue;
                }
                if b == b'>' {
                    break;
                }
                s.push(b.to_ascii_uppercase());
                if s.len() as u64 == e.len {
                    break;
                }
            }
            self.cache.insert(chrom.to_string(), s);
        }
        Ok(self.cache.get(chrom).unwrap())
    }

    /// Nur ein Chromosom im Speicher halten.
    pub fn keep_only(&mut self, chrom: &str) {
        self.cache.retain(|k, _| k == chrom);
    }
}
