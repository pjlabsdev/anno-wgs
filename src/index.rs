//! Transkripte eines Chromosoms mit Fachindex für die Suche nach Nachbarn.

use crate::csq::UP_DOWN;
use crate::tx::Tx;
use std::collections::HashMap;

/// Fachbreite 100 kb: ein Fach hält auf chr21 im Mittel ~40 Transkripte.
const BIN: i64 = 100_000;

pub struct Index {
    pub txs: Vec<Tx>,
    bins: HashMap<i64, Vec<usize>>,
}

impl Index {
    pub fn new(txs: Vec<Tx>) -> Index {
        let mut bins: HashMap<i64, Vec<usize>> = HashMap::new();
        for (i, t) in txs.iter().enumerate() {
            let a = (t.start - UP_DOWN - 1000).max(0) / BIN;
            let b = (t.end + UP_DOWN + 1000) / BIN;
            for k in a..=b {
                bins.entry(k).or_default().push(i);
            }
        }
        Index { txs, bins }
    }

    /// Alle Transkripte, die höchstens `UP_DOWN` von [s, e] entfernt liegen.
    pub fn near(&self, s: i64, e: i64) -> Vec<usize> {
        let (lo, hi) = if s > e { (e, s) } else { (s, e) };
        let mut out = Vec::new();
        // Lange Löschungen reichen über mehrere Fächer.
        for k in lo / BIN..=hi / BIN {
            if let Some(v) = self.bins.get(&k) {
                for &i in v {
                    let t = &self.txs[i];
                    if hi >= t.start - UP_DOWN && lo <= t.end + UP_DOWN {
                        out.push(i);
                    }
                }
            }
        }
        if hi / BIN > lo / BIN {
            out.sort_unstable();
            out.dedup();
        }
        out
    }
}
