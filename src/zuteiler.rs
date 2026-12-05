//! Speicherzuteiler mit Vorrat je Thread für kleine Blöcke.
//!
//! Die Annotation legt je Variante und Transkript viele kleine Vecs und
//! Strings an (chr21 callgrind: rund 750 Anforderungen je VCF-Zeile, malloc
//! und free zusammen ~30 % der Befehle im CSQ-Teil). Freigegebene kleine
//! Blöcke (bis 512 Bytes) kommen in eine Liste je Größenklasse und Thread und
//! werden von dort wieder ausgegeben; alles andere geht an den Systemzuteiler.
//!
//! Kleine Blöcke werden immer mit der aufgerundeten Klassengröße beim System
//! angefordert, daher darf jeder Block in jeder Liste landen, auch wenn ein
//! anderer Thread ihn angelegt hat. Je Klasse bleiben höchstens `MAX_FREI`
//! Blöcke im Vorrat, der Rest geht ans System zurück. Endet ein Thread, bleibt
//! sein Vorrat liegen (begrenzt, die Threads leben so lange wie der Lauf).
//!
//! Schalter `ANNO_ZUTEILER=0`: kein Vorrat, jeder Block direkt ans System
//! (nur noch mit Klassengröße); `vorrat_setzen` wird am Anfang von main
//! aufgerufen.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::ptr::null_mut;
use std::sync::atomic::{AtomicBool, Ordering};

const KLASSE: usize = 16;
const KLASSEN: usize = 32;
const GROSS: usize = KLASSE * KLASSEN;
const MAX_FREI: u32 = 4096;

static AN: AtomicBool = AtomicBool::new(true);

pub struct Zuteiler;

struct Liste {
    kopf: Cell<*mut u8>,
    n: Cell<u32>,
}

#[allow(clippy::declare_interior_mutable_const)]
const LEER: Liste = Liste { kopf: Cell::new(null_mut()), n: Cell::new(0) };

thread_local! {
    static VORRAT: [Liste; KLASSEN] = const { [LEER; KLASSEN] };
}

/// Schaltet den Vorrat ab, wenn `ANNO_ZUTEILER=0` gesetzt ist.
pub fn vorrat_setzen() {
    if std::env::var("ANNO_ZUTEILER").is_ok_and(|v| v == "0") {
        AN.store(false, Ordering::Relaxed);
    }
}

#[inline]
fn klasse(l: &Layout) -> Option<usize> {
    if l.size() <= GROSS && l.align() <= KLASSE {
        Some(l.size().max(1).div_ceil(KLASSE) - 1)
    } else {
        None
    }
}

#[inline]
fn klassen_layout(k: usize) -> Layout {
    // SAFETY: Größe (k + 1) · 16 > 0, Ausrichtung 16 ist eine Zweierpotenz.
    unsafe { Layout::from_size_align_unchecked((k + 1) * KLASSE, KLASSE) }
}

unsafe impl GlobalAlloc for Zuteiler {
    #[inline]
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let Some(k) = klasse(&l) else { return unsafe { System.alloc(l) } };
        if AN.load(Ordering::Relaxed) {
            let p = VORRAT
                .try_with(|v| {
                    let li = &v[k];
                    let p = li.kopf.get();
                    if !p.is_null() {
                        // SAFETY: ein Block im Vorrat ist mindestens 16 Bytes groß,
                        // auf 16 ausgerichtet und trägt vorne den Zeiger auf den nächsten.
                        li.kopf.set(unsafe { *(p as *mut *mut u8) });
                        li.n.set(li.n.get() - 1);
                    }
                    p
                })
                .unwrap_or(null_mut());
            if !p.is_null() {
                return p;
            }
        }
        unsafe { System.alloc(klassen_layout(k)) }
    }

    /// Große Blöcke über calloc des Systems (frische Seiten sind schon null,
    /// ohne eigenes Nullsetzen war gnomAD im HG002-Lauf 120 → 150 s).
    #[inline]
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        if klasse(&l).is_none() {
            return unsafe { System.alloc_zeroed(l) };
        }
        let p = unsafe { self.alloc(l) };
        if !p.is_null() {
            // SAFETY: p ist mindestens l.size() Bytes groß.
            unsafe { std::ptr::write_bytes(p, 0, l.size()) };
        }
        p
    }

    #[inline]
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        let Some(k) = klasse(&l) else { return unsafe { System.dealloc(p, l) } };
        if AN.load(Ordering::Relaxed) {
            let behalten = VORRAT
                .try_with(|v| {
                    let li = &v[k];
                    if li.n.get() >= MAX_FREI {
                        return false;
                    }
                    // SAFETY: der Block gehört ab jetzt dem Vorrat (siehe alloc).
                    unsafe { *(p as *mut *mut u8) = li.kopf.get() };
                    li.kopf.set(p);
                    li.n.set(li.n.get() + 1);
                    true
                })
                .unwrap_or(false);
            if behalten {
                return;
            }
        }
        unsafe { System.dealloc(p, klassen_layout(k)) }
    }

    #[inline]
    unsafe fn realloc(&self, p: *mut u8, l: Layout, neu: usize) -> *mut u8 {
        // SAFETY: Aufrufer garantiert gültige Größe für dieselbe Ausrichtung.
        let nl = unsafe { Layout::from_size_align_unchecked(neu, l.align()) };
        match (klasse(&l), klasse(&nl)) {
            (None, None) => unsafe { System.realloc(p, l, neu) },
            (Some(a), Some(b)) if a == b => p,
            _ => {
                let q = unsafe { self.alloc(nl) };
                if !q.is_null() {
                    // SAFETY: beide Blöcke sind mindestens min(alt, neu) groß.
                    unsafe { std::ptr::copy_nonoverlapping(p, q, l.size().min(neu)) };
                    unsafe { self.dealloc(p, l) };
                }
                q
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn viele_threads() {
        // Blöcke wandern zwischen Threads (anlegen in einem, freigeben im anderen).
        let (tx, rx) = std::sync::mpsc::channel::<Vec<Vec<u8>>>();
        let h = std::thread::spawn(move || {
            let mut n = 0usize;
            for v in rx {
                for x in v {
                    assert!(x.iter().all(|&b| b == x.len() as u8));
                    n += x.len();
                }
            }
            n
        });
        let mut soll = 0usize;
        for r in 0..200 {
            let v: Vec<Vec<u8>> = (0..600).map(|k| vec![((k + r) % 700) as u8; (k + r) % 700]).collect();
            soll += v.iter().map(|x| x.len()).sum::<usize>();
            tx.send(v).unwrap();
            let mut s = String::new();
            for k in 0..300 {
                s.push_str(&k.to_string());
            }
            assert!(s.starts_with("0123"));
        }
        drop(tx);
        assert_eq!(h.join().unwrap(), soll);
    }
}
