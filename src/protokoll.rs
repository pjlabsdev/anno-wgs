//! Protokoll, Schema genome.log.v1: ein Ereignisstrom je Lauf, zeilenweise sofort
//! geschrieben als PREFIX.log.jsonl (für Programme) und PREFIX.log.txt (für Menschen),
//! damit auch ein abgebrochener Lauf lesbar bleibt. Kopf mit Version, Commit,
//! Plattform, allen Parametern, gesetzten Schaltern und den Eingaben mit Größe und
//! Prüfsumme; jeder Schritt mit Beginn, Ende, Dauer, Speicher und Zählungen; jede
//! automatische Entscheidung mit Grund; Lebenszeichen mit Restzeit; Fehler mit Code.
//! Genotypen und Probenspalten stehen nie im Protokoll.
//!
//! Ohne Fremd-Crate: die wenigen JSON-Formen schreibt [`J`] selbst.

use std::io::Write;
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

pub const SCHEMA: &str = "genome.log.v1";

/// Ein JSON-Wert, so weit das Protokoll ihn braucht.
#[derive(Clone, Debug)]
pub enum J {
    S(String),
    U(u64),
    F(f64),
    B(bool),
    N,
    A(Vec<J>),
    O(Vec<(String, J)>),
}

impl J {
    pub fn s(x: impl Into<String>) -> J {
        J::S(x.into())
    }
    pub fn o(v: Vec<(&str, J)>) -> J {
        J::O(v.into_iter().map(|(k, x)| (k.to_string(), x)).collect())
    }
    pub fn opt(x: Option<&str>) -> J {
        x.map_or(J::N, J::s)
    }
    pub fn schreiben(&self, o: &mut String) {
        match self {
            J::S(s) => esc(s, o),
            J::U(u) => o.push_str(&u.to_string()),
            J::F(f) if f.is_finite() => o.push_str(&format!("{}", (f * 1000.0).round() / 1000.0)),
            J::F(_) | J::N => o.push_str("null"),
            J::B(b) => o.push_str(if *b { "true" } else { "false" }),
            J::A(v) => {
                o.push('[');
                for (i, x) in v.iter().enumerate() {
                    if i > 0 {
                        o.push(',');
                    }
                    x.schreiben(o);
                }
                o.push(']');
            }
            J::O(v) => {
                o.push('{');
                for (i, (k, x)) in v.iter().enumerate() {
                    if i > 0 {
                        o.push(',');
                    }
                    esc(k, o);
                    o.push(':');
                    x.schreiben(o);
                }
                o.push('}');
            }
        }
    }
    /// kurze Textform für die lesbare Zeile: `k=v k=v`
    fn kurz(&self) -> String {
        match self {
            J::S(s) => s.clone(),
            J::O(v) => v.iter().map(|(k, x)| format!("{k}={}", x.kurz())).collect::<Vec<_>>().join(" "),
            x => {
                let mut o = String::new();
                x.schreiben(&mut o);
                o
            }
        }
    }
}

fn esc(s: &str, o: &mut String) {
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
}

struct Senke {
    json: std::fs::File,
    txt: std::fs::File,
    seq: u64,
}

static SENKE: Mutex<Option<Senke>> = Mutex::new(None);
static T0: OnceLock<Instant> = OnceLock::new();
/// verfolgte Stellen (`--trace chr1:123,rs80357906` oder ANNO_TRACE)
static SPUR: OnceLock<Vec<String>> = OnceLock::new();

pub fn sek() -> f64 {
    T0.get_or_init(Instant::now).elapsed().as_secs_f64()
}

/// Schalter `ANNO_PROTOKOLL=0`: kein Protokoll schreiben.
pub fn schalter() -> bool {
    std::env::var("ANNO_PROTOKOLL").map_or(true, |v| v != "0")
}

/// Präfix des Protokolls zur Ausgabedatei: `aus.vcf.gz` → `aus`.
pub fn praefix_zu(ausgabe: &str) -> Option<String> {
    if ausgabe == "-" {
        return None;
    }
    let mut p = ausgabe;
    for e in [".gz", ".bgz", ".vcf", ".bcf"] {
        p = p.strip_suffix(e).unwrap_or(p);
    }
    Some(p.to_string())
}

/// PREFIX.log.jsonl und PREFIX.log.txt anlegen (ältere werden ersetzt).
pub fn start(praefix: &str) -> std::io::Result<()> {
    sek();
    let json = std::fs::File::create(format!("{praefix}.log.jsonl"))?;
    let txt = std::fs::File::create(format!("{praefix}.log.txt"))?;
    *SENKE.lock().unwrap() = Some(Senke { json, txt, seq: 0 });
    Ok(())
}

pub fn aktiv() -> bool {
    SENKE.lock().map(|s| s.is_some()).unwrap_or(false)
}

pub fn spur_setzen(v: Vec<String>) {
    let _ = SPUR.set(v);
}

/// Die verfolgten Stellen (leer: keine Spur).
pub fn spur() -> &'static [String] {
    SPUR.get().map_or(&[], |v| v.as_slice())
}

/// Ein Ereignis: `art` und die Felder von `felder` in der JSON-Zeile, `text` in der Textzeile.
pub fn ereignis(art: &str, felder: Vec<(&str, J)>, text: &str) {
    let Ok(mut g) = SENKE.lock() else { return };
    let Some(s) = g.as_mut() else { return };
    s.seq += 1;
    let t = sek();
    let mut v = vec![("schema", J::s(SCHEMA)), ("seq", J::U(s.seq)), ("t", J::F(t)), ("kind", J::s(art))];
    v.extend(felder);
    let mut o = String::with_capacity(256);
    J::o(v).schreiben(&mut o);
    o.push('\n');
    let _ = s.json.write_all(o.as_bytes());
    let _ = s.txt.write_all(format!("[{t:8.1}s] {art:<8} {text}\n").as_bytes());
}

pub fn notiz(schritt: &str, text: &str) {
    ereignis("note", vec![("step", J::s(schritt)), ("text", J::s(text))], &format!("{schritt}: {text}"));
}

pub fn warnung(schritt: &str, text: &str) {
    ereignis("warn", vec![("step", J::s(schritt)), ("text", J::s(text))], &format!("{schritt}: {text}"));
}

pub fn fehler(code: &str, msg: &str) {
    let c = crate::fehler::finden(code);
    ereignis(
        "error",
        vec![
            ("code", J::s(code)),
            ("message", J::s(msg)),
            ("what", J::opt(c.map(|c| c.en[0]))),
            ("cause", J::opt(c.map(|c| c.en[1]))),
            ("fix", J::opt(c.map(|c| c.en[2]))),
        ],
        &format!("{code} {msg}{}", c.map(|c| format!(" | what to do: {}", c.en[2])).unwrap_or_default()),
    );
}

/// Eine Entscheidung, die das Programm selbst trifft: was, Grund und Messwerte.
pub fn entscheidung(schritt: &str, gegenstand: &str, was: &str, grund: &str, werte: J) {
    ereignis(
        "decision",
        vec![("step", J::s(schritt)), ("subject", J::s(gegenstand)), ("decision", J::s(was)), ("reason", J::s(grund)), ("values", werte)],
        &format!("{schritt} {gegenstand}: {was} ({grund})"),
    );
}

/// Spur einer verfolgten Stelle.
pub fn spur_ereignis(gegenstand: &str, was: &str, werte: J) {
    let text = format!("{gegenstand} {was} {}", werte.kurz());
    ereignis("trace", vec![("subject", J::s(gegenstand)), ("what", J::s(was)), ("values", werte)], &text);
}

/// Lebenszeichen: `erledigt` von `gesamt` (z. B. Basen), Restzeit geschätzt ab `seit`.
pub fn fortschritt(schritt: &str, erledigt: u64, gesamt: u64, seit: f64, werte: J) {
    let t = sek() - seit;
    let rest = (erledigt > 0 && erledigt < gesamt).then(|| t / erledigt as f64 * (gesamt - erledigt) as f64);
    let text = format!(
        "{schritt} {:.1} %{} {}",
        100.0 * erledigt as f64 / gesamt.max(1) as f64,
        rest.map(|r| format!(", about {r:.0} s left")).unwrap_or_default(),
        werte.kurz()
    );
    ereignis(
        "progress",
        vec![("step", J::s(schritt)), ("done", J::U(erledigt)), ("total", J::U(gesamt)), ("eta_s", rest.map_or(J::N, J::F)), ("values", werte)],
        &text,
    );
}

/// Spitzenwert des belegten Speichers in MB (Linux; sonst unbekannt).
pub fn spitze_mb() -> J {
    let Ok(s) = std::fs::read_to_string("/proc/self/status") else { return J::N };
    s.lines()
        .find(|l| l.starts_with("VmHWM:"))
        .and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok())
        .map_or(J::N, |kb| J::F((kb / 1024.0).round()))
}

/// Ein Schritt: `beginn` schreibt den Start, `ende` Dauer, Speicher und Zählungen.
pub struct Schritt {
    name: String,
    t: f64,
}

pub fn beginn(name: &str) -> Schritt {
    ereignis("begin", vec![("step", J::s(name))], name);
    Schritt { name: name.to_string(), t: sek() }
}

impl Schritt {
    pub fn ende(self, zaehlungen: J) {
        let d = sek() - self.t;
        let text = format!("{} {d:.1} s {}", self.name, zaehlungen.kurz());
        ereignis("end", vec![("step", J::s(&self.name)), ("seconds", J::F(d)), ("peak_mb", spitze_mb()), ("counts", zaehlungen)], &text);
    }
}

/// CRC-32 einer Datei; über 256 MiB nur der ersten und letzten 16 MiB (in `scope`
/// genannt), damit Referenz und Pakete nicht für die Prüfsumme ganz gelesen werden
/// (HG002 ganz: 8 Dateien, zusammen unter 0,3 s).
pub fn pruefsumme(p: &str) -> Option<(u64, String, &'static str)> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(p).ok()?;
    let groesse = f.metadata().ok()?.len();
    let mut c = flate2::Crc::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut lesen = |f: &mut std::fs::File, mut n: u64| -> Option<()> {
        while n > 0 {
            let k = f.read(&mut buf[..n.min(1 << 20) as usize]).ok()?;
            if k == 0 {
                break;
            }
            c.update(&buf[..k]);
            n -= k as u64;
        }
        Some(())
    };
    let teil: u64 = 16 << 20;
    let umfang = if groesse > (256u64 << 20) {
        lesen(&mut f, teil)?;
        f.seek(SeekFrom::Start(groesse - teil)).ok()?;
        lesen(&mut f, teil)?;
        "first and last 16 MiB"
    } else {
        lesen(&mut f, groesse)?;
        "whole file"
    };
    Some((groesse, format!("{:08x}", c.sum()), umfang))
}

/// Datei für den Kopf: Rolle, Name ohne Ordner, Größe, CRC-32.
pub fn datei_info(rolle: &str, p: &str) -> J {
    let name = std::path::Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    match pruefsumme(p) {
        Some((g, crc, umfang)) => J::o(vec![("role", J::s(rolle)), ("name", J::s(name)), ("bytes", J::U(g)), ("crc32", J::s(crc)), ("crc32_scope", J::s(umfang))]),
        None => J::o(vec![("role", J::s(rolle)), ("name", J::s(name)), ("bytes", J::N)]),
    }
}

/// Commit des Programms (vom Build eingetragen, sonst "unknown").
pub fn commit() -> &'static str {
    option_env!("ANNO_WGS_COMMIT").unwrap_or("unknown")
}

/// Kopf eines Laufs. `eingaben` sind (Rolle, Pfad); die Prüfsummen laufen parallel.
pub fn kopf(modus: &str, args: &[String], parameter: J, eingaben: &[(&str, &str)]) {
    let infos: Vec<J> = std::thread::scope(|sc| {
        let h: Vec<_> = eingaben.iter().map(|(r, p)| sc.spawn(move || if *p == "-" { J::o(vec![("role", J::s(*r)), ("name", J::s("standard input"))]) } else { datei_info(r, p) })).collect();
        h.into_iter().map(|h| h.join().unwrap_or(J::N)).collect()
    });
    let mut gesetzt: Vec<(String, J)> = std::env::vars().filter(|(k, _)| k.starts_with("ANNO_")).map(|(k, v)| (k, J::S(v))).collect();
    gesetzt.sort_by(|a, b| a.0.cmp(&b.0));
    let text = format!(
        "anno-wgs {} ({}) {modus} {}/{}, {} threads available, set: {}, inputs: {}",
        env!("CARGO_PKG_VERSION"),
        commit(),
        std::env::consts::OS,
        std::env::consts::ARCH,
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0),
        if gesetzt.is_empty() { "no switches".into() } else { gesetzt.iter().map(|(k, v)| format!("{k}={}", v.kurz())).collect::<Vec<_>>().join(" ") },
        infos.iter().map(|x| x.kurz()).collect::<Vec<_>>().join("; ")
    );
    let befehl: Vec<J> = args.iter().enumerate().map(|(i, a)| J::s(if i == 0 { "anno-wgs" } else { a.rsplit(['/', '\\']).next().unwrap_or(a) })).collect();
    ereignis(
        "header",
        vec![
            ("tool", J::s("anno-wgs")),
            ("version", J::s(env!("CARGO_PKG_VERSION"))),
            ("commit", J::s(commit())),
            (
                "platform",
                J::o(vec![
                    ("os", J::s(std::env::consts::OS)),
                    ("arch", J::s(std::env::consts::ARCH)),
                    ("cpus", J::U(std::thread::available_parallelism().map(|n| n.get() as u64).unwrap_or(0))),
                ]),
            ),
            ("mode", J::s(modus)),
            // nur Dateinamen, keine Ordner
            ("command", J::A(befehl)),
            ("parameters", parameter),
            ("environment_set", J::O(gesetzt)),
            ("defaults", J::O(SCHALTER.iter().map(|(k, d)| (k.to_string(), J::s(*d))).collect())),
            ("inputs", J::A(infos)),
        ],
        &text,
    );
}

pub fn schluss(ok: bool, ausgaben: Vec<String>) {
    ereignis(
        "end_run",
        vec![("ok", J::B(ok)), ("seconds", J::F(sek())), ("peak_mb", spitze_mb()), ("outputs", J::A(ausgaben.into_iter().map(J::S).collect()))],
        &format!("run {} after {:.1} s", if ok { "finished" } else { "stopped" }, sek()),
    );
}

/// Jeder Schalter, den das Programm liest, mit seiner Vorgabe. Ein Test prüft,
/// dass jede Umgebungsvariable aus dem Quelltext hier steht.
pub const SCHALTER: &[(&str, &str)] = &[
    ("ANNO_LANG", "from LANG (language of the messages and first language of the result page: de or en)"),
    ("ANNO_PAKET_QUELLE", "none (source of the data pack from the manifest)"),
    ("ANNO_CLINVAR_DIREKT", "1 (pack ClinVar in one pass on all threads)"),
    ("ANNO_MIRNA", "1 (mature_miRNA_variant from the built-in RefSeq table)"),
    ("ANNO_MT", "1 (mitochondria: own codon table for all of HGVSp, ATT/ATC/ATA/ATG at the start are Met; 0: as in VEP)"),
    ("ANNO_HGVSP_PROTEIN", "1 (HGVSp of indels from comparing both proteins; 0: from the codons, as in VEP)"),
    ("ANNO_FOLGE", "1 (consequence of indels and MNVs at start and stop follows the protein; 0: as in VEP)"),
    ("ANNO_HGVSC_ENDE", "1 (HGVSc at the transcript end is complete and never cut off; 0: as in VEP)"),
    ("ANNO_UNSICHER", "1 (the report marks findings the variant caller flags as UNSURE; 0: ignored)"),
    ("ANNO_HGVSC_STOPP", "1 (intron base after a stop codon at the exon end is c.N+1; 0: c.*1 as in VEP)"),
    ("ANNO_HGVSC_PHASE", "1 (all positions of a transcript whose CDS starts inside a codon count the missing bases; 0: only SNVs, as in VEP)"),
    ("ANNO_SPLEISS", "1 (splice and UTR consequences follow the bases really changed; 0: as in VEP)"),
    ("ANNO_ALLEL_LINKS", "1 (alleles are trimmed from the right first and left-aligned; 0: from the left, as VEP --minimal)"),
    ("ANNO_SPLEISS_LAGE", "1 (consequence of an indel in a repeat at its most 3' position, splice sites only if really changed; 0: position in the VCF, as in VEP)"),
    ("ANNO_STOPP_GLEICH", "1 (insertion at the stop codon: stop_retained_variant only if the protein is the same; 0: as in VEP)"),
    ("ANNO_STOPP_ERGAENZEN", "1 (a stop codon right after the CDS counts as part of it if the GTF has no stop_codon line; 0: as in the GTF)"),
    ("ANNO_HGVS_WEIT", "1 (3' shift for HGVS as far as the repeat goes; 0: at most 1000 bases, as in VEP)"),
    ("ANNO_FOLGE_RAND", "1 (start_lost and stop_lost also if the variant reaches beyond the exon or the transcript, not without a stop codon; frame follows the length; 0: as in VEP)"),
    ("ANNO_SV", "1 (gene and consequence for symbolic alleles and breakends; 0: no CSQ)"),
    ("ANNO_EXON_WEG", "1 (a deletion of a whole exon loses its splice sites even if the two intron bases next to it remain; 0: as in VEP)"),
    ("ANNO_EXON_DOPPELT", "1 (a written-out insertion that duplicates a whole exon gets the consequence of a duplication; 0: of its position, as in VEP)"),
    ("ANNO_REF_PRUEFEN", "1 (lines whose REF does not match the reference get no CSQ; 0: as in VEP)"),
    ("ANNO_LADEN_RUST", "1 (download with the built-in HTTPS client; 0: curl or wget)"),
    ("ANNO_LADEN_PAUSE_MS", "1000 (pause before the second download attempt, doubled after that)"),
    ("ANNO_BUILD_PRUEFEN", "1 (recognise and check the build of VCF and FASTA by the contig lengths)"),
    ("ANNO_LIFT_WIEDERHOLUNG", "1 (GRCh37: the repeat around an indel must lie in one chain block)"),
    ("ANNO_BREIT_EINMAL", "1 (unpack a ClinVar block once)"),
    ("ANNO_CDNA_ZAHL", "1 (cDNA position as a number)"),
    ("ANNO_CSQ_DIREKT", "1 (CSQ straight into one string)"),
    ("ANNO_CSQ_ERSETZEN", "1 (replace an existing INFO/CSQ)"),
    ("ANNO_FMT6", "1 (numbers as %g without format!)"),
    ("ANNO_FMT6_GANZ", "1 (numbers rounded exactly with integers)"),
    ("ANNO_FORMAT2", "1 (read packs of format 2)"),
    ("ANNO_GCIO", "1 (input and output with gc-io)"),
    ("ANNO_GTF_BGZF", "1 (anno-wgs-paket transkripte writes BGZF)"),
    ("ANNO_GTF_KURZ", "1 (anno-wgs-paket transkripte shortens the attributes)"),
    ("ANNO_GTF_PARALLEL", "1 (read the GTF on several threads)"),
    ("ANNO_GZ_STUFE", "6 (level of the BGZF output)"),
    ("ANNO_HAPLOTYP", "1 (HCSQ for variants in the same codon)"),
    ("ANNO_HCSQ_INDEL", "1 (HCSQ with indels and MNVs too)"),
    ("ANNO_HCSQ_RASTER", "1 (HCSQ joins frameshifts that restore the reading frame)"),
    ("ANNO_HGVSC_DIREKT", "1 (HGVSc without format!)"),
    ("ANNO_HGVSG_REPEAT", "1 (HGVSg with repeat notation)"),
    ("ANNO_NUM_DIREKT", "1 (numbers without format!)"),
    ("ANNO_ORD_MERKEN", "1 (remember the transcript order)"),
    ("ANNO_PIPELINE", "1 (blocks in parallel, written in order)"),
    ("ANNO_PROTOKOLL", "1 (write the run log PREFIX.log.jsonl/.log.txt)"),
    ("ANNO_RANS_SCHNELL", "1 (rANS with tables)"),
    ("ANNO_SELTEN", "1 (read the rare blocks; 0 only for measuring)"),
    ("ANNO_SEQEDITS", "1 (reference peptide with SeqEdits)"),
    ("ANNO_SPIELRAUM", "1.6 (slack of the block size when packing)"),
    ("ANNO_SPRINGEN", "1 (skip partial streams)"),
    ("ANNO_TAB_SNV", "1 (SNV byte in tables)"),
    ("ANNO_TRACE", "none (sites to follow: chr:pos or rsID, separated by commas)"),
    ("ANNO_VORLADEN", "1 (unpack pack blocks ahead)"),
    ("ANNO_WB_KLEIN", "1 (LZMA dictionary by stream size)"),
    ("ANNO_ZEILE_DIREKT", "1 (output line in one go)"),
    ("ANNO_ZEIT", "0 (1: times per step on stderr)"),
    ("ANNO_ZUTEILER", "1 (own memory allocator)"),
];

/// `anno-wgs diag PREFIX`: PREFIX.diag.tar mit Protokoll und Programmversion,
/// ohne Ergebnisse und ohne Genotypen, für eine Fehlermeldung.
pub fn diag(args: &[String]) {
    let Some(p) = args.first() else { crate::fehler::abbruch("NW-E001", &crate::txt!("usage: anno-wgs diag PREFIX", "Aufruf: anno-wgs diag PREFIX")) };
    let p = p.trim_end_matches(".log.jsonl").trim_end_matches(".log.txt");
    let mut dateien: Vec<(String, Vec<u8>)> = vec![];
    for e in ["log.jsonl", "log.txt"] {
        let d = format!("{p}.{e}");
        match std::fs::read(&d) {
            Ok(b) => dateien.push((format!("diag.{e}"), b)),
            Err(err) => crate::fehler::abbruch("NW-E021", &format!("{d}: {err}")),
        }
    }
    let v = format!("anno-wgs {}\ncommit {}\nos {} {}\n", env!("CARGO_PKG_VERSION"), commit(), std::env::consts::OS, std::env::consts::ARCH);
    dateien.push(("version.txt".into(), v.into_bytes()));
    let aus = format!("{p}.diag.tar");
    std::fs::write(&aus, tar(&dateien)).unwrap_or_else(|e| crate::fehler::abbruch("NW-E020", &format!("{aus}: {e}")));
    println!("{aus}");
}

/// Ein schlichtes ustar-Archiv (lesbar mit tar, 7-Zip, Windows Explorer).
pub fn tar(dateien: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = vec![];
    for (name, daten) in dateien {
        let mut h = [0u8; 512];
        let put = |h: &mut [u8; 512], at: usize, len: usize, s: &[u8]| h[at..at + s.len().min(len)].copy_from_slice(&s[..s.len().min(len)]);
        put(&mut h, 0, 100, name.as_bytes());
        put(&mut h, 100, 8, b"0000644\0");
        put(&mut h, 108, 8, b"0000000\0");
        put(&mut h, 116, 8, b"0000000\0");
        put(&mut h, 124, 12, format!("{:011o}\0", daten.len()).as_bytes());
        let jetzt = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
        put(&mut h, 136, 12, format!("{jetzt:011o}\0").as_bytes());
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        put(&mut h, 257, 6, b"ustar\0");
        put(&mut h, 263, 2, b"00");
        let summe: u32 = h.iter().map(|&b| b as u32).sum();
        put(&mut h, 148, 8, format!("{summe:06o}\0 ").as_bytes());
        o.extend_from_slice(&h);
        o.extend_from_slice(daten);
        o.resize(o.len().div_ceil(512) * 512, 0);
    }
    o.resize(o.len() + 1024, 0);
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_text_und_tar() {
        let mut s = String::new();
        J::o(vec![("a", J::s("x\"y\t\u{1}")), ("b", J::A(vec![J::U(1), J::F(0.5), J::N, J::B(true)]))]).schreiben(&mut s);
        assert_eq!(s, r#"{"a":"x\"y\t\u0001","b":[1,0.5,null,true]}"#);
        assert_eq!(praefix_zu("x/aus.vcf.gz").as_deref(), Some("x/aus"));
        assert_eq!(praefix_zu("aus.bcf").as_deref(), Some("aus"));
        assert_eq!(praefix_zu("-"), None);
        let a = tar(&[("a.txt".into(), b"hallo".to_vec())]);
        assert_eq!(a.len() % 512, 0);
        assert_eq!(&a[257..262], b"ustar");
    }
}
