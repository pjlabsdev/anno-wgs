//! `anno-wgs mcp`: Model-Context-Protocol-Server über stdio (JSON-RPC 2.0, eine
//! Nachricht je Zeile), damit Claude und andere Agenten anno-wgs bedienen und
//! nachlesen können, was es getan hat. Er zeigt dieselben Daten wie Ausgabe-VCF
//! und Protokoll, nie andere, und arbeitet nur auf diesem Rechner: er startet das
//! Programm selbst als Kindprozess und liest Dateien, nichts geht ins Netz.
//! Werkzeuge: run_start, run_status, run_cancel (hält einen Lauf an: die einzige
//! ändernde Aktion), result_read, log_read, explain, version. Ressourcen: die
//! Handbuchseiten und die Dateien der hier gestarteten Läufe.
//! Aus dem Ergebnis gibt der Server nur die Spalten 1 bis 8 heraus, nie Genotypen.

use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::process::{Child, Command, Stdio};

const PROTOKOLL_MCP: &str = "2025-06-18";

/// Handbuchseiten, eingebaut (ein Test prüft, dass jede Seite hier steht).
pub const SEITEN: &[(&str, &str)] = &[
    ("index", include_str!("../docs/handbuch/index.md")),
    ("index.de", include_str!("../docs/handbuch/index.de.md")),
    ("schalter", include_str!("../docs/handbuch/schalter.md")),
    ("schalter.de", include_str!("../docs/handbuch/schalter.de.md")),
    ("fehler", include_str!("../docs/handbuch/fehler.md")),
    ("fehler.de", include_str!("../docs/handbuch/fehler.de.md")),
    ("befehle/annotate", include_str!("../docs/handbuch/befehle/annotate.md")),
    ("befehle/annotate.de", include_str!("../docs/handbuch/befehle/annotate.de.md")),
    ("befehle/mcp", include_str!("../docs/handbuch/befehle/mcp.md")),
    ("befehle/mcp.de", include_str!("../docs/handbuch/befehle/mcp.de.md")),
    ("befehle/paket", include_str!("../docs/handbuch/befehle/paket.md")),
    ("befehle/paket.de", include_str!("../docs/handbuch/befehle/paket.de.md")),
    ("befehle/paketladen", include_str!("../docs/handbuch/befehle/paketladen.md")),
    ("befehle/paketladen.de", include_str!("../docs/handbuch/befehle/paketladen.de.md")),
    ("befehle/validate", include_str!("../docs/handbuch/befehle/validate.md")),
    ("befehle/validate.de", include_str!("../docs/handbuch/befehle/validate.de.md")),
    ("formate/agp", include_str!("../docs/handbuch/formate/agp.md")),
    ("formate/agp.de", include_str!("../docs/handbuch/formate/agp.de.md")),
    ("formate/ausgabe", include_str!("../docs/handbuch/formate/ausgabe.md")),
    ("formate/ausgabe.de", include_str!("../docs/handbuch/formate/ausgabe.de.md")),
    ("formate/awt", include_str!("../docs/handbuch/formate/awt.md")),
    ("formate/awt.de", include_str!("../docs/handbuch/formate/awt.de.md")),
    ("formate/bericht", include_str!("../docs/handbuch/formate/bericht.md")),
    ("formate/bericht.de", include_str!("../docs/handbuch/formate/bericht.de.md")),
    ("formate/paketordner", include_str!("../docs/handbuch/formate/paketordner.md")),
    ("formate/paketordner.de", include_str!("../docs/handbuch/formate/paketordner.de.md")),
    ("formate/protokoll", include_str!("../docs/handbuch/formate/protokoll.md")),
    ("formate/protokoll.de", include_str!("../docs/handbuch/formate/protokoll.de.md")),
    ("verfahren/csq", include_str!("../docs/handbuch/verfahren/csq.md")),
    ("verfahren/csq.de", include_str!("../docs/handbuch/verfahren/csq.de.md")),
    ("verfahren/hcsq", include_str!("../docs/handbuch/verfahren/hcsq.md")),
    ("verfahren/hcsq.de", include_str!("../docs/handbuch/verfahren/hcsq.de.md")),
    ("verfahren/strukturvarianten", include_str!("../docs/handbuch/verfahren/strukturvarianten.md")),
    ("verfahren/strukturvarianten.de", include_str!("../docs/handbuch/verfahren/strukturvarianten.de.md")),
    ("verfahren/tempo", include_str!("../docs/handbuch/verfahren/tempo.md")),
    ("verfahren/tempo.de", include_str!("../docs/handbuch/verfahren/tempo.de.md")),
    ("verfahren/zweiteilung", include_str!("../docs/handbuch/verfahren/zweiteilung.md")),
    ("verfahren/zweiteilung.de", include_str!("../docs/handbuch/verfahren/zweiteilung.de.md")),
    ("verfahren/grch37", include_str!("../docs/handbuch/verfahren/grch37.md")),
    ("verfahren/grch37.de", include_str!("../docs/handbuch/verfahren/grch37.de.md")),
];

struct Lauf {
    praefix: String,
    ausgabe: String,
    kind: Child,
    abgebrochen: bool,
}

struct Server {
    laeufe: BTreeMap<String, Lauf>,
    naechster: u64,
}

fn werkzeuge() -> Value {
    let s = |props: Value, req: &[&str]| json!({"type": "object", "properties": props, "required": req});
    json!([
        {"name": "run_start", "title": "Annotate a VCF",
         "description": "Start anno-wgs annotate on this computer: consequences on GENCODE transcripts like Ensembl VEP 116 (CSQ, HGVS), same-codon haplotype effects (HCSQ), gnomAD 4.1 frequencies, ClinVar and dbSNP rsIDs from a local data pack. Writes the output VCF and its run log PREFIX.log.jsonl (PREFIX = output without .vcf.gz/.bcf). Returns a run_id.",
         "inputSchema": s(json!({
             "input": {"type": "string", "description": "VCF, VCF.gz or BCF"},
             "output": {"type": "string", "description": "output .vcf.gz, .vcf or .bcf"},
             "fasta": {"type": "string", "description": "GRCh38 FASTA with .fai"},
             "pack": {"type": "string", "description": "data pack folder (transcripts, gnomad.agp, clinvar.awt, rsid.awt)"},
             "gtf": {"type": "string"}, "gnomad": {"type": "string"}, "clinvar": {"type": "string"}, "rsid": {"type": "string"},
             "rules": {"type": "string", "enum": ["116", "105"]},
             "threads": {"type": "integer"},
             "trace": {"type": "string", "description": "positions chr:pos or rsIDs to follow in the log, comma separated"}}), &["input", "output", "fasta"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": false, "openWorldHint": false}},
        {"name": "run_status", "title": "Status and progress of a run",
         "description": "State (running, finished, failed, interrupted, cancelled), last step, progress with estimated time left, counts and the error with its code if the run failed. Give run_id, or prefix for any run with a log.",
         "inputSchema": s(json!({"run_id": {"type": "string"}, "prefix": {"type": "string"}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "run_cancel", "title": "Stop a run",
         "description": "Stops a run that this server started. Its partial output stays as OUTPUT.part; the log ends without end_run.",
         "inputSchema": s(json!({"run_id": {"type": "string"}}), &["run_id"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": true, "openWorldHint": false}},
        {"name": "result_read", "title": "Read annotated variants",
         "description": "Records of an output VCF with their annotation, columns 1 to 8 only (never genotypes): CSQ split into named fields per transcript, HCSQ, gnomAD_*, ClinVar_*, dbSNP. Filter by position chr:pos, region chr:start-end, rsID, gene symbol or consequence term; at most limit records (default 20).",
         "inputSchema": s(json!({"output": {"type": "string"}, "position": {"type": "string"}, "region": {"type": "string"}, "rsid": {"type": "string"}, "gene": {"type": "string"}, "consequence": {"type": "string"}, "limit": {"type": "integer"}}), &["output"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "log_read", "title": "Read and filter the run log",
         "description": "Events of PREFIX.log.jsonl (schema genome.log.v1), filtered by kind (header, begin, end, progress, decision, trace, note, warn, error, end_run), step, text contained, and events after a sequence number. At most limit events (default 200), the last ones when more match.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "kind": {"type": "string"}, "step": {"type": "string"}, "contains": {"type": "string"}, "after_seq": {"type": "integer"}, "limit": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "explain", "title": "Explain the annotation of a variant",
         "description": "Everything a run recorded about one variant (chr:pos or rsID) or step (HCSQ, gnomad.agp, compression): decisions with reason, trace events, errors, and the annotated record from the output VCF with CSQ split into fields.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "subject": {"type": "string"}}), &["prefix", "subject"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "version", "title": "Program version",
         "description": "Version and commit of anno-wgs, the schemas and CSQ fields it writes, the consequence rules it supports, and every switch with its default.",
         "inputSchema": s(json!({}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}}
    ])
}

fn log_lesen(praefix: &str) -> Result<Vec<Value>, String> {
    let p = format!("{praefix}.log.jsonl");
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
    Ok(s.lines().filter_map(|l| serde_json::from_str(l).ok()).collect())
}

fn arg<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(|v| v.as_str()).filter(|s| !s.is_empty())
}

/// Eine Ausgabezeile als JSON: Spalten 1 bis 8, CSQ/HCSQ nach Feldnamen zerlegt.
fn satz(l: &str, csq: &[String], hcsq: &[String]) -> Value {
    let t: Vec<&str> = l.splitn(9, '\t').collect();
    let mut info = serde_json::Map::new();
    for f in t.get(7).copied().unwrap_or("").split(';') {
        let (k, v) = f.split_once('=').unwrap_or((f, ""));
        let namen = match k {
            "CSQ" => csq,
            "HCSQ" => hcsq,
            _ => {
                info.insert(k.to_string(), json!(v));
                continue;
            }
        };
        let eintraege: Vec<Value> = v
            .split(',')
            .map(|e| {
                let m: serde_json::Map<String, Value> = namen.iter().zip(e.split('|')).filter(|(_, x)| !x.is_empty()).map(|(n, x)| (n.clone(), json!(x))).collect();
                Value::Object(m)
            })
            .collect();
        info.insert(k.to_string(), json!(eintraege));
    }
    json!({"chrom": t.first(), "pos": t.get(1).and_then(|p| p.parse::<u64>().ok()), "id": t.get(2), "ref": t.get(3), "alt": t.get(4), "qual": t.get(5), "filter": t.get(6), "info": info})
}

/// Feldnamen aus `##INFO=<ID=X,...Format: a|b|c">`.
fn felder(kopf: &str, id: &str) -> Vec<String> {
    kopf.lines()
        .find(|l| l.starts_with(&format!("##INFO=<ID={id},")))
        .and_then(|l| l.split("Format: ").nth(1))
        .map(|f| f.trim_end_matches(['"', '>']).split('|').map(|s| s.trim().to_string()).collect())
        .unwrap_or_default()
}

/// Sätze einer Ausgabe lesen, gefiltert; höchstens `limit`.
fn saetze(ausgabe: &str, filter: &dyn Fn(&str) -> bool, limit: usize) -> Result<(Vec<Value>, u64), String> {
    let mut r = crate::annotate::vcf_oeffnen(std::path::Path::new(ausgabe), 2).map_err(|e| format!("{ausgabe}: {e}"))?;
    let kopf = r.header.to_vcf_text();
    let (csq, hcsq) = (felder(&kopf, "CSQ"), felder(&kopf, "HCSQ"));
    let (mut v, mut n) = (vec![], 0u64);
    let mut b = Vec::new();
    while r.read_line(&mut b).map_err(|e| format!("{ausgabe}: {e}"))? {
        let l = String::from_utf8_lossy(&b);
        if filter(&l) {
            n += 1;
            if v.len() < limit {
                v.push(satz(&l, &csq, &hcsq));
            }
        }
    }
    Ok((v, n))
}

/// Filter für chr:pos, chr:start-end oder rsID (in ID oder dbSNP=).
fn stellen_filter(position: Option<String>, region: Option<String>, rsid: Option<String>) -> Result<impl Fn(&str) -> bool, String> {
    let bereich = match region.as_deref().or(position.as_deref()) {
        Some(r) => {
            let (c, p) = r.rsplit_once(':').ok_or(format!("{r}: expected chr:pos or chr:start-end"))?;
            let (a, b) = p.split_once('-').unwrap_or((p, p));
            let zahl = |x: &str| x.replace(',', "").parse::<u64>().map_err(|_| format!("{r}: not a position"));
            Some((c.to_string(), zahl(a)?, zahl(b)?))
        }
        None => None,
    };
    let rs = rsid.map(|r| r.trim_start_matches("rs").to_string());
    Ok(move |l: &str| {
        let mut t = l.splitn(9, '\t');
        let (c, p, id) = (t.next().unwrap_or(""), t.next().unwrap_or(""), t.next().unwrap_or(""));
        if let Some((bc, a, b)) = &bereich {
            if c != bc || !p.parse::<u64>().is_ok_and(|p| p >= *a && p <= *b) {
                return false;
            }
        }
        if let Some(r) = &rs {
            let info = t.nth(4).unwrap_or("");
            let treffer = |x: &str| x.trim_start_matches("rs") == r;
            if !id.split(';').any(treffer) && !info.split(';').filter_map(|f| f.strip_prefix("dbSNP=")).flat_map(|x| x.split(',')).any(treffer) {
                return false;
            }
        }
        true
    })
}

impl Server {
    fn status(&mut self, lauf_id: Option<&str>, praefix: Option<&str>) -> Result<Value, String> {
        let (praefix, mut zustand) = match lauf_id {
            Some(id) => {
                let r = self.laeufe.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let st = match r.kind.try_wait() {
                    Ok(None) => "running",
                    Ok(Some(_)) if r.abgebrochen => "cancelled",
                    Ok(Some(e)) if e.success() => "finished",
                    Ok(Some(_)) => "failed",
                    Err(_) => "unknown",
                };
                (r.praefix.clone(), Some(st))
            }
            None => (praefix.ok_or("give run_id or prefix")?.to_string(), None),
        };
        let ev = log_lesen(&praefix).unwrap_or_default();
        let letztes = |k: &str| ev.iter().rev().find(|e| e["kind"] == k).cloned();
        let fehler = letztes("error");
        let ende = letztes("end_run");
        if zustand.is_none() {
            zustand = Some(if fehler.is_some() {
                "failed"
            } else if ende.is_some() {
                "finished"
            } else if ev.is_empty() {
                "no log"
            } else {
                "running or interrupted"
            });
        }
        let schritt = ev.iter().rev().find(|e| e["kind"] == "begin" || e["kind"] == "end").map(|e| json!({"step": e["step"], "kind": e["kind"], "t": e["t"]}));
        let zaehlung = ev.iter().rev().find(|e| e["kind"] == "end" && e["step"] == "annotate").map(|e| e["counts"].clone());
        Ok(json!({"prefix": praefix, "state": zustand, "progress": letztes("progress"), "last_step": schritt, "counts": zaehlung, "error": fehler, "end": ende, "events": ev.len()}))
    }

    /// Ausgabedatei zu einem Präfix: aus dem Lauf hier oder aus `end_run.outputs`.
    fn ausgabe_zu(&self, praefix: &str) -> Option<String> {
        if let Some(r) = self.laeufe.values().find(|r| r.praefix == praefix) {
            return Some(r.ausgabe.clone());
        }
        let ev = log_lesen(praefix).ok()?;
        let name = ev.iter().find(|e| e["kind"] == "header")?["parameters"]["output"].as_str()?.to_string();
        let ordner = std::path::Path::new(praefix).parent().unwrap_or(std::path::Path::new(""));
        let p = ordner.join(name);
        p.is_file().then(|| p.to_string_lossy().into_owned())
    }

    fn aufruf(&mut self, name: &str, a: &Value) -> Result<Value, String> {
        match name {
            "run_start" => {
                let input = arg(a, "input").ok_or("input missing")?;
                let output = arg(a, "output").ok_or("output missing")?;
                let fasta = arg(a, "fasta").ok_or("fasta missing")?;
                let praefix = crate::protokoll::praefix_zu(output).ok_or("output must be a file, not -")?;
                let mut args: Vec<String> = ["annotate", "-i", input, "-o", output, "--fasta", fasta].map(String::from).to_vec();
                for (k, o) in [("pack", "--paket"), ("gtf", "--gtf"), ("gnomad", "--gnomad"), ("clinvar", "--clinvar"), ("rsid", "--rsid"), ("rules", "--regeln"), ("trace", "--trace")] {
                    if let Some(v) = arg(a, k) {
                        args.extend([o.to_string(), v.to_string()]);
                    }
                }
                if let Some(t) = a.get("threads").and_then(|v| v.as_u64()) {
                    args.extend(["--threads".into(), t.to_string()]);
                }
                let exe = std::env::current_exe().map_err(|e| e.to_string())?;
                let kind = Command::new(exe).args(&args).env_remove("ANNO_PROTOKOLL").stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
                self.naechster += 1;
                let id = format!("run{}", self.naechster);
                self.laeufe.insert(id.clone(), Lauf { praefix: praefix.clone(), ausgabe: output.into(), kind, abgebrochen: false });
                Ok(json!({"run_id": id, "prefix": praefix, "output": output, "log": format!("{praefix}.log.jsonl")}))
            }
            "run_status" => self.status(arg(a, "run_id"), arg(a, "prefix")),
            "run_cancel" => {
                let id = arg(a, "run_id").ok_or("run_id missing")?;
                let r = self.laeufe.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let lief = matches!(r.kind.try_wait(), Ok(None));
                if lief {
                    r.abgebrochen = true;
                    let _ = r.kind.kill();
                    let _ = r.kind.wait();
                }
                Ok(json!({"run_id": id, "stopped": lief, "note": if lief { "run stopped; partial output stays as OUTPUT.part" } else { "the run had already ended" }}))
            }
            "result_read" => {
                let ausgabe = arg(a, "output").ok_or("output missing")?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(20) as usize;
                let stelle = stellen_filter(arg(a, "position").map(String::from), arg(a, "region").map(String::from), arg(a, "rsid").map(String::from))?;
                let gen = arg(a, "gene").map(|g| format!("|{g}|"));
                let folge = arg(a, "consequence").map(String::from);
                let f = |l: &str| {
                    stelle(l)
                        && gen.as_ref().is_none_or(|g| l.split('\t').nth(7).is_some_and(|i| i.contains(g.as_str())))
                        && folge.as_ref().is_none_or(|c| l.split('\t').nth(7).is_some_and(|i| i.split(['|', '&']).any(|x| x == c)))
                };
                let (v, n) = saetze(ausgabe, &f, limit)?;
                Ok(json!({"matched": n, "returned": v.len(), "records": v}))
            }
            "log_read" => {
                let praefix = arg(a, "prefix").ok_or("prefix missing")?;
                let ev = log_lesen(praefix)?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(200) as usize;
                let nach = a.get("after_seq").and_then(|v| v.as_u64()).unwrap_or(0);
                let (art, schritt, enthaelt) = (arg(a, "kind"), arg(a, "step"), arg(a, "contains"));
                let m: Vec<&Value> = ev
                    .iter()
                    .filter(|e| e["seq"].as_u64().unwrap_or(0) > nach)
                    .filter(|e| art.is_none_or(|k| e["kind"] == k))
                    .filter(|e| schritt.is_none_or(|s| e["step"] == s))
                    .filter(|e| enthaelt.is_none_or(|c| e.to_string().contains(c)))
                    .collect();
                let n = m.len();
                Ok(json!({"matched": n, "returned": n.min(limit), "events": m[n.saturating_sub(limit)..]}))
            }
            "explain" => {
                let praefix = arg(a, "prefix").ok_or("prefix missing")?;
                let g = arg(a, "subject").ok_or("subject missing")?;
                let ev = log_lesen(praefix)?;
                let key = g.to_ascii_lowercase();
                let passt = |e: &&Value| e["subject"].as_str().is_some_and(|s| s.to_ascii_lowercase() == key);
                let entscheidungen: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "decision").filter(passt).collect();
                let spur: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "trace").filter(passt).collect();
                let fehler: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "error").collect();
                // Die Stelle selbst aus der Ausgabe (chr:pos oder rsID).
                let ist_stelle = g.contains(':') || key.starts_with("rs");
                let saetze_v = match (ist_stelle, self.ausgabe_zu(praefix)) {
                    (true, Some(aus)) => {
                        let f = if g.contains(':') { stellen_filter(Some(g.to_string()), None, None)? } else { stellen_filter(None, None, Some(g.to_string()))? };
                        saetze(&aus, &f, 20)?.0
                    }
                    _ => vec![],
                };
                if entscheidungen.is_empty() && spur.is_empty() && saetze_v.is_empty() {
                    return Err(format!("nothing recorded about {g}; give chr:pos, an rsID, or a decision subject such as HCSQ, gnomad.agp, compression"));
                }
                let summe: Vec<String> = entscheidungen.iter().map(|d| format!("{}: {} because {}", d["subject"].as_str().unwrap_or(""), d["decision"].as_str().unwrap_or(""), d["reason"].as_str().unwrap_or(""))).collect();
                Ok(json!({"subject": g, "summary": summe, "decisions": entscheidungen, "trace": spur, "errors": fehler, "records": saetze_v}))
            }
            "version" => Ok(json!({
                "tool": "anno-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": crate::protokoll::commit(),
                "log_schema": crate::protokoll::SCHEMA,
                "csq_fields": crate::annotate::CSQ_FIELDS.split('|').collect::<Vec<_>>(),
                "hcsq_fields": crate::haplo::HCSQ_FIELDS.split('|').collect::<Vec<_>>(),
                "rules": ["116 (default, Ensembl VEP 116)", "105 (Ensembl VEP 105)"],
                "switches": crate::protokoll::SCHALTER.iter().map(|(k, d)| json!({"name": k, "default": d})).collect::<Vec<_>>(),
            })),
            _ => Err(format!("unknown tool {name}")),
        }
    }

    fn dateien_eines_laufs(r: &Lauf) -> Vec<(String, &'static str)> {
        vec![(r.ausgabe.clone(), "text/plain"), (format!("{}.log.jsonl", r.praefix), "application/jsonl"), (format!("{}.log.txt", r.praefix), "text/plain")]
    }

    fn ressourcen(&self) -> Value {
        let mut v: Vec<Value> = SEITEN.iter().map(|(n, _)| json!({"uri": format!("anno-wgs://handbuch/{n}"), "name": format!("Manual: {n}"), "mimeType": "text/markdown"})).collect();
        for (id, r) in &self.laeufe {
            // die Ausgabe-VCF ist groß und enthält Genotypen: nur Protokolle als Ressource
            for (p, mime) in Self::dateien_eines_laufs(r).into_iter().skip(1) {
                if std::path::Path::new(&p).is_file() {
                    v.push(json!({"uri": format!("file://{}", abs(&p)), "name": format!("{id}: {}", p.rsplit(['/', '\\']).next().unwrap_or(&p)), "mimeType": mime}));
                }
            }
        }
        json!(v)
    }

    fn ressource_lesen(&self, uri: &str) -> Result<Value, String> {
        if let Some(n) = uri.strip_prefix("anno-wgs://handbuch/") {
            let (_, t) = SEITEN.iter().find(|(k, _)| *k == n).ok_or(format!("no manual page {n}"))?;
            return Ok(json!({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": t}]}));
        }
        let p = uri.strip_prefix("file://").ok_or("unknown resource")?;
        let ok = self.laeufe.values().any(|r| Self::dateien_eines_laufs(r).into_iter().skip(1).any(|(d, _)| abs(&d) == p));
        if !ok {
            return Err("only the log files of runs started by this server can be read; use result_read for the output".into());
        }
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Ok(json!({"contents": [{"uri": uri, "text": t}]}))
    }

    fn behandeln(&mut self, m: &Value) -> Option<Value> {
        let id = m.get("id").cloned();
        let methode = m["method"].as_str().unwrap_or("");
        let p = &m["params"];
        let res: Result<Value, (i64, String)> = match methode {
            "initialize" => Ok(json!({
                "protocolVersion": p["protocolVersion"].as_str().unwrap_or(PROTOKOLL_MCP),
                "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}},
                "serverInfo": {"name": "anno-wgs", "title": "anno-wgs variant annotation", "version": env!("CARGO_PKG_VERSION")},
                "instructions": "Variant annotation on this computer, without network: consequences on GENCODE transcripts like Ensembl VEP 116 (CSQ, HGVS), same-codon haplotype effects (HCSQ), gnomAD 4.1 frequencies, ClinVar and dbSNP rsIDs. Start with run_start, follow with run_status, then read result_read (filter by position, rsID, gene or consequence) and explain. Research use only."
            })),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": werkzeuge()})),
            "tools/call" => {
                let name = p["name"].as_str().unwrap_or("");
                let args = p.get("arguments").cloned().unwrap_or(json!({}));
                Ok(match self.aufruf(name, &args) {
                    Ok(v) => json!({"content": [{"type": "text", "text": serde_json::to_string_pretty(&v).unwrap_or_default()}], "structuredContent": v, "isError": false}),
                    Err(e) => json!({"content": [{"type": "text", "text": e}], "isError": true}),
                })
            }
            "resources/list" => Ok(json!({"resources": self.ressourcen()})),
            "resources/read" => self.ressource_lesen(p["uri"].as_str().unwrap_or("")).map_err(|e| (-32002, e)),
            _ if id.is_none() => return None,
            _ => Err((-32601, format!("method not found: {methode}"))),
        };
        let id = id?;
        Some(match res {
            Ok(r) => json!({"jsonrpc": "2.0", "id": id, "result": r}),
            Err((c, e)) => json!({"jsonrpc": "2.0", "id": id, "error": {"code": c, "message": e}}),
        })
    }
}

fn abs(p: &str) -> String {
    let pb = std::path::Path::new(p);
    let voll = if pb.is_absolute() { pb.to_path_buf() } else { std::env::current_dir().map(|d| d.join(pb)).unwrap_or(pb.to_path_buf()) };
    voll.to_string_lossy().into_owned()
}

pub fn run() {
    let mut s = Server { laeufe: BTreeMap::new(), naechster: 0 };
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for zeile in stdin.lock().lines() {
        let Ok(zeile) = zeile else { break };
        if zeile.trim().is_empty() {
            continue;
        }
        let antwort = match serde_json::from_str::<Value>(&zeile) {
            Ok(Value::Array(stapel)) => {
                let r: Vec<Value> = stapel.iter().filter_map(|m| s.behandeln(m)).collect();
                (!r.is_empty()).then(|| json!(r))
            }
            Ok(m) => s.behandeln(&m),
            Err(e) => Some(json!({"jsonrpc": "2.0", "id": null, "error": {"code": -32700, "message": format!("parse error: {e}")}})),
        };
        if let Some(r) = antwort {
            let _ = writeln!(out, "{r}");
            let _ = out.flush();
        }
    }
    // hier gestartete Läufe enden mit dem Server
    for r in s.laeufe.values_mut() {
        if matches!(r.kind.try_wait(), Ok(None)) {
            let _ = r.kind.kill();
        }
    }
}

pub fn werkzeug_namen() -> Vec<String> {
    werkzeuge().as_array().map(|a| a.iter().filter_map(|t| t["name"].as_str().map(String::from)).collect()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    #[test]
    fn jedes_werkzeug_im_handbuch() {
        let doc = include_str!("../docs/handbuch/befehle/mcp.md");
        for t in super::werkzeug_namen() {
            assert!(doc.contains(&format!("## {t}")), "Werkzeug {t} fehlt in docs/handbuch/befehle/mcp.md");
        }
    }

    #[test]
    fn jede_handbuchseite_eingebaut() {
        fn alle(d: &std::path::Path, basis: &std::path::Path, v: &mut Vec<String>) {
            for e in std::fs::read_dir(d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    alle(&p, basis, v);
                } else if p.extension().is_some_and(|x| x == "md") {
                    v.push(p.strip_prefix(basis).unwrap().with_extension("").to_string_lossy().replace('\\', "/"));
                }
            }
        }
        let basis = std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/handbuch"));
        let mut v = vec![];
        alle(basis, basis, &mut v);
        for n in v {
            assert!(super::SEITEN.iter().any(|(k, _)| *k == n), "Handbuchseite {n} fehlt in mcp::SEITEN");
        }
    }
}
