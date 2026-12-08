//! Startet `anno-wgs mcp`, ruft jedes Werkzeug auf dem freien chr21-Ausschnitt auf
//! und prüft die Antworten.

use flate2::read::MultiGzDecoder;
use serde_json::{json, Value};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::process::{Command, Stdio};

const CHR21_LEN: usize = 46_709_983;

fn vorbereiten(dir: &std::path::Path) -> (String, String) {
    let mut s = String::new();
    MultiGzDecoder::new(File::open("tests/data/chr21_44.2-44.5M.fa.gz").unwrap()).read_to_string(&mut s).unwrap();
    let mut lines = s.lines();
    let head = lines.next().unwrap();
    let start: usize = head.split(':').nth(1).unwrap().split('-').next().unwrap().parse().unwrap();
    let mut seq = vec![b'N'; CHR21_LEN];
    let mut p = start - 1;
    for l in lines {
        for b in l.bytes() {
            seq[p] = b.to_ascii_uppercase();
            p += 1;
        }
    }
    let fa = dir.join("ref.fa");
    let mut f = File::create(&fa).unwrap();
    f.write_all(b">chr21\n").unwrap();
    f.write_all(&seq).unwrap();
    f.write_all(b"\n").unwrap();
    std::fs::write(dir.join("ref.fa.fai"), format!("chr21\t{CHR21_LEN}\t7\t{CHR21_LEN}\t{}\n", CHR21_LEN + 1)).unwrap();
    // Zwei Stellen in GENCODE-Transkripten des Ausschnitts, eine Zeile auf einem
    // Chromosom ohne Referenz, ein symbolisches Allel.
    let vcf = dir.join("ein.vcf");
    let mut f = File::create(&vcf).unwrap();
    writeln!(f, "##fileformat=VCFv4.2\n##contig=<ID=chr21,length={CHR21_LEN}>\n##contig=<ID=chrUn_x,length=1000>").unwrap();
    writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1").unwrap();
    writeln!(f, "chr21\t44300010\trs1\tA\tG,<DEL>\t.\tPASS\t.\tGT:GQ\t0/1:4711").unwrap();
    writeln!(f, "chr21\t44300500\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t1|1:4712").unwrap();
    writeln!(f, "chrUn_x\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0/1").unwrap();
    (fa.to_string_lossy().into_owned(), vcf.to_string_lossy().into_owned())
}

#[test]
fn jedes_werkzeug_antwortet() {
    let dir = std::env::temp_dir().join(format!("anno-wgs-mcp-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (fa, vcf) = vorbereiten(&dir);
    let aus = dir.join("aus.vcf.gz").to_string_lossy().into_owned();
    let praefix = dir.join("aus").to_string_lossy().into_owned();
    let mut kind = Command::new(env!("CARGO_BIN_EXE_anno-wgs")).arg("mcp").env_remove("ANNO_PROTOKOLL").stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    let mut ein = kind.stdin.take().unwrap();
    let mut raus = BufReader::new(kind.stdout.take().unwrap());
    let mut id = 0;
    let mut rufen = |methode: &str, params: Value| -> Value {
        id += 1;
        writeln!(ein, "{}", json!({"jsonrpc": "2.0", "id": id, "method": methode, "params": params})).unwrap();
        let mut l = String::new();
        raus.read_line(&mut l).unwrap();
        let v: Value = serde_json::from_str(&l).unwrap();
        assert_eq!(v["id"], id);
        v
    };
    let init = rufen("initialize", json!({"protocolVersion": "2025-06-18"}));
    assert_eq!(init["result"]["serverInfo"]["name"], "anno-wgs");
    let w = rufen("tools/list", json!({}));
    let namen: Vec<&str> = w["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
    assert_eq!(namen, ["run_start", "run_status", "run_cancel", "result_read", "log_read", "explain", "version"]);
    let mut werkzeug = |name: &str, args: Value| -> Value { rufen("tools/call", json!({"name": name, "arguments": args}))["result"].clone() };

    let st = werkzeug("run_start", json!({"input": vcf, "output": aus, "fasta": fa, "gtf": "tests/data/gencode39_ausschnitt.gtf.gz", "threads": 2, "trace": "rs1"}));
    assert_eq!(st["isError"], false, "{st}");
    let lauf = st["structuredContent"]["run_id"].as_str().unwrap().to_string();
    let mut zustand = String::new();
    for _ in 0..600 {
        let s = werkzeug("run_status", json!({"run_id": lauf}));
        zustand = s["structuredContent"]["state"].as_str().unwrap().to_string();
        if zustand != "running" {
            assert_eq!(s["structuredContent"]["counts"]["lines_in"], 3, "{s}");
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(zustand, "finished");
    let s = werkzeug("run_status", json!({"prefix": praefix}));
    assert_eq!(s["structuredContent"]["state"], "finished");

    let r = werkzeug("result_read", json!({"output": aus, "position": "chr21:44300500"}));
    let sc = &r["structuredContent"];
    assert_eq!(sc["matched"], 1, "{r}");
    let satz = &sc["records"][0];
    assert_eq!(satz["pos"], 44300500);
    assert!(satz["info"]["CSQ"].as_array().unwrap().iter().all(|e| e["Allele"] == "T" && e["Consequence"].is_string()));
    assert!(!r.to_string().contains("4712"), "Probenspalte in result_read");
    let r = werkzeug("result_read", json!({"output": aus, "rsid": "rs1"}));
    assert_eq!(r["structuredContent"]["matched"], 1);
    let r = werkzeug("result_read", json!({"output": aus, "region": "chr21:44300000-44300600", "limit": 1}));
    assert_eq!(r["structuredContent"]["matched"], 2);
    assert_eq!(r["structuredContent"]["returned"], 1);

    let l = werkzeug("log_read", json!({"prefix": praefix, "kind": "decision"}));
    assert!(l["structuredContent"]["matched"].as_u64().unwrap() >= 1);
    let e = werkzeug("explain", json!({"prefix": praefix, "subject": "rs1"}));
    assert_eq!(e["isError"], false, "{e}");
    assert_eq!(e["structuredContent"]["trace"].as_array().unwrap().len(), 1);
    assert_eq!(e["structuredContent"]["records"].as_array().unwrap().len(), 1);
    let e = werkzeug("explain", json!({"prefix": praefix, "subject": "HCSQ"}));
    assert!(e["structuredContent"]["summary"][0].as_str().unwrap().starts_with("HCSQ: on"));
    let v = werkzeug("version", json!({}));
    assert_eq!(v["structuredContent"]["log_schema"], "genome.log.v1");
    assert_eq!(v["structuredContent"]["csq_fields"][0], "Allele");
    let c = werkzeug("run_cancel", json!({"run_id": lauf}));
    assert_eq!(c["structuredContent"]["stopped"], false);
    let f = werkzeug("result_read", json!({"output": dir.join("fehlt.vcf").to_string_lossy()}));
    assert_eq!(f["isError"], true);

    let r = rufen("resources/list", json!({}));
    let uris: Vec<String> = r["result"]["resources"].as_array().unwrap().iter().map(|x| x["uri"].as_str().unwrap().to_string()).collect();
    assert!(uris.iter().any(|u| u == "anno-wgs://handbuch/befehle/mcp"));
    assert!(uris.iter().any(|u| u.ends_with("aus.log.jsonl")));
    let r = rufen("resources/read", json!({"uri": "anno-wgs://handbuch/fehler"}));
    assert!(r["result"]["contents"][0]["text"].as_str().unwrap().contains("AW-E010"));
    let r = rufen("resources/read", json!({"uri": format!("file://{}", aus)}));
    assert!(r["error"].is_object(), "Ausgabe-VCF darf keine Ressource sein");
    drop(ein);
    let _ = kind.wait();
    let _ = std::fs::remove_dir_all(&dir);
}
