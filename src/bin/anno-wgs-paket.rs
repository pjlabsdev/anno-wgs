//! Bausteine für das Datenpaket. Vorerst: gnomAD joint v4.1 auf die Felder
//! des Pakets kürzen (TSV), gelesen als VCF/VCF.gz/BCF über gc-io.
//!
//! anno-wgs-paket gnomad <joint.vcf.bgz|-> <aus.tsv>
//! anno-wgs-paket packen <aus.agp> <chrN.tsv[.gz]>...   (Format: src/paket.rs)
//! anno-wgs-paket pruefen <paket.agp> <chrN.tsv[.gz]>... (jede Variante mit AC>0 zurücklesen)
//! anno-wgs-paket clinvar <clinvar.vcf.gz> <aus.awt>       (Format: src/tabelle.rs)
//! anno-wgs-paket clinvar-pruefen <clinvar.awt> <clinvar.vcf.gz>
//! anno-wgs-paket zusammenfuegen <aus.agp> <teil.agp>...   (gleichzeitig gepackte Teile)
//! anno-wgs-paket dbsnp <dbsnp.vcf.bgz|-> <aus.awt>   (rsIDs je Allel, Zusatzpaket)
//! anno-wgs-paket dbsnp-pruefen <rsid.awt> <dbsnp.vcf.bgz>   (jedes Allel zurücklesen)
//! anno-wgs-paket transkripte <gencode.gtf.gz> <aus.gtf.gz>  (nur die Zeilen, die annotate liest)
//! anno-wgs-paket umpacken <ein.agp|ein.awt> <aus> [threads]  (ins Format 2, jeder Block geprüft)
//! anno-wgs-paket zweiteilen <ein.agp> <aus.agp> [schwelle] [threads]  (häufig/selten, AF-Schwelle 1e-4)
//! anno-wgs-paket zweiteilen <ein.awt> <aus.awt> <gnomad-frequent.agp> [threads]  (rsIDs nach gnomAD)

//! anno-wgs-paket manifest <liste.tsv> <version> <quelle-url> [teile-ordner]   (Manifest für `anno-wgs paket laden`)

/// Blockgröße des seltenen Teils: 4.096 Einträge (30 gnomAD-Stichprobenblöcke,
/// nur seltene Einträge: 5,59 B je Eintrag bei 65.536, 6,11 bei 4.096, 6,46 bei 2.048).
const KLEIN: usize = 4096;

use std::io::{BufWriter, Write};

/// Felder je Variante, Reihenfolge der Ausgabespalten nach CHROM POS REF ALT FILTER.
const FELDER: [&str; 23] = [
    "AC_joint", "AN_joint", "nhomalt_joint", "fafmax_faf95_max_joint", "grpmax_joint",
    "AC_joint_afr", "AN_joint_afr", "AC_joint_amr", "AN_joint_amr", "AC_joint_asj", "AN_joint_asj",
    "AC_joint_eas", "AN_joint_eas", "AC_joint_fin", "AN_joint_fin", "AC_joint_mid", "AN_joint_mid",
    "AC_joint_nfe", "AN_joint_nfe", "AC_joint_sas", "AN_joint_sas", "exomes_filters", "genomes_filters",
];

fn gnomad(inp: &str, out: &str) -> std::io::Result<u64> {
    let mut r = if inp == "-" {
        gc_io::vcf::Reader::new(std::io::stdin(), 3)?
    } else {
        gc_io::vcf::Reader::open(inp, 3)?
    };
    let mut w = BufWriter::with_capacity(1 << 22, std::fs::File::create(out)?);
    let mut line = Vec::new();
    let mut n = 0u64;
    while r.read_line(&mut line)? {
        let mut t = line.splitn(9, |&c| c == b'\t');
        let c: Vec<&[u8]> = (0..8).map(|_| t.next().unwrap_or(b".")).collect();
        let mut werte: [&[u8]; 23] = [b"."; 23];
        for kv in c[7].split(|&b| b == b';') {
            let (k, v) = match memchr(b'=', kv) {
                Some(i) => (&kv[..i], &kv[i + 1..]),
                None => (kv, &b"1"[..]),
            };
            if let Some(i) = FELDER.iter().position(|f| f.as_bytes() == k) {
                werte[i] = v;
            }
        }
        for (i, x) in [c[0], c[1], c[3], c[4], c[6]].iter().enumerate() {
            if i > 0 {
                w.write_all(b"\t")?;
            }
            w.write_all(x)?;
        }
        for x in &werte {
            w.write_all(b"\t")?;
            w.write_all(x)?;
        }
        w.write_all(b"\n")?;
        n += 1;
    }
    w.flush()?;
    Ok(n)
}

fn tsv_lesen(p: &str) -> std::io::Result<Box<dyn std::io::BufRead>> {
    let f = std::fs::File::open(p)?;
    Ok(if p.ends_with(".gz") {
        Box::new(std::io::BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f)))
    } else {
        Box::new(std::io::BufReader::with_capacity(1 << 20, f))
    })
}

fn packen(out: &str, ein: &[String]) -> std::io::Result<u64> {
    use std::io::BufRead;
    let tmp = format!("{out}.tmp");
    let mut s = anno_wgs::paket::Schreiber::new(BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?))?;
    let mut n = 0u64;
    for p in ein {
        for l in tsv_lesen(p)?.lines() {
            if let Some((c, e)) = anno_wgs::paket::tsv_eintrag(&l?)? {
                s.add(&c, e)?;
                n += 1;
            }
        }
        eprintln!("anno-wgs-paket: {p} packed, {n} variants so far");
    }
    s.finish()?;
    // Erst nach vollständigem Schreiben umbenennen: halbfertige Pakete gelten nie als fertig.
    std::fs::rename(&tmp, out)?;
    Ok(n)
}

fn pruefen(pak: &str, ein: &[String]) -> std::io::Result<(u64, u64)> {
    use std::io::BufRead;
    let mut pk = anno_wgs::paket::Paket::open(pak)?;
    let (mut n, mut falsch) = (0u64, 0u64);
    let (mut bi, mut ei) = (0usize, 0usize);
    let mut gesehen: Vec<String> = Vec::new();
    for p in ein {
        for l in tsv_lesen(p)?.lines() {
            let l = l?;
            let Some((c, e)) = anno_wgs::paket::tsv_eintrag(&l)? else { continue };
            n += 1;
            // Neues Chromosom: am ersten Block dieses Chromosoms beginnen, damit
            // sich die Chromosomen getrennt (auch gleichzeitig) prüfen lassen.
            if gesehen.last() != Some(&c) {
                if gesehen.contains(&c) {
                    return Err(std::io::Error::other(format!("{c} kommt in der Eingabe zweimal vor")));
                }
                gesehen.push(c.clone());
                bi = pk.bloecke.iter().position(|b| b.chrom == c).unwrap_or(pk.bloecke.len());
                ei = 0;
            }
            // Paket der Reihe nach lesen: gleiche Reihenfolge wie die Eingabe.
            while bi < pk.bloecke.len() && ei >= pk.bloecke[bi].n as usize {
                bi += 1;
                ei = 0;
            }
            let ok = bi < pk.bloecke.len() && pk.bloecke[bi].chrom == c && {
                let z = &pk.block(bi)?[ei];
                let soll = anno_wgs::paket::tsv_zeile(&c, &e);
                let ist = anno_wgs::paket::tsv_zeile(&c, z);
                // Gegen die Originalzeile: alle Spalten gleich außer nicht gespeicherter Gruppen-AN.
                let orig: Vec<&str> = l.split('\t').collect();
                let neu: Vec<&str> = ist.split('\t').collect();
                soll == ist && orig.len() == neu.len() && orig.iter().zip(&neu).all(|(a, b)| a == b || *b == "-")
            };
            ei += 1;
            if !ok {
                falsch += 1;
                if falsch <= 10 {
                    eprintln!("different: {l}");
                }
            }
        }
    }
    let gesamt: u64 = pk.bloecke.iter().filter(|b| gesehen.contains(&b.chrom)).map(|b| b.n as u64).sum();
    if gesamt != n {
        eprintln!("the pack has {gesamt} variants for these chromosomes, the input {n}");
        falsch += gesamt.abs_diff(n);
    }
    Ok((n, falsch))
}

fn clinvar_pruefen(tab: &str, inp: &str) -> std::io::Result<(u64, u64)> {
    let mut t = anno_wgs::tabelle::Tabelle::open(tab)?;
    let mut r = gc_io::vcf::Reader::open(inp, 3)?;
    let (mut n, mut falsch) = (0u64, 0u64);
    let mut line = Vec::new();
    while r.read_line(&mut line)? {
        let Some((c, z)) = anno_wgs::tabelle::clinvar_zeile(&line) else { continue };
        n += 1;
        if !t.suche(&c, z.pos, &z.r#ref, &z.alt)?.contains(&z) {
            falsch += 1;
            if falsch <= 10 {
                eprintln!("missing: {}", String::from_utf8_lossy(&line[..line.len().min(120)]));
            }
        }
    }
    let gesamt: u64 = t.bloecke.iter().map(|b| b.n as u64).sum();
    if gesamt != n {
        eprintln!("the table has {gesamt} lines, the input {n}");
        falsch += gesamt.abs_diff(n);
    }
    Ok((n, falsch))
}

/// GTF auf die Merkmale kürzen, die `tx::read_gtf` liest; die Zeilen bleiben
/// unverändert, das Ergebnis von annotate ist damit dasselbe.
/// Attribute, die annotate aus der GTF liest (src/tx.rs), dazu alle "tag".
const GTF_ATTRIBUTE: [&str; 9] = ["gene_id", "transcript_id", "gene_name", "hgnc_id", "transcript_type", "transcript_support_level", "exon_number", "protein_id", "ccdsid"];

/// Nur die Attribute behalten, die annotate liest; Reihenfolge bleibt. Das
/// Paket-GTF schrumpft so von 2,86 GB auf ein Viertel (entpackt), und das
/// Einlesen beim Start wird entsprechend schneller.
fn attribute_kuerzen(l: &str) -> String {
    let Some((vorn, attr)) = l.rsplit_once('\t') else { return l.to_string() };
    let transkript = l.split('\t').nth(2) == Some("transcript");
    let mut o = String::with_capacity(l.len());
    o.push_str(vorn);
    o.push('\t');
    let mut erste = true;
    for part in attr.split(';') {
        let p = part.trim();
        let k = p.split_once(' ').map_or(p, |x| x.0);
        // Nur die Zeile "transcript" liefert Kopfdaten und Tags; die übrigen
        // brauchen transcript_id, exon_number (exon), protein_id und ccdsid (CDS).
        let noetig = if transkript { k == "tag" || GTF_ATTRIBUTE.contains(&k) } else { matches!(k, "transcript_id" | "exon_number" | "protein_id" | "ccdsid") };
        if p.is_empty() || !noetig {
            continue;
        }
        if !erste {
            o.push(' ');
        }
        erste = false;
        o.push_str(p);
        o.push(';');
    }
    o
}

fn transkripte(inp: &str, out: &str) -> std::io::Result<(u64, u64)> {
    use std::io::BufRead;
    // ANNO_GTF_KURZ=0: alle Attribute behalten (wie bis 2026-12-05).
    let kurz = std::env::var("ANNO_GTF_KURZ").map(|v| v != "0").unwrap_or(true);
    let tmp = format!("{out}.tmp");
    // BGZF (ANNO_GTF_BGZF=0: gzip am Stück wie bisher): annotate entpackt es auf
    // mehreren Threads.
    let datei = BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
    let gzip = std::env::var("ANNO_GTF_BGZF").is_ok_and(|v| v == "0");
    let (mut gz, mut bg) = (None, None);
    if gzip {
        gz = Some(flate2::write::GzEncoder::new(datei, flate2::Compression::best()));
    } else {
        bg = Some(gc_io::bgzf::MtWriter::new(datei, std::thread::available_parallelism().map_or(4, |n| n.get()), 9));
    }
    let w: &mut dyn Write = match (&mut gz, &mut bg) {
        (Some(g), _) => g,
        (_, Some(b)) => b,
        _ => unreachable!(),
    };
    let (mut n, mut behalten) = (0u64, 0u64);
    for l in tsv_lesen(inp)?.lines() {
        let l = l?;
        n += 1;
        let f = l.split('\t').nth(2).unwrap_or("");
        if l.starts_with('#') || matches!(f, "transcript" | "exon" | "CDS" | "stop_codon" | "Selenocysteine") {
            let l = if kurz && !l.starts_with('#') { attribute_kuerzen(&l) } else { l };
            w.write_all(l.as_bytes())?;
            w.write_all(b"\n")?;
            behalten += 1;
        }
    }
    match (gz, bg) {
        (Some(g), _) => g.finish()?.flush()?,
        (_, Some(b)) => b.finish()?.flush()?,
        _ => unreachable!(),
    }
    std::fs::rename(&tmp, out)?;
    Ok((n, behalten))
}

/// Teilpakete (je ein oder mehrere Chromosomen, gleichzeitig gepackt) zu einem
/// Paket zusammenfügen: Blöcke werden unverändert kopiert, nur das Verzeichnis neu.
fn zusammenfuegen(out: &str, teile: &[String]) -> std::io::Result<u64> {
    use std::io::{Read, Seek, SeekFrom};
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
    w.write_all(anno_wgs::paket::MAGIC)?;
    let mut pos = anno_wgs::paket::MAGIC.len() as u64;
    let mut alle: Vec<anno_wgs::paket::BlockInfo> = Vec::new();
    for t in teile {
        let pk = anno_wgs::paket::Paket::open(t)?;
        let mut f = std::fs::File::open(t)?;
        for b in &pk.bloecke {
            if alle.iter().any(|x| x.chrom == b.chrom) && alle.last().map(|x| &x.chrom) != Some(&b.chrom) {
                return Err(std::io::Error::other(format!("{} in zwei Teilen", b.chrom)));
            }
            let mut d = vec![0u8; b.laenge as usize];
            f.seek(SeekFrom::Start(b.beginn))?;
            f.read_exact(&mut d)?;
            w.write_all(&d)?;
            alle.push(anno_wgs::paket::BlockInfo { chrom: b.chrom.clone(), erste: b.erste, letzte: b.letzte, n: b.n, beginn: pos, laenge: b.laenge });
            pos += b.laenge;
        }
    }
    anno_wgs::paket::verzeichnis_schreiben(&mut w, &alle, pos)?;
    w.flush()?;
    drop(w);
    // Probe: das Ergebnis muss sich öffnen lassen und gleich viele Varianten haben.
    let n: u64 = anno_wgs::paket::Paket::open(&tmp)?.bloecke.iter().map(|b| b.n as u64).sum();
    std::fs::rename(&tmp, out)?;
    Ok(n)
}

/// RefSeq-Name eines GRCh38-Chromosoms (NC_000001.11) als chr-Name.
fn refseq_chrom(c: &[u8]) -> Option<String> {
    let s = std::str::from_utf8(c).ok()?;
    let n: u32 = s.strip_prefix("NC_0000")?.split('.').next()?.parse().ok()?;
    match n {
        1..=22 => Some(format!("chr{n}")),
        23 => Some("chrX".into()),
        24 => Some("chrY".into()),
        _ if s.starts_with("NC_012920") => Some("chrM".into()),
        _ => None,
    }
}

/// dbSNP-VCF (RefSeq-Namen) zu einer Tabelle mit einem Feld RS (Zahl ohne "rs",
/// mehrere IDs mit ';'). Je ALT eine Zeile, REF/ALT minimal wie gnomAD.
fn dbsnp(inp: &str, out: &str) -> std::io::Result<u64> {
    use anno_wgs::tabelle::{Schreiber, Zeile};
    let mut r = if inp == "-" { gc_io::vcf::Reader::new(std::io::stdin(), 3)? } else { gc_io::vcf::Reader::open(inp, 3)? };
    let tmp = format!("{out}.tmp");
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut s = Schreiber::new(BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?), &["RS"])?.mit_threads(threads);
    // Kürzen schiebt Positionen nur nach hinten: alles vor der aktuellen
    // VCF-Position ist endgültig und kann sortiert geschrieben werden.
    let mut puffer: Vec<Zeile> = Vec::new();
    let mut chrom = String::new();
    let mut n = 0u64;
    let leeren = |s: &mut Schreiber<_>, puffer: &mut Vec<Zeile>, chrom: &str, bis: u32| -> std::io::Result<u64> {
        puffer.sort_by_key(|z| z.pos);
        let k = puffer.partition_point(|z| z.pos < bis);
        let mut m = 0;
        for z in puffer.drain(..k) {
            s.add(chrom, z)?;
            m += 1;
        }
        Ok(m)
    };
    let mut line = Vec::new();
    while r.read_line(&mut line)? {
        let t: Vec<&[u8]> = line.splitn(6, |&c| c == b'\t').collect();
        if t.len() < 5 {
            continue;
        }
        let Some(c) = refseq_chrom(t[0]) else { continue };
        let Some(pos) = std::str::from_utf8(t[1]).ok().and_then(|p| p.parse::<u32>().ok()) else { continue };
        if c != chrom {
            n += leeren(&mut s, &mut puffer, &chrom, u32::MAX)?;
            chrom = c;
        } else if puffer.len() > 4096 {
            n += leeren(&mut s, &mut puffer, &chrom, pos)?;
        }
        let rs: Vec<u8> = t[2].split(|&c| c == b';').map(|x| x.strip_prefix(b"rs").unwrap_or(x)).collect::<Vec<_>>().join(&b';');
        let rf = t[3].to_ascii_uppercase();
        for a in t[4].split(|&c| c == b',') {
            if a == b"." || a.is_empty() {
                continue;
            }
            let (p, rr, aa) = anno_wgs::paket::minimal(pos, &rf, &a.to_ascii_uppercase());
            puffer.push(Zeile { pos: p, r#ref: rr, alt: aa, felder: vec![rs.clone()] });
        }
    }
    n += leeren(&mut s, &mut puffer, &chrom, u32::MAX)?;
    s.finish()?;
    std::fs::rename(&tmp, out)?;
    Ok(n)
}

fn dbsnp_pruefen(tab: &str, inp: &str) -> std::io::Result<(u64, u64)> {
    let mut t = anno_wgs::tabelle::Tabelle::open(tab)?;
    let mut r = gc_io::vcf::Reader::open(inp, 3)?;
    let (mut n, mut falsch) = (0u64, 0u64);
    let mut line = Vec::new();
    while r.read_line(&mut line)? {
        let c: Vec<&[u8]> = line.splitn(6, |&c| c == b'\t').collect();
        if c.len() < 5 {
            continue;
        }
        let Some(chrom) = refseq_chrom(c[0]) else { continue };
        let Some(pos) = std::str::from_utf8(c[1]).ok().and_then(|p| p.parse::<u32>().ok()) else { continue };
        let rs: Vec<u8> = c[2].split(|&x| x == b';').map(|x| x.strip_prefix(b"rs").unwrap_or(x)).collect::<Vec<_>>().join(&b';');
        let rf = c[3].to_ascii_uppercase();
        for a in c[4].split(|&x| x == b',') {
            if a == b"." || a.is_empty() {
                continue;
            }
            n += 1;
            let (p, rr, aa) = anno_wgs::paket::minimal(pos, &rf, &a.to_ascii_uppercase());
            if !t.suche(&chrom, p, &rr, &aa)?.iter().any(|z| z.felder[0] == rs) {
                falsch += 1;
                if falsch <= 10 {
                    eprintln!("missing: {}", String::from_utf8_lossy(&line[..line.len().min(100)]));
                }
            }
        }
    }
    let gesamt: u64 = t.bloecke.iter().map(|b| b.n as u64).sum();
    if gesamt != n {
        eprintln!("the table has {gesamt} lines, the input {n}");
        falsch += gesamt.abs_diff(n);
    }
    Ok((n, falsch))
}

/// Größte Datei an einem GitHub-Release: 2 GiB. Stücke von 500 MB bleiben weit darunter:
/// ein Abbruch im Browser beim Hochladen kostet dann höchstens ein kleines Stück.
const STUECK: u64 = 500_000_000;

/// Manifest auf stdout. Jede Zeile der Liste: Gruppe, Name, Datei, Stand, Lizenz und
/// wahlweise eine feste Adresse, mit Tabulator getrennt. Mit `ordner` werden die
/// Dateien und Stücke zum Hochladen dorthin geschrieben.
fn manifest(liste: &str, version: &str, quelle: &str, ordner: Option<&str>) -> std::io::Result<()> {
    use std::io::{Read, Seek, SeekFrom};
    let mut dateien = vec![];
    for l in std::fs::read_to_string(liste)?.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let t: Vec<&str> = l.split('\t').collect();
        if t.len() < 5 {
            return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, format!("five columns expected: {l}")));
        }
        let (gruppe, name, pfad, stand, lizenz, url) = (t[0], t[1], t[2], t[3], t[4], t.get(5));
        eprintln!("{name}");
        let (bytes, sha, teile) = anno_wgs::laden::beschreiben(std::path::Path::new(pfad), name, STUECK)?;
        let mut d = serde_json::json!({"name": name, "group": gruppe, "bytes": bytes, "sha256": sha, "release": stand, "license": lizenz});
        if let Some(u) = url {
            d["url"] = (*u).into();
        }
        if !teile.is_empty() {
            d["parts"] = teile.iter().map(|t| serde_json::json!({"name": t.name, "bytes": t.bytes, "sha256": t.sha256})).collect();
        }
        if let (Some(o), None) = (ordner, url) {
            let o = std::path::Path::new(o);
            let mut f = std::fs::File::open(pfad)?;
            let stuecke = if teile.is_empty() { vec![(name.to_string(), bytes)] } else { teile.iter().map(|t| (t.name.clone(), t.bytes)).collect() };
            let mut ab = 0;
            for (n, b) in stuecke {
                f.seek(SeekFrom::Start(ab))?;
                let mut z = std::fs::File::create(o.join(n))?;
                std::io::copy(&mut (&mut f).take(b), &mut z)?;
                z.sync_all()?;
                ab += b;
            }
        }
        dateien.push(d);
    }
    println!("{}", serde_json::to_string_pretty(&serde_json::json!({"schema": anno_wgs::laden::SCHEMA, "version": version, "source": quelle, "files": dateien})).unwrap());
    Ok(())
}

fn memchr(c: u8, s: &[u8]) -> Option<usize> {
    s.iter().position(|&b| b == c)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("gnomad") if a.len() == 4 => match gnomad(&a[2], &a[3]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} variants"),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("packen") if a.len() >= 4 => match packen(&a[2], &a[3..]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} variants in {}", a[2]),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("pruefen") if a.len() >= 4 => match pruefen(&a[2], &a[3..]) {
            Ok((n, f)) => {
                println!("checked {n} variants, different {f}");
                if f > 0 {
                    std::process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("clinvar") if a.len() == 4 => match anno_wgs::tabelle::clinvar_packen(&a[2], &a[3]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} ClinVar lines in {}", a[3]),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("clinvar-pruefen") if a.len() == 4 => match clinvar_pruefen(&a[2], &a[3]) {
            Ok((n, f)) => {
                println!("checked {n} ClinVar lines, different {f}");
                if f > 0 {
                    std::process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("zusammenfuegen") if a.len() >= 4 => match zusammenfuegen(&a[2], &a[3..]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} variants in {}", a[2]),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("dbsnp") if a.len() == 4 => match dbsnp(&a[2], &a[3]) {
            Ok(n) => eprintln!("anno-wgs-paket: {n} alleles in {}", a[3]),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("dbsnp-pruefen") if a.len() == 4 => match dbsnp_pruefen(&a[2], &a[3]) {
            Ok((n, f)) => {
                println!("checked {n} alleles, different {f}");
                if f > 0 {
                    std::process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        Some("manifest") if a.len() == 5 || a.len() == 6 => {
            if let Err(e) = manifest(&a[2], &a[3], &a[4], a.get(5).map(String::as_str)) {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        }
        Some("umpacken") if a.len() == 4 || a.len() == 5 => {
            let t = a.get(4).and_then(|x| x.parse().ok()).unwrap_or_else(|| std::thread::available_parallelism().map_or(4, |n| n.get()));
            let r = if a[2].ends_with(".agp") { anno_wgs::paket::umpacken(&a[2], &a[3], t) } else { anno_wgs::tabelle::umpacken(&a[2], &a[3], t) };
            match r {
                Ok(n) => eprintln!("anno-wgs-paket: {n} entries repacked and checked in {}", a[3]),
                Err(e) => {
                    eprintln!("anno-wgs-paket: error: {e}");
                    std::process::exit(1);
                }
            }
        }
        Some("zweiteilen") if (4..=6).contains(&a.len()) => {
            let kerne = std::thread::available_parallelism().map_or(4, |n| n.get());
            let r = if a[2].ends_with(".agp") {
                let schwelle = a.get(4).and_then(|x| x.parse().ok()).unwrap_or(1e-4);
                let t = a.get(5).and_then(|x| x.parse().ok()).unwrap_or(kerne);
                anno_wgs::paket::zweiteilen(&a[2], &a[3], schwelle, KLEIN, t)
            } else {
                let Some(g) = a.get(4) else {
                    eprintln!("anno-wgs-paket: zweiteilen of a table needs the pack of frequent gnomAD variants");
                    std::process::exit(2);
                };
                let t = a.get(5).and_then(|x| x.parse().ok()).unwrap_or(kerne);
                anno_wgs::tabelle::zweiteilen(&a[2], &a[3], g, KLEIN, t)
            };
            match r {
                Ok((h, s)) => eprintln!("anno-wgs-paket: {h} frequent entries in {}, {s} rare ones in {}", a[3], anno_wgs::paket::selten_pfad(&a[3])),
                Err(e) => {
                    eprintln!("anno-wgs-paket: error: {e}");
                    std::process::exit(1);
                }
            }
        }
        Some("transkripte") if a.len() == 4 => match transkripte(&a[2], &a[3]) {
            Ok((n, b)) => eprintln!("anno-wgs-paket: {b} of {n} lines in {}", a[3]),
            Err(e) => {
                eprintln!("anno-wgs-paket: error: {e}");
                std::process::exit(1);
            }
        },
        _ => {
            eprintln!("usage: anno-wgs-paket gnomad <joint.vcf.bgz|-> <aus.tsv>");
            eprintln!("       anno-wgs-paket packen <aus.agp> <chrN.tsv[.gz]>...");
            eprintln!("       anno-wgs-paket pruefen <paket.agp> <chrN.tsv[.gz]>...");
            eprintln!("       anno-wgs-paket clinvar <clinvar.vcf.gz> <aus.awt>");
            eprintln!("       anno-wgs-paket clinvar-pruefen <clinvar.awt> <clinvar.vcf.gz>");
            eprintln!("       anno-wgs-paket zusammenfuegen <aus.agp> <teil.agp>...");
            eprintln!("       anno-wgs-paket zweiteilen <ein.agp> <aus.agp> [schwelle] [threads]");
            eprintln!("       anno-wgs-paket zweiteilen <ein.awt> <aus.awt> <gnomad-frequent.agp> [threads]");
            eprintln!("       anno-wgs-paket dbsnp <dbsnp.vcf.bgz|-> <aus.awt>");
            eprintln!("       anno-wgs-paket dbsnp-pruefen <rsid.awt> <dbsnp.vcf.bgz>");
            eprintln!("       anno-wgs-paket transkripte <gencode.gtf.gz> <aus.gtf.gz>");
            std::process::exit(2);
        }
    }
}
