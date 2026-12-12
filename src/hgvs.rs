//! HGVS-Schreibweise auf Transkript (c./n.) und Protein (p.) wie Ensembl VEP
//! (`TranscriptVariationAllele::hgvs_transcript` und `hgvs_protein`). Indels
//! werden vorher im Genom in 3'-Richtung des Transkripts verschoben
//! (`_genomic_shift`, Fenster 1000 Basen).

use crate::csq::{alternate_cds, codon_pep, is_unambiguous, perl_substr, Ctx, Var};
use crate::seq::{revcomp, seq3, CodonTable};
use crate::tx::first_last;

/// Ergebnis der genomischen Verschiebung.
#[derive(Clone, Debug)]
pub struct Shift {
    pub len: i64,
    /// Verschobene Sequenz (Löschung: gelöschte Basen; Einfügung: eingefügte), Genomrichtung.
    pub seq: Vec<u8>,
    /// Allel für HGVS (bei Einfügung die gedrehte Einfügung, sonst "-").
    pub hgvs_allele: Vec<u8>,
}

/// `_genomic_shift` + `perform_shift`. `strand` ist der Strang des Transkripts.
pub fn genomic_shift(chrom: &[u8], start: i64, end: i64, r: &[u8], a: &[u8], strand: i8) -> Option<Shift> {
    let ins = r.is_empty() && !a.is_empty();
    let del = a.is_empty() && !r.is_empty();
    if !ins && !del {
        return None;
    }
    let n = chrom.len() as i64;
    let get = |s: i64, e: i64| -> Vec<u8> {
        let s = s.max(1);
        let e = e.min(n);
        if s > e {
            return Vec::new();
        }
        chrom[(s - 1) as usize..e as usize].to_vec()
    };
    let pre = get(start - 1000, start - 1);
    let post = get(end + 1, end + 1000);
    let mut seq: Vec<u8> = if del { r.to_vec() } else { a.to_vec() };
    let mut hgvs: Vec<u8> = if del { b"-".to_vec() } else { a.to_vec() };
    let len = seq.len() as i64;
    let mut shift = 0i64;
    if strand > 0 {
        let mut lim = post.len() as i64 - len;
        if lim < 0 {
            lim = post.len() as i64;
        }
        let mut k = 0i64;
        while k <= lim {
            let c = seq[0];
            let p = match post.get(k as usize) {
                Some(&x) => x,
                None => break,
            };
            if c != p {
                break;
            }
            shift += 1;
            seq.rotate_left(1);
            let h0 = hgvs[0];
            hgvs.remove(0);
            hgvs.push(h0);
            k += 1;
        }
    } else {
        let mut lim = pre.len() as i64 - len + 1;
        if lim < 0 {
            lim = post.len() as i64;
        }
        let mut k = 1i64;
        while k <= lim {
            let c = seq[seq.len() - 1];
            let idx = pre.len() as i64 - k;
            if idx < 0 {
                break;
            }
            if c != pre[idx as usize] {
                break;
            }
            shift += 1;
            seq.rotate_right(1);
            let hl = hgvs.pop().unwrap();
            hgvs.insert(0, hl);
            k += 1;
        }
    }
    Some(Shift { len: shift, seq, hgvs_allele: hgvs })
}

struct Notation {
    start: i64,
    end: i64,
    r: Vec<u8>,
    a: Vec<u8>,
    typ: String,
    preseq: Vec<u8>,
    original_ref: Option<Vec<u8>>,
}

/// Transkriptausschnitt (`feature_Slice`) ohne Kopie: Position 1 ist das
/// 5'-Ende des Transkripts auf seinem Strang.
pub struct TxSlice<'b> {
    chrom: &'b [u8],
    start: i64,
    end: i64,
    strand: i8,
}

impl<'b> TxSlice<'b> {
    fn len(&self) -> i64 {
        self.end.min(self.chrom.len() as i64) - self.start + 1
    }
    /// Perl `substr($seq, off, len)` (off 0-basiert, auch negativ).
    fn sub(&self, off: i64, len: i64) -> Vec<u8> {
        let n = self.len();
        let mut a = off;
        if a < 0 {
            a += n;
        }
        if a < 0 || a > n || len <= 0 {
            return Vec::new();
        }
        let b = (a + len).min(n);
        if self.strand > 0 {
            self.chrom[(self.start - 1 + a) as usize..(self.start - 1 + b) as usize].to_vec()
        } else {
            // Slice-Position p (0-basiert) = Genom end - p, komplementär.
            let g0 = self.end - b + 1; // kleinste Genomposition
            let g1 = self.end - a; // größte
            revcomp(&self.chrom[(g0 - 1) as usize..g1 as usize])
        }
    }
}

/// `hgvs_variant_notation` aus Bio::EnsEMBL::Variation::Utils::Sequence.
/// `v116`: Dup-Suche wie VEP 116 (erst hinter, dann vor der Einfügung).
fn variant_notation(alt: &[u8], refseq: &TxSlice, rs: i64, re: i64, v116: bool) -> Option<Notation> {
    let ref_len = (re - rs + 1).max(0);
    let alt: Vec<u8> = alt.iter().copied().filter(|&c| c != b'-').collect();
    let alt_len = alt.len() as i64;
    let r = refseq.sub(rs - 1, ref_len);
    if r == alt {
        return None;
    }
    let mut n = Notation { start: rs, end: re, r: r.clone(), a: alt.clone(), typ: String::new(), preseq: Vec::new(), original_ref: None };
    if alt_len == 0 {
        n.typ = "del".into();
        return Some(n);
    }
    if ref_len == alt_len {
        if ref_len == 1 {
            n.typ = ">".into();
            return Some(n);
        }
        if revcomp(&r) == alt {
            n.typ = "inv".into();
            return Some(n);
        }
        n.typ = "delins".into();
        return Some(n);
    }
    if ref_len == 0 {
        if v116 {
            let next = refseq.sub(re, alt_len);
            if next == alt {
                n.end = rs + alt_len - 1;
                n.typ = "dup".into();
                return Some(n);
            }
        }
        let prev = refseq.sub(re - alt_len, alt_len);
        if prev == alt {
            n.start = re - alt_len + 1;
            n.typ = "dup".into();
            return Some(n);
        }
        n.start = re;
        n.end = rs;
        n.typ = "ins".into();
        return Some(n);
    }
    if alt_len % ref_len == 0 {
        let m = alt_len / ref_len;
        if alt == r.repeat(m as usize) {
            n.typ = if m == 2 { "dup".into() } else { format!("[{m}]") };
            return Some(n);
        }
    }
    n.typ = "delins".into();
    Some(n)
}

/// `_clip_alleles`.
fn clip(n: &mut Notation, protein: bool, v116: bool) {
    n.original_ref = Some(n.r.clone());
    let mut r = n.r.clone();
    let mut a = n.a.clone();
    let mut start = n.start;
    let mut end = n.end;
    let mut preseq = Vec::new();
    for _ in 0..n.r.len() {
        let cr = r.first().copied();
        let ca = a.first().copied();
        if protein && cr == Some(b'*') && ca == Some(b'*') {
            n.typ = "=".into();
            return;
        }
        if let (Some(x), true) = (cr, cr == ca) {
            start += 1;
            r.remove(0);
            a.remove(0);
            preseq.push(x);
        } else if cr.is_none() && ca.is_none() {
            // Perl: substr("",0,1) eq substr("",0,1) -> beide leer, gleich.
            start += 1;
        } else {
            break;
        }
    }
    let len = r.len();
    for _ in 0..len {
        let cr = r.last().copied();
        let ca = a.last().copied();
        if cr == ca {
            r.pop();
            a.pop();
            end -= 1;
        } else {
            break;
        }
    }
    n.a = a;
    n.r = r;
    n.start = start;
    n.end = end;
    n.preseq = preseq;
    if v116 {
        // VEP 116: eine Kette (if/elsif); `numbering` ist bei HGVSc beim
        // Kürzen noch nicht gesetzt, die Dup-Prüfung greift dort also nie.
        if protein && n.a == n.r {
            n.typ = "=".into();
        } else if n.r != b"-" && n.r.len() == 1 && n.a.len() == 1 && n.a != n.r {
            n.typ = ">".into();
        } else if n.r.is_empty() && !n.a.is_empty() {
            n.typ = "ins".into();
        } else if !n.r.is_empty() && n.a.is_empty() {
            n.typ = "del".into();
        }
        return;
    }
    if protein && n.a == n.r {
        n.typ = "=".into();
    }
    if n.r.is_empty() && !n.a.is_empty() {
        n.typ = "ins".into();
    }
    if !n.r.is_empty() && n.a.is_empty() {
        n.typ = "del".into();
    }
}

/// Schalter ANNO_HGVSC_DIREKT=0: HGVSc wie vorher mit format! bauen.
fn schalter_hgvsc_direkt() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_HGVSC_DIREKT").map(|v| v != "0").unwrap_or(true))
}

fn s(v: &[u8]) -> String {
    String::from_utf8_lossy(v).to_string()
}

impl<'a> Ctx<'a> {
    fn var_class_indel(&self) -> bool {
        (self.v.r.is_empty() && !self.v.a.is_empty()) || (self.v.a.is_empty() && !self.v.r.is_empty())
    }

    /// Verschiebung für dieses Transkript (nur reine Einfügung/Löschung).
    pub(crate) fn shift(&self, chrom: &[u8]) -> Option<Shift> {
        if !self.var_class_indel() {
            return None;
        }
        genomic_shift(chrom, self.v.start, self.v.end, &self.v.r, &self.v.a, self.tx.strand)
    }

    /// `_get_cDNA_position` für eine Position im Transkriptausschnitt (1-basiert).
    fn cdna_position(&self, p: i64) -> Option<String> {
        if crate::tx::schalter_exon_ord() {
            return self.cdna_position_zahl(p);
        }
        self.cdna_position_text(p)
    }

    /// Wie `cdna_position_text`, aber mit Zahlen statt Zwischentext und ohne
    /// sortierte Exon-Liste, wenn die Exons schon geordnet sind (chr21
    /// callgrind: 3.300 Befehle je Aufruf, davon der Großteil Text).
    fn cdna_position_zahl(&self, p: i64) -> Option<String> {
        let tx = self.tx;
        let strand = tx.strand;
        let pos = if strand > 0 { tx.start + p - 1 } else { tx.end - p + 1 };
        let ex = &tx.exons;
        let ord = tx.exon_ord();
        let n = ord.len();
        let order = |k: usize| ord.get(k);
        // (Koordinate, Versatz mit Vorzeichen '+' oder '-')
        let mut cp: Option<(i64, Option<(bool, i64)>)> = None;
        for k in 0..n {
            let i = order(k);
            let (es, ee) = ex[i];
            if pos > ee {
                continue;
            }
            if pos >= es {
                cp = Some((tx.exon_cdna[i].0 + if strand > 0 { pos - es } else { ee - pos }, None));
                break;
            }
            let prev = order(if k == 0 { n - 1 } else { k - 1 });
            let up = (pos - ex[prev].1).abs();
            let down = (es - pos).abs();
            cp = Some(if up < down || (up == down && strand >= 0) {
                if strand >= 0 { (tx.exon_cdna[prev].1, Some((true, up))) } else { (tx.exon_cdna[prev].0, Some((false, up))) }
            } else if strand >= 0 {
                (tx.exon_cdna[i].0, Some((false, down)))
            } else {
                (tx.exon_cdna[i].1, Some((true, down)))
            });
            break;
        }
        let (coord, mut off) = cp?;
        // Der Text-Weg liest nur führende Ziffern: negative Koordinate = None.
        if coord < 0 {
            return None;
        }
        let mut o = String::with_capacity(16);
        let mut star = false;
        let mut plus_weg = false;
        if let Some(stop) = tx.cdna_coding_end {
            if coord > stop {
                o.push('*');
                crate::csq::zahl_i(&mut o, coord - stop);
                star = true;
            } else if coord == stop && off.is_some() {
                plus_weg = true;
                o.push('*');
                star = true;
            }
        }
        if !star {
            if let Some(st) = tx.cdna_coding_start {
                let mut c = coord;
                if c >= st {
                    c += 1;
                }
                crate::csq::zahl_i(&mut o, c - st);
            } else {
                crate::csq::zahl_i(&mut o, coord);
            }
        }
        if let Some((plus, x)) = off.take() {
            if plus {
                if !plus_weg {
                    o.push('+');
                }
            } else {
                o.push('-');
            }
            crate::csq::zahl_i(&mut o, x);
        }
        Some(o)
    }

    fn cdna_position_text(&self, p: i64) -> Option<String> {
        let tx = self.tx;
        let strand = tx.strand;
        let pos = if strand > 0 { tx.start + p - 1 } else { tx.end - p + 1 };
        let order = tx.sorted_exons();
        let n = order.len();
        let cstart = |i: usize| tx.exon_cdna[i].0;
        let cend = |i: usize| tx.exon_cdna[i].1;
        let mut cp: Option<String> = None;
        for k in 0..n {
            let i = order[k];
            let (es, ee) = tx.exons[i];
            if pos > ee {
                continue;
            }
            if pos >= es {
                let c = cstart(i) + if strand > 0 { pos - es } else { ee - pos };
                cp = Some(c.to_string());
                break;
            }
            let prev = order[if k == 0 { n - 1 } else { k - 1 }];
            let up = (pos - tx.exons[prev].1).abs();
            let down = (es - pos).abs();
            if up < down || (up == down && strand >= 0) {
                cp = Some(if strand >= 0 { format!("{}+{}", cend(prev), up) } else { format!("{}-{}", cstart(prev), up) });
            } else {
                cp = Some(if strand >= 0 { format!("{}-{}", cstart(i), down) } else { format!("{}+{}", cend(i), down) });
            }
            break;
        }
        let cp = cp?;
        // ([0-9]+)([\+\-][0-9]+)?
        let digits: String = cp.chars().take_while(|c| c.is_ascii_digit()).collect();
        let rest = &cp[digits.len()..];
        let mut off: Option<String> = if rest.is_empty() { None } else { Some(rest.to_string()) };
        let coord: i64 = digits.parse().ok()?;
        let mut coord_s: String = coord.to_string();
        let mut star = false;
        if let Some(stop) = tx.cdna_coding_end {
            if coord > stop {
                coord_s = format!("*{}", coord - stop);
                star = true;
            } else if coord == stop && off.is_some() {
                off = off.map(|o| o.replace('+', ""));
                coord_s = "*".to_string();
                star = true;
            }
        }
        if let (Some(st), false) = (tx.cdna_coding_start, star) {
            let mut c = coord;
            if c >= st {
                c += 1;
            }
            c -= st;
            coord_s = c.to_string();
        }
        Some(format!("{}{}", coord_s, off.unwrap_or_default()))
    }

    /// HGVSc (`hgvs_transcript`). `chrom` ist die ganze Chromosomensequenz.
    pub fn hgvsc(&self, chrom: &[u8], sh: &Option<Shift>) -> Option<String> {
        let tx = self.tx;
        let v = self.v;
        if !v.a.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        let off = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let mut alt: Vec<u8> = match sh {
            Some(x) if v.r.is_empty() => x.hgvs_allele.clone(),
            _ => v.a.clone(),
        };
        let tlen = tx.end - tx.start + 1;
        let v116 = self.v116();
        let (mut vs, mut ve) = if tx.strand < 0 { (tx.end - v.end + 1, tx.end - v.start + 1) } else { (v.start - tx.start + 1, v.end - tx.start + 1) };
        if v116 {
            // VEP 116 `_var2transcript_slice_coords`: an die Transkriptgrenzen klemmen.
            if (vs < 1 && ve < 1) || (vs > tlen && ve > tlen) {
                return None;
            }
            vs = vs.clamp(1, tlen);
            ve = ve.clamp(1, tlen);
        } else if vs < 1 || ve < 1 || vs > tlen || ve > tlen {
            return None;
        }
        if !alt.is_empty() && tx.strand < 0 {
            alt = revcomp(&alt);
        }
        if tlen < ve + off {
            return None;
        }
        let slice = TxSlice { chrom, start: tx.start, end: tx.end, strand: tx.strand };
        let mut n = variant_notation(&alt, &slice, vs + off, ve + off, v116)?;
        if n.typ != "dup" {
            clip(&mut n, false, v116);
        }
        let same_pos = n.start == n.end;
        let (st, en): (String, String);
        if let (true, Some(cs), Some(_)) = (v.r.len() == 1 && v.a.len() == 1 && self.pre.exon, self.cds_start, self.cds_end) {
            st = cs.to_string();
            en = st.clone();
        } else {
            st = self.cdna_position(n.start)?;
            en = if same_pos { st.clone() } else { self.cdna_position(n.end)? };
        }
        let parse = |x: &str| -> (i64, i64) {
            // (\-?[0-9]+)\+?(\-?[0-9]+)? ungeankert: erste Zahl suchen.
            let b = x.as_bytes();
            let mut i = 0;
            while i < b.len() && !(b[i].is_ascii_digit() || (b[i] == b'-' && i + 1 < b.len() && b[i + 1].is_ascii_digit())) {
                i += 1;
            }
            let mut j = i;
            if j < b.len() && b[j] == b'-' {
                j += 1;
            }
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            let a: i64 = x[i..j].parse().unwrap_or(0);
            let mut k = j;
            if k < b.len() && b[k] == b'+' {
                k += 1;
            }
            let mut m = k;
            if m < b.len() && b[m] == b'-' {
                m += 1;
            }
            let m0 = m;
            while m < b.len() && b[m].is_ascii_digit() {
                m += 1;
            }
            let o: i64 = if m > m0 { x[k..m].parse().unwrap_or(0) } else { 0 };
            (a, o)
        };
        let (es, is) = parse(&st);
        let (ee, ie) = if same_pos { (es, is) } else { parse(&en) };
        let (mut st, mut en) = (st, en);
        if (es > ee || (es == ee && is > ie)) && !en.contains('*') {
            std::mem::swap(&mut st, &mut en);
        }
        let numbering = if tx.cdna_coding_start.is_some() { "c" } else { "n" };
        if schalter_hgvsc_direkt() {
            // Ein String statt vier format!-Aufrufen (chr21 callgrind: format
            // war 15 % der Befehle im CSQ-Teil); gleiche Ausgabe.
            let typ = n.typ.as_str();
            let gut = matches!(typ, ">" | "inv" | "del" | "dup" | "delins" | "ins") || typ.starts_with('[');
            if !gut {
                return None;
            }
            let mut o = String::with_capacity(tx.id.len() + tx.version.len() + st.len() + en.len() + n.r.len() + n.a.len() + 12);
            o.push_str(&tx.id);
            if !tx.version.is_empty() {
                o.push('.');
                o.push_str(&tx.version);
            }
            o.push(':');
            o.push_str(numbering);
            o.push('.');
            if typ == ">" || (typ == "inv" && n.r.len() == 1) {
                o.push_str(&st);
                o.push_str(&String::from_utf8_lossy(&n.r));
                o.push('>');
                o.push_str(&String::from_utf8_lossy(&n.a));
                return Some(o);
            }
            o.push_str(&st);
            if st != en {
                o.push('_');
                o.push_str(&en);
            }
            match typ {
                "delins" => {
                    o.push_str("delins");
                    o.push_str(&String::from_utf8_lossy(&n.a));
                }
                "ins" => {
                    o.push_str("ins");
                    o.push_str(&String::from_utf8_lossy(&n.a));
                }
                _ => o.push_str(typ),
            }
            return Some(o);
        }
        let coords = if st == en { st.clone() } else { format!("{st}_{en}") };
        let body = match n.typ.as_str() {
            ">" => format!("{}{}>{}", st, s(&n.r), s(&n.a)),
            "inv" if n.r.len() == 1 => format!("{}{}>{}", st, s(&n.r), s(&n.a)),
            "del" | "inv" | "dup" => format!("{}{}", coords, n.typ),
            "delins" => format!("{}delins{}", coords, s(&n.a)),
            "ins" => format!("{}ins{}", coords, s(&n.a)),
            t if t.starts_with('[') => format!("{}{}", coords, t),
            _ => return None,
        };
        Some(format!("{}:{}.{}", tx.id_v(), numbering, body))
    }

    /// HGVSp (`hgvs_protein`).
    pub fn hgvsp(&mut self, sh: &Option<Shift>) -> Option<String> {
        let tx = self.tx;
        let v = self.v;
        if !v.a.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        if !self.pre.coding {
            return None;
        }
        let l = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let goff = l * tx.strand as i64;
        // Proteinkoordinaten an der verschobenen Stelle.
        let (ts, te) = if l != 0 {
            first_last(&tx.genomic2pep(v.start + goff, v.end + goff))
        } else {
            (self.tl_start, self.tl_end)
        };
        let (ts, te) = match (ts, te) {
            (Some(a), Some(b)) if a != 0 && b != 0 => (a, b),
            _ => return None,
        };
        if tx.protein_id.is_empty() {
            return None;
        }
        let ref_name = tx.protein_id.clone();
        // Allel-Sequenzen (gedreht, wie shift_feature_seqs).
        let mut alt_vf = v.a.clone();
        let (alt_pep, ref_pep);
        if l != 0 {
            let mut k = l;
            if tx.strand < 0 {
                k = alt_vf.len() as i64 - l;
            }
            if !alt_vf.is_empty() {
                for _ in 0..k.max(0) {
                    alt_vf.rotate_left(1);
                }
            }
            self.hgvs_alt = Some(alt_vf.clone());
            let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
            let ph = tx.start_phase.max(0);
            let cds_sh = first_last(&tx.genomic2cds(v.start + goff, v.end + goff));
            let cds_sh = (cds_sh.0.map(|x| x + ph), cds_sh.1.map(|x| x + ph));
            self.hgvs_cds_sh = Some(cds_sh);
            let (_, ap) = codon_pep(tx, &alt_vf, &alt_fs, (Some(ts), Some(te)), cds_sh);
            alt_pep = ap;
            // Referenz: bei Löschung die gedrehten gelöschten Basen, bei Einfügung "-".
            // Die CDS-Koordinaten sind bei VEP an dieser Stelle in beiden
            // Fällen die verschobenen (Zwischenspeicher aus _get_alternate_cds).
            let (ref_vf, ref_cds) = if v.a.is_empty() { (sh.as_ref().unwrap().seq.clone(), cds_sh) } else { (v.r.clone(), cds_sh) };
            let ref_fs = if tx.strand < 0 { revcomp(&ref_vf) } else { ref_vf.clone() };
            let (_, mut rp) = codon_pep(tx, &ref_vf, &ref_fs, (Some(ts), Some(te)), ref_cds);
            // Das Referenzpeptid bekommt auch hier die SeqEdits (VEP `peptide`
            // für is_reference, an den verschobenen Proteinkoordinaten).
            self.seq_edits(Some(ts), Some(te), &mut rp);
            ref_pep = rp;
        } else {
            alt_pep = self.alt.peptide.clone();
            ref_pep = self.refa.peptide.clone();
        }
        let r = ref_pep?;
        if r.is_empty() {
            return None;
        }
        let mut n = Notation { start: ts, end: te, r: r.clone(), a: alt_pep.clone().unwrap_or_default(), typ: String::new(), preseq: Vec::new(), original_ref: None };
        let alt_defined = alt_pep.is_some();
        if alt_defined && n.a != n.r {
            clip(&mut n, true, self.v116());
        }
        // _get_hgvs_protein_type
        // VEP rechnet hier mit den CDS-Koordinaten, die beim Übersetzen des
        // verschobenen Allels zwischengespeichert wurden (verschobene Stelle).
        let fs = match self.hgvs_cds_sh {
            Some(c) => {
                let pc = self.partial_codon();
                match c {
                    (Some(a), Some(b)) if !pc => (v.a.len() as i64 - (b - a + 1)).abs() % 3 != 0,
                    _ => false,
                }
            }
            None => self.frameshift(),
        };
        if fs {
            n.typ = "fs".into();
        } else if alt_defined {
            if let Some(p) = n.r.iter().position(|&c| c == b'*') {
                n.r[p] = b'X';
            }
            if let Some(p) = n.a.iter().position(|&c| c == b'*') {
                n.a[p] = b'X';
            }
            let (rl, al) = (n.r.len(), n.a.len());
            n.typ = if n.r == b"-" || rl == 0 {
                "ins".into()
            } else if al == 0 || n.a == b"-" {
                "del".into()
            } else if rl == 1 && al == 1 {
                ">".into()
            } else if (al > 0 && rl > 0 && al != rl) || (al > 1 && rl > 1) {
                "delins".into()
            } else {
                ">".into()
            };
        } else {
            let rl = v.r.len();
            let al = alt_vf.len();
            if al > 1 {
                n.typ = if n.start == n.end + 1 {
                    "ins".into()
                } else if n.start != n.end {
                    "delins".into()
                } else {
                    ">".into()
                };
            } else if rl > 1 {
                n.typ = "del".into();
            } else {
                return None;
            }
        }
        // _get_hgvs_peptides
        let peptide = tx.peptide.clone();
        let mut alt_s: String;
        let mut ref_s: String;
        if n.typ == "fs" {
            // _get_fs_peptides: alternative CDS an der unverschobenen Stelle mit gedrehtem Allel.
            let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
            let (cs, ce) = self.hgvs_cds()?;
            let acds = alternate_cds(tx, &alt_fs, cs, ce)?;
            let at = CodonTable(1).translate(&acds);
            let mut rt = peptide.clone();
            rt.push(b'*');
            n.start = ts;
            if n.start > at.len() as i64 {
                n.a = b"del".to_vec();
                n.typ = "del".into();
            } else {
                while n.start <= at.len() as i64 {
                    n.r = perl_substr(&rt, n.start - 1, 1);
                    n.a = perl_substr(&at, n.start - 1, 1);
                    if n.r == b"*" && n.a == b"*" {
                        n.typ = "=".into();
                        break;
                    }
                    if n.r != n.a {
                        break;
                    }
                    n.start += 1;
                }
            }
        } else if n.typ == "ins" {
            self.post_var_shift(&mut n, &peptide);
            if !n.a.contains(&b'*') {
                self.peptide_dup(&mut n);
            }
            if n.typ == "dup" {
                let a = s(&n.a);
                return self.protein_format(&ref_name, n, a, String::new());
            }
            let min = n.start.min(n.end);
            let mut rt = peptide.clone();
            if let Some(o) = &n.original_ref {
                if o.first() == Some(&b'*') {
                    rt.extend_from_slice(o);
                }
            }
            if rt.len() as i64 <= min {
                return None;
            }
            n.r = perl_substr(&rt, min - 1, 2);
            if n.r.is_empty() {
                return None;
            }
        } else if n.typ == "del" {
            self.post_var_shift(&mut n, &peptide);
        }
        ref_s = if n.r == b"-" { "-".into() } else { seq3(&n.r) };
        alt_s = if n.a == b"-" { "del".into() } else { seq3(&n.a) };
        if self.start_lost() {
            alt_s = "?".into();
            n.typ = String::new();
        } else if n.typ == "del" {
            if ref_s.chars().any(|c| c.is_alphanumeric() || c == '_') {
                alt_s = "del".into();
            } else {
                // _get_del_peptides
                let (cs, ce) = self.hgvs_cds()?;
                let alt_fs = if tx.strand < 0 { revcomp(&alt_vf) } else { alt_vf.clone() };
                let acds = alternate_cds(tx, &alt_fs, cs, ce)?;
                let st = ts - 1;
                let at = perl_substr(&CodonTable(1).translate(&acds), st, i64::MAX / 4);
                let a0: Vec<u8> = at.split(|&c| c == b'*').next().unwrap_or(&[]).to_vec();
                let rr = perl_substr(&peptide, st, i64::MAX / 4);
                let mut m = Notation { start: ts, end: n.end, r: rr, a: a0, typ: n.typ.clone(), preseq: Vec::new(), original_ref: None };
                clip(&mut m, true, self.v116());
                n.start = m.start;
                n.end = m.end;
                n.typ = m.typ.clone();
                alt_s = seq3(&m.a);
                ref_s = seq3(&m.r);
            }
        } else if n.typ == "fs" {
            ref_s = ref_s.chars().take(3).collect();
        }
        ref_s = ref_s.replace("Xaa", "Ter");
        alt_s = alt_s.replace("Xaa", "Ter");
        self.protein_format(&ref_name, n, alt_s, ref_s)
    }

    /// `_check_peptides_post_var` + `_shift_3prime` (Protein).
    fn post_var_shift(&self, n: &mut Notation, peptide: &[u8]) {
        let post_pos = n.end + 1;
        let mut rt = peptide.to_vec();
        if let Some(o) = &n.original_ref {
            if o.first() == Some(&b'*') {
                rt.extend_from_slice(o);
            }
        }
        if rt.len() as i64 <= post_pos {
            return;
        }
        let post = perl_substr(&rt, post_pos - 1, i64::MAX / 4);
        let mut seq = if n.typ == "ins" { n.a.clone() } else { n.r.clone() };
        if seq.is_empty() {
            return;
        }
        let dl = seq.len() as i64;
        let mut k = 0i64;
        while k <= post.len() as i64 - dl {
            let c = seq[0];
            if post.get(k as usize) != Some(&c) {
                break;
            }
            n.start += 1;
            n.end += 1;
            seq.rotate_left(1);
            k += 1;
        }
        if n.typ == "ins" {
            n.a = seq;
        } else {
            n.r = seq;
        }
    }

    /// `_check_for_peptide_duplication`.
    fn peptide_dup(&self, n: &mut Notation) {
        let rt = CodonTable(1).translate(&self.tx.translateable);
        let mut up = perl_substr(&rt, 0, n.start - 1);
        up.extend_from_slice(&n.preseq);
        let al = n.a.len() as i64;
        let t = n.start - al - 1;
        if up.len() as i64 >= t + al && t >= 0 {
            let ts = perl_substr(&up, t, al);
            if ts == n.a {
                n.typ = "dup".into();
                n.end = n.start - 1;
                n.start -= al;
                n.a = seq3(&n.a).into_bytes();
            }
        }
    }

    /// `_stop_loss_extra_AA`.
    fn stop_loss_extra(&self, ref_var_pos: i64, fs: bool) -> Option<i64> {
        if ref_var_pos == 0 {
            return None;
        }
        let (cs, ce) = self.hgvs_cds()?;
        let alt_fs = if self.tx.strand < 0 { revcomp(&self.hgvs_alt_vf()) } else { self.hgvs_alt_vf() };
        let acds = alternate_cds(self.tx, &alt_fs, cs, ce)?;
        let at = CodonTable(1).translate(&acds);
        let rl = self.tx.peptide.len() as i64;
        let p = at.iter().position(|&c| c == b'*')? as i64 + 1;
        let x = if fs { p - ref_var_pos } else { p - 1 - rl };
        if x > 0 {
            Some(x)
        } else {
            None
        }
    }

    /// CDS-Koordinaten für die alternative CDS: an der verschobenen Stelle,
    /// passend zum gedrehten Allel (VEP liefert hier das biologisch richtige
    /// Ergebnis, gemessen an 325 Leserasterverschiebungen auf chr21).
    fn hgvs_cds(&self) -> Option<(i64, i64)> {
        match self.hgvs_cds_sh {
            Some((Some(a), Some(b))) => Some((a, b)),
            Some(_) => None,
            None => Some((self.cds_start?, self.cds_end?)),
        }
    }

    fn hgvs_alt_vf(&self) -> Vec<u8> {
        self.hgvs_alt.clone().unwrap_or_else(|| self.v.a.clone())
    }

    fn protein_format(&mut self, ref_name: &str, n: Notation, alt: String, rf: String) -> Option<String> {
        let mut alt = alt;
        let head = format!("{}:p.", ref_name);
        if n.typ == "dup" && rf.is_empty() {
            // Weg aus _get_hgvs_peptides für "dup": Format direkt.
            let a = alt;
            return Some(if n.start < n.end {
                format!("{}{}{}_{}{}dup", head, &a[..3.min(a.len())], n.start, &a[a.len().saturating_sub(3)..], n.end)
            } else {
                format!("{}{}{}dup", head, a, n.start)
            });
        }
        if rf == alt && n.typ != "fs" && n.typ != "ins" {
            return Some(format!("{}{}{}=", head, rf, n.start));
        }
        if self.stop_lost() && (n.typ == "del" || n.typ == ">") {
            alt = alt.chars().take(3).collect();
            let extra = self.stop_loss_extra(n.start - 1, false).map(|x| x.to_string()).unwrap_or_else(|| "?".into());
            alt.push_str(&format!("extTer{extra}"));
            if rf.len() > 3 && n.typ == "del" {
                return Some(format!("{}{}{}_{}{}{}", head, &rf[..3], n.start, &rf[rf.len() - 3..], n.end, alt));
            }
            return Some(format!("{}{}{}{}", head, rf, n.start, alt));
        }
        match n.typ.as_str() {
            ">" => Some(format!("{}{}{}{}", head, rf, n.start, alt)),
            "delins" | "ins" => {
                if let Some(p) = alt.find("Ter") {
                    // s/Ter\w+/Ter/
                    let rest = &alt[p + 3..];
                    let w = rest.chars().take_while(|c| c.is_alphanumeric() || *c == '_').count();
                    if w > 0 {
                        alt = format!("{}Ter{}", &alt[..p], &rest[w..]);
                    }
                }
                let first: String = rf.chars().take(3).collect();
                let last: String = if rf.ends_with('X') { "Ter".into() } else { rf[rf.len().saturating_sub(3)..].to_string() };
                let (mut s0, mut e0) = (n.start, n.end);
                if s0 == e0 && n.typ == "delins" {
                    return Some(format!("{}{}{}{}{}", head, first, s0, n.typ, alt));
                }
                if s0 > e0 {
                    std::mem::swap(&mut s0, &mut e0);
                }
                Some(format!("{}{}{}_{}{}{}{}", head, first, s0, last, e0, n.typ, alt))
            }
            "fs" => {
                if alt == "Ter" {
                    Some(format!("{}{}{}{}", head, rf, n.start, alt))
                } else {
                    let ex = self.stop_loss_extra(n.start - 1, true);
                    if self.v116() && rf == "Ter" {
                        // VEP 116: Verlängerung zählt den Stopp selbst nicht mit.
                        let extra = ex.map(|x| (x - 1).to_string()).unwrap_or_else(|| "?".into());
                        return Some(format!("{}{}{}{}extTer{}", head, rf, n.start, alt, extra));
                    }
                    let extra = ex.map(|x| x.to_string()).unwrap_or_else(|| "?".into());
                    Some(format!("{}{}{}{}fsTer{}", head, rf, n.start, alt, extra))
                }
            }
            "del" => {
                if rf.len() > 3 {
                    Some(format!("{}{}{}_{}{}del", head, &rf[..3], n.start, &rf[rf.len() - 3..], n.end))
                } else {
                    Some(format!("{}{}{}del", head, rf, n.start))
                }
            }
            _ => {
                if n.start != n.end {
                    Some(format!("{}{}{}_{}{}", head, rf, n.start, alt, n.end))
                } else {
                    Some(format!("{}{}{}{}", head, rf, n.start, alt))
                }
            }
        }
    }
}

#[allow(dead_code)]
fn _unused() -> bool {
    is_unambiguous(b"A")
}

/// RefSeq-Kennung des GRCh38-Chromosoms für HGVSg.
pub fn grch38_accession(chrom: &str) -> Option<&'static str> {
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    Some(match c {
        "1" => "NC_000001.11",
        "2" => "NC_000002.12",
        "3" => "NC_000003.12",
        "4" => "NC_000004.12",
        "5" => "NC_000005.10",
        "6" => "NC_000006.12",
        "7" => "NC_000007.14",
        "8" => "NC_000008.11",
        "9" => "NC_000009.12",
        "10" => "NC_000010.11",
        "11" => "NC_000011.10",
        "12" => "NC_000012.12",
        "13" => "NC_000013.11",
        "14" => "NC_000014.9",
        "15" => "NC_000015.10",
        "16" => "NC_000016.10",
        "17" => "NC_000017.11",
        "18" => "NC_000018.10",
        "19" => "NC_000019.10",
        "20" => "NC_000020.11",
        "21" => "NC_000021.9",
        "22" => "NC_000022.11",
        "X" => "NC_000023.11",
        "Y" => "NC_000024.10",
        "M" | "MT" => "NC_012920.1",
        _ => return None,
    })
}

/// RefSeq-Kennung des Chromosoms für HGVSg im erkannten Build. GRCh37-Versionen wie in
/// ClinVar (CLNHGVS der GRCh37-VCF); MT ist in beiden Builds die rCRS NC_012920.1.
pub fn accession(build: crate::build::Build, chrom: &str) -> Option<&'static str> {
    if build == crate::build::Build::GRCh38 {
        return grch38_accession(chrom);
    }
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    Some(match c {
        "1" => "NC_000001.10",
        "2" => "NC_000002.11",
        "3" => "NC_000003.11",
        "4" => "NC_000004.11",
        "5" => "NC_000005.9",
        "6" => "NC_000006.11",
        "7" => "NC_000007.13",
        "8" => "NC_000008.10",
        "9" => "NC_000009.11",
        "10" => "NC_000010.10",
        "11" => "NC_000011.9",
        "12" => "NC_000012.11",
        "13" => "NC_000013.10",
        "14" => "NC_000014.8",
        "15" => "NC_000015.9",
        "16" => "NC_000016.9",
        "17" => "NC_000017.10",
        "18" => "NC_000018.9",
        "19" => "NC_000019.9",
        "20" => "NC_000020.10",
        "21" => "NC_000021.8",
        "22" => "NC_000022.10",
        "X" => "NC_000023.10",
        "Y" => "NC_000024.9",
        "M" | "MT" => "NC_012920.1",
        _ => return None,
    })
}

/// Genomisches HGVS nach HGVS-Empfehlung: 3'-Regel auf dem Plusstrang,
/// Einfügung gleich der vorangehenden Sequenz als `dup`, sonst `ins`,
/// gleich lange Allele ab zwei Basen als `delins` (Umkehrung als `inv`).
pub fn hgvsg(chrom: &[u8], acc: &str, v: &Var) -> Option<String> {
    let n = chrom.len() as i64;
    let get = |s: i64, e: i64| -> Option<&[u8]> {
        if s < 1 || e > n || s > e {
            return None;
        }
        Some(&chrom[(s - 1) as usize..e as usize])
    };
    let (r, a) = (&v.r, &v.a);
    if r.is_empty() && a.is_empty() {
        return None;
    }
    if !r.is_empty() && get(v.start, v.end)? != r.as_slice() {
        return None;
    }
    if r.len() == 1 && a.len() == 1 {
        return Some(format!("{acc}:g.{}{}>{}", v.start, r[0] as char, a[0] as char));
    }
    let sh = genomic_shift(chrom, v.start, v.end, r, a, 1);
    // Wiederholungsschreibweise (HGVS, wie ClinVar): Einheit ab 2 Basen, Trakt
    // aus vollständigen Kopien, der am 3'-verschobenen Ende des Ereignisses endet.
    let repeat = |seqx: &[u8], last: i64| -> Option<(Vec<u8>, i64, i64)> {
        let ul = (1..=seqx.len()).find(|&k| seqx.len().is_multiple_of(k) && seqx.chunks(k).all(|c| c == &seqx[..k]))?;
        if ul < 2 || std::env::var("ANNO_HGVSG_REPEAT").map(|x| x == "0").unwrap_or(false) {
            return None;
        }
        let u = seqx[..ul].to_vec();
        let mut c = 0i64;
        let mut e = last;
        while let Some(x) = get(e - ul as i64 + 1, e) {
            if x != u.as_slice() {
                break;
            }
            c += 1;
            e -= ul as i64;
        }
        Some((u, c, e + 1))
    };
    if a.is_empty() {
        let l = sh.as_ref().map(|x| x.len).unwrap_or(0);
        let (s, e) = (v.start + l, v.end + l);
        let del = sh.map(|x| x.seq).unwrap_or_else(|| r.clone());
        if let Some((u, c, ts)) = repeat(&del, e) {
            let k = (del.len() / u.len()) as i64;
            if c >= 2 && c > k {
                return Some(format!("{acc}:g.{ts}{}[{}]", String::from_utf8_lossy(&u), c - k));
            }
        }
        return Some(if s == e { format!("{acc}:g.{s}del") } else { format!("{acc}:g.{s}_{e}del") });
    }
    if r.is_empty() {
        let sh = sh?;
        let ins = sh.seq;
        let len = ins.len() as i64;
        // Einfügung zwischen e und e+1 (Var: start = end + 1).
        let e = v.end + sh.len;
        if let Some((u, c, ts)) = repeat(&ins, e) {
            let k = (ins.len() / u.len()) as i64;
            if c >= 2 || (c >= 1 && k >= 2) {
                return Some(format!("{acc}:g.{ts}{}[{}]", String::from_utf8_lossy(&u), c + k));
            }
        }
        if let Some(prev) = get(e - len + 1, e) {
            if prev == ins.as_slice() {
                let s = e - len + 1;
                return Some(if len == 1 { format!("{acc}:g.{e}dup") } else { format!("{acc}:g.{s}_{e}dup") });
            }
        }
        return Some(format!("{acc}:g.{}_{}ins{}", e, e + 1, String::from_utf8_lossy(&ins)));
    }
    let a_s = String::from_utf8_lossy(a);
    if r.len() == a.len() && revcomp(r) == *a {
        return Some(format!("{acc}:g.{}_{}inv", v.start, v.end));
    }
    Some(if v.start == v.end { format!("{acc}:g.{}delins{a_s}", v.start) } else { format!("{acc}:g.{}_{}delins{a_s}", v.start, v.end) })
}

