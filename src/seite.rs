//! `PREFIX.html`: die Ergebnisseite, nur aus dem Berichtsteil und dem Protokoll gebaut.
//! Eine Datei ohne Netz (Schriften eingebettet), Deutsch und Englisch, Reiter
//! „Ergebnis / Details“, hell und dunkel, Druck mit Seitenzahlen. Beide Umschalter
//! laufen ohne JavaScript. Aufbau und Stil wie apoe-wgs, hla-wgs und kir-wgs.

use crate::bericht::{aufloesen, REPO};
use serde_json::{json, Value};

const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

const CSS: &str = r#"
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1B1A19;--surface:#201F1E;--fg:#ECEBE6;--mut:#BCB9B0;--soft-fg:#A8A59C;--line:#383736;--hair:#383736;--acc-t:#D4AE5C;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#262524;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
nav.tabs{margin:28px 0 4px}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:1px;margin-top:22px;background:var(--hair);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;background:var(--surface);min-width:0}.head div.w2{grid-column:span 2}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}.head b span.nw{display:inline-block;max-width:100%;box-sizing:border-box;padding-left:2ch;text-indent:-2ch;font-size:inherit;letter-spacing:normal;text-transform:none;color:inherit;margin:0}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.card.w b{color:var(--warn)}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
.panel.fig{padding:16px 20px 10px}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
table.mx td,table.mx th{text-align:center;padding:10px 8px}table.mx th{text-transform:none;font-size:12px}table.mx td:first-child,table.mx th:first-child{text-align:left}
table.mx td.hit{outline:2px solid var(--acc);outline-offset:-3px;border-radius:6px}table.mx td.hit.unc{outline-style:dashed}
table.mx .dx{display:block;color:var(--soft-fg)}table.mx .dx.on{color:var(--fg);font-weight:500}table.mx2{margin-top:18px;border-top:1px solid var(--line)}table.mx small{display:block;font-size:11px;font-weight:400;color:var(--soft-fg)}
td.n,th.n{text-align:right;white-space:nowrap}.panel+.panel{margin-top:12px}th:last-child,td:last-child{padding-right:0}
tr.absent td{color:var(--soft-fg)}tr.absent td.g{font-weight:400}
.copies{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(19em,100%),1fr));gap:6px 28px}
.full{display:block;color:var(--soft-fg);font-size:12px}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}
.fd.off{color:var(--soft-fg);font-weight:400}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.ok{color:var(--ok)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:10px 0;border-bottom:1px solid var(--hair);font-size:13px}ul.find li:last-child{border-bottom:0}
.lv{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:10px;border:1px solid var(--okdot);vertical-align:1px;-webkit-print-color-adjust:exact;print-color-adjust:exact}.lv.certain{background:var(--okdot)}.lv.partial{background:linear-gradient(90deg,var(--okdot) 50%,transparent 50%)}.lv.none{border-color:var(--line)}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:6em}summary .c{color:var(--soft-fg);font-size:12px}
h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alist{font-size:12px;color:var(--mut);margin:4px 0 10px;overflow-wrap:anywhere}.alist b{color:var(--fg);font-weight:500}
svg{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;overflow:visible}
svg text{font-family:'IBM Plex Mono',ui-monospace,monospace}
@media (max-width:720px){.panel svg:not(.fdia){min-width:640px;max-width:none}}
svg.fdia{margin:6px 0 10px}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none!important;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
svg .ax{font-size:11px;fill:var(--soft-fg)}svg .axt{font-size:11px;fill:var(--soft-fg);letter-spacing:.06em}
svg .grid{stroke:var(--line);stroke-width:1}svg .band{fill:var(--soft)}
svg .dot.ok{fill:var(--okdot)}svg .dot.bad{fill:var(--warn)}svg .dot.zero{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .vl{font-size:11px;fill:var(--mut);font-weight:500}svg .vl.bad{fill:var(--warn)}
svg .gb{stroke-width:1.4}svg .gb.a{fill:color-mix(in srgb,var(--f4) 16%,var(--surface));stroke:var(--f4)}svg .gb.b{fill:color-mix(in srgb,var(--acc) 18%,var(--surface));stroke:var(--acc)}svg .gb.no{fill:none;stroke:var(--line);stroke-dasharray:4 3}
svg .gt{font-size:11px;font-weight:500;fill:var(--fg)}svg .gt.no{fill:var(--soft-fg);font-weight:400}svg .gc{font-size:11px;fill:var(--mut)}svg .gc.bad{fill:var(--warn);font-weight:500}
svg .sep{stroke:var(--soft-fg);stroke-dasharray:2 3}svg .fw{stroke:var(--fg);stroke-width:2}
svg .rb.r-gene{fill:var(--soft-fg)}svg .rb.r-3{fill:var(--f1)}svg .rb.r-5{fill:var(--f2)}svg .rb.r-7{fill:var(--f3)}
.keys{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:11px;color:var(--soft-fg);margin:6px 0 4px}.keys i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:6px;border:1.4px solid;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.keys i.a{background:color-mix(in srgb,var(--f4) 16%,var(--surface));border-color:var(--f4)}.keys i.b{background:color-mix(in srgb,var(--acc) 18%,var(--surface));border-color:var(--acc)}.keys i.no{border-color:var(--line);border-style:dashed}.keys i.fw{border:0;border-top:2px solid var(--fg);border-radius:0;height:6px}
.keys i.ok{background:var(--okdot);border-color:var(--okdot);border-radius:50%}.keys i.bad{background:var(--warn);border-color:var(--warn);border-radius:50%}.keys i.band{background:var(--soft);border-color:var(--line)}
.prose{padding:8px 20px}.prose p,.prose li{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}.prose ul{padding-left:18px}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'anno-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.bar,nav.tabs{display:none}section.tab-r,section.tab-d{display:block!important}section.tab-d{break-before:page}summary:after{display:none}#tt{display:none}.tip{text-decoration:none}:root{--bg:#fff;--surface:#fff;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv,svg{break-inside:avoid}h2,h4{break-after:avoid}body{font-size:11px}.card,.panel,details,.legend{box-shadow:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}}
"#;

const JS: &str = r#"
// Umschalter laufen ohne JavaScript (Radio-Felder und CSS); das Skript merkt nur die Sprache
const L=document.getElementById('L-de'),E=document.getElementById('L-en');
try{const s=localStorage.getItem('anno-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}
function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('anno-wgs-lang',l)}catch(e){}}
[L,E].forEach(x=>x.addEventListener('change',lang));lang();
document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));
const tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;
function showT(el){cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}
function hideT(){cur=null;tt.classList.remove('on')}
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()});
document.addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');if(el)showT(el)});document.addEventListener('focusout',hideT);
document.addEventListener('click',e=>{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()});
addEventListener('scroll',hideT,{passive:true});addEventListener('keydown',e=>{if(e.key==='Escape')hideT()});
addEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));
"#;

/// Runde Achsenwerte von 0 bis höchstens `top`: Schritte 1, 2 oder 5 mal Zehnerpotenz
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    (0..).map(|i| i as f64 * step).take_while(|v| *v <= top).collect()
}

/// Kleinstes rundes Achsenende ab v
fn axis_top(v: f64) -> f64 {
    let v = v.max(1.0);
    let p = 10f64.powf(v.log10().floor());
    [1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= v).unwrap()
}

/// Tabelle in einem Rahmen. Eine Spalte steht rechts (Kopf und Zellen), wenn alle ihre
/// Zellen Zahlen sind, sonst links.
fn grid(head: &[String], rows: &[Vec<String>]) -> String {
    let numeric = |c: &str| {
        let c = c.trim();
        matches!(c, "-" | "✓" | "✗" | "") || (c.trim_start_matches('-').starts_with(|ch: char| ch.is_ascii_digit()) && c.chars().all(|ch| ch.is_ascii_digit() || " .,/()-–".contains(ch)))
    };
    let right: Vec<bool> = (0..head.len()).map(|i| i > 0 && rows.iter().any(|r| r.get(i).is_some_and(|c| c.starts_with(|ch: char| ch.is_ascii_digit() || ch == '-'))) && rows.iter().all(|r| r.get(i).is_none_or(|c| numeric(c)))).collect();
    let mut o = String::from("<div class=\"panel\"><table><thead><tr>");
    for (i, h) in head.iter().enumerate() {
        o.push_str(&format!("<th{}>{h}</th>", if right[i] { " class=\"n\"" } else { "" }));
    }
    o.push_str("</tr></thead><tbody>");
    for r in rows {
        o.push_str("<tr>");
        for (i, c) in r.iter().enumerate() {
            o.push_str(&format!("<td class=\"{}\">{c}</td>", if i == 0 { "g" } else if right.get(i) == Some(&true) { "n" } else { "" }));
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table></div>\n");
    o
}

/// Zahl mit Tausendertrennung der Sprache.
fn zahl(n: u64, de: bool) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            o.push(if de { '.' } else { ',' });
        }
        o.push(c);
    }
    o
}

/// Balken je Zeile. `log`: Achse in Zehnerpotenzen ab 1 (im Titel genannt).
fn balken(d: &Value, r: &dyn Fn(&Value) -> String, de: bool) -> String {
    let leer = vec![];
    let werte: Vec<u64> = d["x"]["values"].as_array().unwrap_or(&leer).iter().map(|v| v.as_u64().unwrap_or(0)).collect();
    let namen: Vec<String> = d["y"]["values"].as_array().unwrap_or(&leer).iter().map(|v| if v.is_object() { r(v) } else { esc(v.as_str().unwrap_or("")) }).collect();
    let log = d["scale"] == "log";
    let hoechst = werte.iter().copied().max().unwrap_or(0) as f64;
    let ende = if log { hoechst.max(10.0).log10().ceil() } else { axis_top(hoechst) };
    let (l, wd) = (330.0, 480.0);
    let x = |v: f64| l + if log { (v.max(1.0)).log10() } else { v } / ende * wd;
    let yb = 12.0 + 26.0 * werte.len() as f64;
    let mut o = format!("<svg viewBox=\"0 0 900 {}\" role=\"img\">", yb + 44.0);
    let marken: Vec<f64> = if log { (0..=ende as i32).map(|i| 10f64.powi(i)).collect() } else { ticks(ende) };
    for v in marken {
        o.push_str(&format!("<line class=\"grid\" x1=\"{0:.1}\" y1=\"8\" x2=\"{0:.1}\" y2=\"{yb}\"/><text class=\"ax\" x=\"{0:.1}\" y=\"{1}\" text-anchor=\"middle\">{2}</text>", x(v), yb + 14.0, zahl(v as u64, de)));
    }
    for (i, (n, w)) in namen.iter().zip(&werte).enumerate() {
        let yy = 12.0 + 26.0 * i as f64;
        o.push_str(&format!("<text class=\"gc\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{n}</text>", l - 10.0, yy + 13.0));
        let breite = if *w == 0 { 0.0 } else { (x(*w as f64) - l).max(2.0) };
        if *w > 0 {
            o.push_str(&format!("<rect class=\"va\" x=\"{l}\" y=\"{yy}\" width=\"{breite:.1}\" height=\"17\" rx=\"2\"/>"));
        }
        o.push_str(&format!("<text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{}</text>", l + breite + 6.0, yy + 13.0, zahl(*w, de)));
    }
    let achse = if log { if de { " (logarithmisch)" } else { " (log scale)" } } else { "" };
    o.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{yb}\" x2=\"{:.1}\" y2=\"{yb}\"/><line class=\"axl\" x1=\"{l}\" y1=\"8\" x2=\"{l}\" y2=\"{yb}\"/><text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}{achse}</text></svg>", l + wd, l + wd / 2.0, yb + 36.0, r(&d["x"]["label"])));
    o
}

fn sprache(t: &Value, log: &[Value], de: bool) -> String {
    let m = t["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    // große Zahlen in den Argumenten mit Tausendertrennung
    let r = |x: &Value| {
        let mut x = x.clone();
        for v in x["args"].as_object_mut().into_iter().flat_map(|a| a.values_mut()) {
            if let Some(n) = v.as_u64() {
                *v = json!(zahl(n, de));
            }
        }
        esc(&aufloesen(&m, &x))
    };
    let k = |x: &str| r(&json!({"key": x}));
    let w = |d: &'static str, e: &'static str| if de { d } else { e };
    let leer = vec![];
    let liste = |v: &Value| v.as_array().unwrap_or(&leer).clone();
    let zelle = |v: &Value| match v {
        Value::Null => "-".into(),
        Value::Object(_) => r(v),
        Value::String(s) => esc(&if de && s.ends_with(" %") { s.replace('.', ",") } else { s.clone() }),
        Value::Number(n) => n.as_u64().map(|n| zahl(n, de)).unwrap_or_else(|| if de { n.to_string().replace('.', ",") } else { n.to_string() }),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => esc(&x.to_string()),
    };
    let h = &t["head"];
    let text = |v: &Value| esc(v.as_str().unwrap_or("-"));
    let mut o = format!("<div class=\"ruo\">{}</div>\n<div class=\"eyebrow\">{}</div><h1>{}</h1>\n", r(&h["notice"]), w("Varianten im Genom", "Variants in the genome"), text(&h["sample"]));
    let daten = liste(&h["data"]);
    let eingabe = liste(&h["inputs"]).iter().find(|x| x["role"] == "input").map(|x| text(&x["name"])).unwrap_or("-".into());
    let stand = |anfang: &str| daten.iter().filter_map(|d| d["release"].as_str()).find(|s| s.starts_with(anfang)).map(esc).unwrap_or_else(|| "-".into());
    let kopf = [
        (w("Eingabe", "Input"), eingabe),
        (w("Berichtsnummer", "Report number"), format!("ANNO-{}", h["result"]["crc32"].as_str().unwrap_or("").to_uppercase())),
        (w("Referenz", "Reference"), text(&h["assembly"])),
        (w("Laufzeit", "Run time"), h["runtime_s"].as_f64().map(|s| format!("{s:.0} s")).unwrap_or("-".into())),
        ("Software", format!("anno-wgs {}", text(&h["version"]))),
        ("ClinVar", stand("ClinVar")),
        ("gnomAD", stand("gnomAD")),
        (
            w("Qualität", "Quality"),
            if t["quality"]["ok"] == true { format!("<i class=\"ok\">{}</i>", w("bestanden", "passed")) } else { format!("<i class=\"warn\">{}</i>", w("eingeschränkt", "limited")) },
        ),
    ];
    o.push_str("<div class=\"head\">");
    for (a, b) in kopf {
        o.push_str(&format!("<div><span>{a}</span><b>{b}</b></div>"));
    }
    o.push_str(&format!("</div>\n<nav class=\"seg tabs\"><label for=\"T-r\">{}</label><label for=\"T-d\">Details</label></nav>\n<section class=\"tab-r\">\n", w("Ergebnis", "Result")));
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><ul class=\"find\">", k("sec-findings")));
    for f in liste(&t["findings"]) {
        o.push_str(&format!("<li><i class=\"lv {}\"></i>{}</li>", text(&f["certainty"]["level"]), r(&f["text"])));
    }
    o.push_str(&format!(
        "</ul></div>\n<p class=\"note\"><i class=\"lv certain\"></i>{} &nbsp; <i class=\"lv partial\"></i>{} &nbsp; <i class=\"lv none\"></i>{}</p>\n",
        w("gut belegt und mindestens 2 ClinVar-Sterne", "well supported and at least 2 ClinVar stars"),
        w("mit Vorbehalt", "with reservation"),
        w("schwach belegt oder keine Aussage", "weakly supported or no statement")
    ));
    let mut detail = String::new();
    for x in liste(&t["results"]) {
        let ziel = if x["detail"] == true { &mut detail } else { &mut o };
        ziel.push_str(&format!("<h2>{}</h2>\n", r(&x["title"])));
        if x["kind"] == "chart" {
            ziel.push_str(&format!("<div class=\"panel fig\">{}</div>\n", balken(&x["chart"], &r, de)));
            continue;
        }
        let kopf: Vec<String> = liste(&x["columns"]).iter().map(&r).collect();
        let zeilen: Vec<Vec<String>> = liste(&x["rows"]).iter().map(|z| liste(z).iter().map(zelle).collect()).collect();
        ziel.push_str(&grid(&kopf, &zeilen).replacen("class=\"panel\"", "class=\"panel weit\"", usize::from(kopf.len() > 6)));
        if x["note"].is_object() {
            ziel.push_str(&format!("<p class=\"note\">{}</p>\n", r(&x["note"])));
        }
    }
    o.push_str(&format!("<h2>{}</h2>\n", k("sec-quality")));
    let zeilen: Vec<Vec<String>> = liste(&t["quality"]["items"])
        .iter()
        .map(|q| {
            let ok = match q["ok"].as_bool() {
                Some(true) => "<span class=\"ok\">✓</span>",
                Some(false) => "<span class=\"warn\">✗</span>",
                None => "-",
            };
            vec![r(&q["label"]), zelle(&q["value"]), r(&q["requirement"]), ok.into()]
        })
        .collect();
    o.push_str(&grid(&[w("Prüfung", "Check").into(), w("Wert", "Value").into(), w("Anforderung", "Requirement").into(), w("erfüllt", "met").into()], &zeilen));
    let absaetze = |titel: &str, v: Vec<String>| format!("<h2>{titel}</h2>\n<div class=\"panel prose\"><ul>{}</ul></div>\n", v.iter().map(|x| format!("<li>{x}</li>")).collect::<String>());
    let texte = |v: &Value| liste(v).iter().map(|x| r(if x["text"].is_object() { &x["text"] } else { x })).collect::<Vec<_>>();
    o.push_str(&absaetze(&k("sec-meaning"), texte(&t["meaning"])));
    o.push_str(&absaetze(&k("sec-limits"), texte(&t["limits"])));
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><p>{}</p></div>\n", k("sec-method"), r(&t["method"]["text"])));
    o.push_str(&absaetze(&k("sec-validation"), texte(&t["validation"])));
    o.push_str(&absaetze(
        &k("sec-references"),
        liste(&t["references"])
            .iter()
            .map(|x| {
                let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| x["url"].as_str().unwrap_or("").into());
                format!("{} <a href=\"{1}\">{1}</a>", text(&x["apa"]), esc(&link))
            })
            .collect(),
    ));
    o.push_str("</section>\n<section class=\"tab-d\">\n");
    o.push_str(&detail);
    if !daten.is_empty() {
        o.push_str(&format!("<h2>{}</h2>\n", k("sec-data")));
        o.push_str(&grid(&[w("Datei", "File").into(), w("Stand", "Release").into(), w("Lizenz", "License").into()], &daten.iter().map(|d| vec![text(&d["name"]), text(&d["release"]), text(&d["license"])]).collect::<Vec<_>>()));
    }
    let entscheidungen: Vec<&Value> = log.iter().filter(|e| e["kind"] == "decision").collect();
    if !entscheidungen.is_empty() {
        o.push_str(&absaetze(w("Entscheidungen des Programms", "Decisions of the program"), entscheidungen.iter().take(200).map(|d| format!("<b>{} · {}</b>: {} <span class=\"note\">({})</span>", text(&d["step"]), text(&d["subject"]), text(&d["decision"]), text(&d["reason"]))).collect()));
    }
    if let Some(hd) = log.iter().find(|e| e["kind"] == "header") {
        let wert = |v: &Value| esc(&v.as_str().map(String::from).unwrap_or_else(|| v.to_string()));
        let mut zeilen: Vec<Vec<String>> = vec![];
        for g in ["parameters", "environment_set"] {
            for (n, v) in hd[g].as_object().into_iter().flatten().filter(|x| x.0 != "data") {
                zeilen.push(vec![esc(n), wert(v)]);
            }
        }
        zeilen.push(vec![w("Befehl", "command").into(), liste(&hd["command"]).iter().map(wert).collect::<Vec<_>>().join(" ")]);
        zeilen.push(vec!["Commit".into(), wert(&hd["commit"])]);
        o.push_str(&format!("<h2>{}</h2>\n{}", w("Parameter des Laufs", "Parameters of the run"), grid(&["Parameter".into(), w("Wert", "Value").into()], &zeilen)));
        let zeilen: Vec<Vec<String>> = liste(&hd["inputs"]).iter().map(|x| vec![wert(&x["role"]), text(&x["name"]), x["bytes"].as_u64().map_or("-".into(), |n| zahl(n, de)), text(&x["crc32"])]).collect();
        o.push_str(&format!("<h2>{}</h2>\n{}", w("Eingabedateien", "Input files"), grid(&[w("Rolle", "Role").into(), w("Datei", "File").into(), "Bytes".into(), "CRC-32".into()], &zeilen)));
    }
    o.push_str(&format!("</section>\n<footer><p>{} · <a href=\"{REPO}\">{REPO}</a></p><p>{}</p></footer>\n", text(&h["tool"]), r(&h["notice"])));
    o
}

const CSS_DAZU: &str = "
svg .va{fill:var(--acc)}svg .axl{stroke:var(--soft-fg);stroke-width:1}
.panel.weit table{font-size:12px}.panel.weit td{padding:9px 14px 9px 0;overflow-wrap:break-word;min-width:5.5em}.panel.weit th{font-size:10px;vertical-align:bottom}.panel.weit td.g{min-width:0}.panel.weit td.n{min-width:0}
.head i{font-style:normal}.panel.weit td:nth-child(4){min-width:8.5em}main{max-width:1240px}.bar-in{max-width:1240px}
@media print{.panel.weit{overflow:visible;padding:4px 8px}.panel.weit table{font-size:7.2px;table-layout:auto}.panel.weit th{font-size:6px;letter-spacing:.02em}.panel.weit td,.panel.weit th{padding:4px 5px 4px 0;min-width:0!important;overflow-wrap:anywhere}.panel.weit td:nth-child(4),.panel.weit th{overflow-wrap:normal}}
";

/// Die Seite aus dem Berichtsteil; erste Sprache aus ANNO_LANG (de/en), sonst LANG.
pub fn bauen(teil: &Value, log: &[Value]) -> String {
    let lang = std::env::var("ANNO_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let de = lang.starts_with("de");
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500)) + CSS_DAZU;
    let probe = esc(teil["head"]["sample"].as_str().unwrap_or(""));
    let nr = teil["head"]["result"]["crc32"].as_str().unwrap_or("").to_uppercase();
    // im CSS-Text der Fußzeile nur einfache Zeichen
    let fuss: String = probe.chars().filter(|c| c.is_ascii_alphanumeric() || "._- ".contains(*c)).collect();
    let an = |x: bool| if x { " checked" } else { "" };
    format!(
        "<!DOCTYPE html>\n<html lang=\"{}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>anno-wgs · {probe}</title>\n<style>{css}\n@page{{@bottom-left{{content:'{fuss} · ANNO-{nr} · anno-wgs · RUO'}}}}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> anno-wgs</div><nav class=\"seg lang\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n<script>{JS}</script></body></html>\n",
        if de { "de" } else { "en" },
        an(de),
        an(!de),
        sprache(teil, log, true),
        sprache(teil, log, false)
    )
}
