//! Trägt den Git-Commit als ANNO_WGS_COMMIT ein (Protokollkopf, `--version`).
//! Ohne Git (z. B. aus einem Quellarchiv) bleibt er "unknown".

fn main() {
    println!("cargo:rerun-if-changed=.git/HEAD");
    println!("cargo:rerun-if-changed=.git/index");
    println!("cargo:rerun-if-env-changed=ANNO_WGS_COMMIT");
    if std::env::var("ANNO_WGS_COMMIT").is_ok() {
        return;
    }
    if let Ok(o) = std::process::Command::new("git").args(["rev-parse", "--short=12", "HEAD"]).output() {
        if o.status.success() {
            let c = String::from_utf8_lossy(&o.stdout).trim().to_string();
            let sauber = std::process::Command::new("git").args(["diff", "--quiet", "HEAD"]).status().map(|s| s.success()).unwrap_or(true);
            println!("cargo:rustc-env=ANNO_WGS_COMMIT={c}{}", if sauber { "" } else { "+changes" });
        }
    }
}
