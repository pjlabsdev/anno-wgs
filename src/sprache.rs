//! Sprache der Meldungen: Englisch, auf Wunsch Deutsch. Protokoll und Entscheidungen sind
//! immer englisch, damit Programme und Menschen dasselbe lesen.

/// Deutsch, wenn `ANNO_LANG` (sonst `LANG`) mit "de" beginnt; wie die Ergebnisseite.
pub fn deutsch() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var("ANNO_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase().starts_with("de"))
}

/// Meldung in der gewählten Sprache: `txt!("english {x}", "deutsch {x}")`, Argumente wie bei `format!`.
#[macro_export]
macro_rules! txt {
    ($en:literal, $de:literal $(, $a:expr)* $(,)?) => {
        if $crate::sprache::deutsch() { format!($de $(, $a)*) } else { format!($en $(, $a)*) }
    };
}
