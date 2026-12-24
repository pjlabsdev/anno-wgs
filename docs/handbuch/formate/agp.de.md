# gnomAD-Paket `.agp`

Kennung `AWGPAK1` (Format 1, Spalten je Block mit LZMA2) oder `AWGPAK2` (Format 2). gnomAD joint v4.1 exakt, alle Varianten mit AC > 0 (736.080.165).

Format 2: Blöcke zu 65.536 Einträgen (seltener Teil: 4096), je Block Spalten als Teilströme (Position, REF/ALT, Filter, AC, AN, nhomalt, FAF, grpmax, Gruppen-AC/AN), jede Spalte mit dem schnellsten Codec innerhalb des Spielraums 1,6 zum kleinsten: roh, LZMA2, rANS Ordnung 0 oder 1 (eigener Codec, `src/rans.rs`). Zahlen werden in Byte-Ebenen zerlegt (`src/spalte.rs`). Ein Bitfeld je Eintrag markiert Gruppen mit AC > 0. Ein Index am Dateiende nennt je Block Chromosom, erste und letzte Position.

Zweigeteilte Pakete: siehe [Zweiteilung](../verfahren/zweiteilung.de.md).
