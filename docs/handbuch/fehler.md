# Fehlercodes

Endet ein Lauf mit Fehler, steht auf der Fehlerausgabe `anno-wgs: Fehler AW-E…: <Meldung>` und darunter, was zu tun ist; im [Protokoll](formate/protokoll.md) steht dasselbe als `error`-Zeile. Rückgabewert 1, bei falschem Aufruf 2. Ein Code ändert nie seine Bedeutung.

## AW-E001
Falscher Aufruf: Argument fehlt, unbekannte Option oder ungültiger Wert. `anno-wgs` ohne Argumente zeigt die Aufrufzeilen; [annotate](befehle/annotate.md) beschreibt jede Option.

## AW-E010
Eingabedatei fehlt: VCF, GTF, FASTA oder Paketdatei gibt es unter dem Pfad nicht. Pfad prüfen; Pfade mit Leerzeichen in Anführungszeichen setzen.

## AW-E011
Eingabedatei leer (Größe 0), meist ein abgebrochener Download oder Kopiervorgang. Datei neu laden.

## AW-E012
Ordner statt Datei, oder bei `--paket` eine Datei statt des Ordners.

## AW-E013
Datenpaket unvollständig: im [Paketordner](formate/paketordner.md) fehlt die Transkriptdatei `*.gtf.gz`. Paket vollständig entpacken oder `--gtf` angeben.

## AW-E014
Eingabe oder Paket beschädigt: ungültiges VCF/BCF, falsches Paketformat oder abgeschnittene Datei. Datei neu laden; ein Paket mit `anno-wgs-paket pruefen` prüfen.

## AW-E015
Lesen oder Schreiben fehlgeschlagen: Datenträger getrennt, Netzlaufwerk weg oder Platte voll. Auf eine lokale Platte mit freiem Platz kopieren und neu starten.

## AW-E016
Genome-Build nicht unterstützt: VCF oder FASTA liegen weder auf GRCh38 noch auf GRCh37 (erkannt an den Längen der Hauptchromosomen), mischen Contigs zweier Builds, oder VCF und Referenz gehören zu verschiedenen Builds. VCF und Referenz desselben Builds angeben; andere Builds zuerst umrechnen. `ANNO_BUILD_PRUEFEN=0` schaltet die Prüfung ab (dann gilt GRCh38).

## AW-E020
Ergebnis oder Protokoll lässt sich nicht schreiben: Ausgabeordner fehlt oder ist schreibgeschützt.

## AW-E021
`anno-wgs diag` findet `PREFIX.log.jsonl` oder `PREFIX.log.txt` nicht. Das Präfix der Ausgabe angeben (`aus.vcf.gz` → `aus`).

## AW-E099
Interner Fehler (Programmfehler). Das Diagnosepaket (`anno-wgs diag PREFIX`) mit einer Beschreibung an den Issue-Tracker schicken.
