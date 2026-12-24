# Fehlercodes

Endet ein Lauf mit Fehler, steht auf der Fehlerausgabe `anno-wgs: Fehler NW-E…: <Meldung>` und darunter, was zu tun ist; im [Protokoll](formate/protokoll.de.md) steht dasselbe als `error`-Zeile. Rückgabewert 1, bei falschem Aufruf 2. Ein Code ändert nie seine Bedeutung.

## NW-E001
Falscher Aufruf: Argument fehlt, unbekannte Option oder ungültiger Wert. `anno-wgs` ohne Argumente zeigt die Aufrufzeilen; [annotate](befehle/annotate.de.md) beschreibt jede Option.

## NW-E010
Eingabedatei fehlt: VCF, GTF, FASTA oder Paketdatei gibt es unter dem Pfad nicht. Pfad prüfen; Pfade mit Leerzeichen in Anführungszeichen setzen.

## NW-E011
Eingabedatei leer (Größe 0), meist ein abgebrochener Download oder Kopiervorgang. Datei neu laden.

## NW-E012
Ordner statt Datei, oder bei `--paket` eine Datei statt des Ordners.

## NW-E013
Datenpaket unvollständig: im [Paketordner](formate/paketordner.de.md) fehlt die Transkriptdatei `*.gtf.gz`. Mit `anno-wgs paket laden ORDNER` das ganze Paket laden oder `--gtf` angeben.

## NW-E014
Eingabe oder Paket beschädigt: ungültiges VCF/BCF, falsches Paketformat oder abgeschnittene Datei. Datei neu laden; `anno-wgs paket pruefen ORDNER` prüft ein Paket.

## NW-E015
Lesen oder Schreiben fehlgeschlagen: Datenträger getrennt, Netzlaufwerk weg oder Platte voll. Auf eine lokale Platte mit freiem Platz kopieren und neu starten.

## NW-E016
Genome-Build nicht unterstützt: VCF oder FASTA liegen weder auf GRCh38 noch auf GRCh37 (erkannt an den Längen der Hauptchromosomen), mischen Contigs zweier Builds, oder VCF und Referenz gehören zu verschiedenen Builds. VCF und Referenz desselben Builds angeben; andere Builds zuerst umrechnen. `ANNO_BUILD_PRUEFEN=0` schaltet die Prüfung ab (dann gilt GRCh38).

## NW-E017
Datenpaket lässt sich nicht laden: keine Verbindung, ein Proxy oder eine Firewall sperrt die Adresse, oder die Quelle hat die Datei nicht. Verbindung prüfen und denselben Befehl noch einmal starten, er setzt fort. Mit `--quelle` geht auch ein lokaler Ordner ([paket](befehle/paketladen.de.md)).

## NW-E018
Eine Paketdatei passt nicht zum Manifest: beschädigte Übertragung, veraltete oder veränderte Datei. `anno-wgs paket laden ORDNER --ersetzen` lädt sie neu.

## NW-E020
Ergebnis oder Protokoll lässt sich nicht schreiben: Ausgabeordner fehlt oder ist schreibgeschützt.

## NW-E021
`anno-wgs diag` findet `PREFIX.log.jsonl` oder `PREFIX.log.txt` nicht. Das Präfix der Ausgabe angeben (`aus.vcf.gz` → `aus`).

## NW-E022
Ausgabe ist die Eingabe: `-i` und `-o` zeigen auf dieselbe Datei, die Eingabe würde überschrieben. Für `-o` einen anderen Namen wählen.

## NW-E099
Interner Fehler (Programmfehler). Das Diagnosepaket (`anno-wgs diag PREFIX`) mit einer Beschreibung an den Issue-Tracker schicken.
