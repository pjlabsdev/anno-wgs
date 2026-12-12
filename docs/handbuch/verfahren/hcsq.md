# Haplotyp-Folgen (HCSQ)

Liegen mehrere SNVs einer Probe im selben Codon auf demselben Haplotyp (gleiche Phase), ändert sich das Codon gemeinsam. anno-wgs schreibt dafür `INFO/HCSQ` mit der gemeinsamen Folge (`ANNO_HAPLOTYP=0` schaltet es ab). Wahrheit: phasierte Haplotypen aus HGDP+1KG und GIAB HG002, Messung mit `anno-wgs-validate haplotyp`.
