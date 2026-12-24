# Consequences and HGVS (CSQ)

Follows the rules of Ensembl VEP 116 (default) and 105 (`--rules 105`): all SO terms for short variants, EXON/INTRON, cDNA, CDS and protein position, amino acids, codons, DISTANCE, HGVSc and HGVSp with the 3' shift as VEP, HGVSg by the HGVS recommendation.

Truth: gnomAD 4.1 exomes (VEP 105) for the core CSQ, ClinVar HGVSg and ClinVar names for HGVS. Measured with [anno-wgs-validate](../befehle/validate.md).
