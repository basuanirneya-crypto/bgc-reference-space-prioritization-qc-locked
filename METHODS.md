# Methods Summary

This document summarises the computational methods used in this pipeline for use in thesis Methods sections. Adjust as needed for your specific parameter choices and genome set.

---

## Genome mining and BGC prediction

Biosynthetic gene cluster (BGC) prediction was performed using antiSMASH (Blin et al., 2023) on NCBI actinobacterial genome assemblies. The exact antiSMASH version, number of assemblies, and accession-selection criteria are not fully recoverable from the committed accuracy-locked result package; where exact values are required, use the original run logs or regenerate the upstream workflow with explicitly recorded parameters. Completion of antiSMASH runs was tracked using an accession-based completion check script (`01_antismash_accession_processing.py`).

---

## BGC clustering against MiBIG

Predicted BGC regions (antiSMASH `.gbk` output files) were clustered against the Minimum Information about a Biosynthetic Gene cluster (MiBIG) reference database version 4.0 (Terlouw et al., 2023) using BiG-SCAPE 2 (Navarro-Muñoz et al., 2020) in mixed-mode (`--mix`) to allow cross-class comparisons. The committed repository records the scripted batching logic (`02_bigscape_mibig_batch_clustering.py`) but not all upstream runtime parameters from the original BiG-SCAPE run; script defaults should therefore be treated as reproducibility scaffolding unless the original upstream run log is also available.

Gene cluster families (GCFs) were classified as "known" if they clustered with a MiBIG entry or as "putatively novel" if they did not.

---

## GCF novelty scoring and prioritization

Putatively novel GCFs were further filtered to remove:
- Families flagged as artefact-suspect (based on `artifact_suspect` metadata from BiG-SCAPE output).
- Families in which all member BGCs were located on contig edges (`all_contig_edge` flag).

Remaining novel non-artefact GCFs were scored using a multi-feature priority scoring scheme:

| Feature | Score contribution |
|---------|-------------------|
| NRPS, PKS, or RiPP biosynthetic class annotation | +3 |
| Hybrid/mixed biosynthetic class annotation | +1 |
| Terpene class | +1 |
| Ectoine, siderophore, or metallophore class | +0.5 |
| Zero contig-edge members (complete families) | +2 |
| Contig-edge fraction ≤ 25% | +1.5 |
| Contig-edge fraction ≤ 50% | +1 |
| Family size ≥ 15 BGCs | +1 |

The top 50 families by priority score were selected as candidate GCFs for downstream screening.

A final multi-feature ranking was additionally computed for candidate GCFs:

| Score component | Description |
|----------------|-------------|
| Novelty score | Fixed contribution (2.0) for all confirmed novel families |
| Family size score | 0.5–1.5 based on number of members |
| Completeness score | 0.25–2.0 based on contig-edge fraction |
| Biosynthetic class score | 0.5–2.5 based on biosynthetic class annotation |
| Resistance signal score | 0–3 based on preliminary Pfam/keyword resistance signals (capped at 3) |

GCFs with total priority score ≥ 8 were classified as High priority; ≥ 6 as Medium; below 6 as Low (`03_gcf_novelty_scoring_and_prioritization.py`).

---

## Preliminary self-resistance screening

Two levels of preliminary self-resistance screening were performed on candidate GCFs:

**Pfam-level screen:** Pfam domain profiles (PF accessions) associated with candidate GCF families were cross-referenced against a curated set of resistance-associated Pfam entries, including ABC transporter domains (PF00005, PF00664, PF00528, PF01061), MFS transporters (PF07690), acetyltransferases (PF00583), and lanthipeptide cyclase domains (PF05147). Hits were annotated with a preliminary resistance type and evidence strength. This screen is a domain-level signal only and does not confirm functional resistance.

**GBK annotation keyword screen:** CDS product and gene annotations from representative GenBank files of each candidate GCF were searched for curated resistance-associated keywords spanning: ABC/efflux transporters, immunity proteins, target-modification genes (e.g. rRNA methyltransferases, ERM-type), duplicated essential target candidates (e.g. DNA gyrase, topoisomerase, dihydrofolate reductase), drug inactivation/modification enzymes, and resistance-associated regulators (e.g. TetR-type). Evidence was classified as moderate-to-strong (immunity, target modification, duplicated essential target) or weak (transporters, redox enzymes) based on prior literature.

---

## AMRFinderPlus screening

Representative protein sequences from candidate GCF regions were exported from antiSMASH GenBank files as a multi-FASTA (`candidate_gcf_cds_proteins_from_gbk.faa`) and screened using NCBI AMRFinderPlus (Feldgarden et al., 2021). The exact AMRFinderPlus version used for the committed locked package is not fully recoverable from the repository alone; the committed AMRFinder output should be treated as an annotation-derived evidence layer and independently rerun before publication-level claims. Results were parsed and filtered to produce a clean summary table (`04_candidate_gcf_amrfinder_screening.py`).

AMRFinder hits should be interpreted as preliminary resistance-associated signals. Confirmation using CARD/RGI (Alcock et al., 2023), Resfams, BacMet, or ARTS (Alanjary et al., 2017) is recommended for any candidate taken to wet-lab validation.

---

## References
## Citation / acknowledgement

antiSMASH: Blin et al. (2023) *Nucleic Acids Research*. doi:10.1093/nar/gkad344  
MIBiG 4.0: Zdouc et al. (2025) *Nucleic Acids Research*. doi:10.1093/nar/gkae1115  
BiG-SCAPE/CORASON: Navarro-Muñoz et al. (2020) *Nature Chemical Biology*. doi:10.1038/s41589-019-0400-9  
AMRFinderPlus: Feldgarden et al. (2021) *Scientific Reports*. doi:10.1038/s41598-021-91456-0  
Pfam: Mistry et al. (2021) *Nucleic Acids Research*. doi:10.1093/nar/gkaa913
