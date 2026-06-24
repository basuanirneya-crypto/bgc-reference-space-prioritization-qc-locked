# Data

This folder documents the input data used for the BGC reference-space prioritization workflow.

Large raw datasets are not included in this repository because of file size, reproducibility, and redistribution considerations.

## Input data used

The workflow was built around:

| Data type                            | Role                                                   |
| ------------------------------------ | ------------------------------------------------------ |
| Public actinobacterial BGC records   | Query BGC dataset                                      |
| antiSMASH region-level GenBank files | Main input for BGC parsing and clustering              |
| MiBIG 4.0 records                    | Reference dataset for known biosynthetic gene clusters |
| BiG-SCAPE 2 output files             | GCF clustering and family assignment                   |
| Candidate protein FASTA files        | Input for resistance-associated feature screening      |

## Why raw data are not uploaded here

Raw antiSMASH, BiG-SCAPE and MiBIG files can be large. Some files are also best obtained directly from their original public sources to preserve versioning and attribution.

This repository therefore focuses on the workflow, scripts, summary outputs and interpretation logic rather than storing every raw input file.

## Reproducibility note

To reproduce the workflow, users should prepare their own local input folders containing:

1. antiSMASH region-level GenBank files;
2. MiBIG 4.0 reference GenBank files;
3. BiG-SCAPE 2 clustering outputs;
4. candidate GCF summary tables;
5. protein FASTA files extracted from representative BGCs.

## Interpretation caution

The input data are used for computational prioritization only.

Absence of a MiBIG-linked member in a GCF does not prove chemical novelty. It only means that the family did not cluster with a characterized MiBIG record under the selected BiG-SCAPE settings.

Experimental validation is required before making any claim about new metabolites, new scaffolds or biological activity.
