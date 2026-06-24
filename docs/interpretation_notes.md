# Interpretation Notes

This document explains how to interpret the main terms and outputs used in this BGC reference-space prioritization workflow.

The goal is to avoid overclaiming. All results should be understood as computational prioritization results, not experimental discovery claims.

## 1. Putatively novel GCF

In this workflow, a **putatively novel GCF** means:

> a gene cluster family with no MiBIG-linked member at the selected BiG-SCAPE cutoff.

This is an operational definition.

It does not prove:

* chemical novelty;
* new metabolite production;
* new scaffold discovery;
* biological activity;
* experimental validation.

It only means that the family did not cluster with a characterized MiBIG reference BGC under the selected clustering settings.

## 2. MiBIG-linked GCF

A **MiBIG-linked GCF** is a gene cluster family that contains at least one MiBIG reference BGC.

This suggests that the family is related to a previously characterized biosynthetic gene cluster.

However, MiBIG linkage should not be interpreted too simplistically. A MiBIG-linked family may still contain biological diversity, strain-level variation, pathway variants, or uncharacterized related chemistry.

## 3. BiG-SCAPE cutoff

The main analysis uses a BiG-SCAPE cutoff of 0.3.

This cutoff affects how tightly or broadly BGCs are grouped into gene cluster families.

A different cutoff could change:

* the total number of GCFs;
* the number of MiBIG-linked families;
* the number of putatively novel families;
* the candidate shortlist.

Therefore, all novelty language in this repository is cutoff-dependent.

## 4. Contig-edge filtering

BGCs located at contig edges may be incomplete because genome assembly ended before the full biosynthetic locus was captured.

In this workflow, families composed entirely of contig-edge BGCs are excluded as likely artefact-prone families.

This makes the shortlist more conservative.

However, this filtering may also remove some real but fragmented BGCs. Therefore, contig-edge filtering improves caution but is not biologically perfect.

## 5. Curated candidate GCF

A **curated candidate GCF** means that the family passed the main computational filters:

1. no MiBIG-linked member at the selected cutoff;
2. not composed entirely of contig-edge BGCs;
3. available representative BGC or protein sequence information;
4. suitable for downstream manual inspection.

A curated candidate GCF is not a validated discovery.

It is a prioritized hypothesis.

## 6. Resistance-associated feature screening

Resistance-associated feature screening was used as one additional prioritization layer.

**Correction notice:** an earlier version of this document stated that the AMRFinderPlus result identified a class A beta-lactamase-like homolog in `FAM_00512`. That statement was incorrect and has been removed. In the corrected, accuracy-locked AMRFinder mapping, the class A beta-lactamase hit belongs to `FAM_00693`, not `FAM_00512`.

The corrected AMRFinder mapping is as follows:

* `FAM_00512` is present in the 493-family candidate universe but has **0 mapped AMRFinder hits** in the accuracy-locked results. It is not a lead and is not AMRFinder-positive.
* `FAM_00693` carries the class A beta-lactamase AMRFinder hit (`bla`, class A beta-lactamase).
* `FAM_00104` carries the other AMRFinder hit, an Erm-type 23S rRNA methyltransferase (`erm`, 23S ribosomal RNA methyltransferase Erm).

This should be interpreted cautiously.

Possible interpretations for an AMRFinder hit such as those in `FAM_00104` and `FAM_00693` include:

* a resistance-associated gene near a candidate BGC;
* a resistance-associated enzyme homolog with unclear pathway relevance;
* a generic homolog unrelated to the biosynthetic product;
* a false-positive or low-specificity annotation;
* a lead for deeper manual comparative analysis.

These AMRFinder results do not prove that `FAM_00104` or `FAM_00693` produce a beta-lactam or macrolide compound, and they do not constitute confirmed resistance or validated self-resistance. AMRFinder evidence in this workflow is annotation-derived prioritisation evidence only.

## 7. What the workflow can support

This workflow can support statements such as:

* “This pipeline prioritizes public actinobacterial BGC families for downstream inspection.”
* “This GCF has no MiBIG-linked member at the selected BiG-SCAPE cutoff.”
* “This candidate family passed contig-edge filtering.”
* “This family may deserve manual biosynthetic and comparative genomic analysis.”
* “This AMRFinderPlus hit may provide a prioritization clue.”

## 8. What the workflow cannot support

This workflow cannot support statements such as:

* “A new antibiotic was discovered.”
* “A new natural product scaffold was discovered.”
* “This GCF is chemically novel.”
* “This BGC is experimentally active.”
* “This resistance gene proves the product class.”
* “This family definitely produces a bioactive metabolite.”

## 9. Experimental validation required

To move from computational prioritization to discovery, the following would be required:

1. manual BGC inspection;
2. comparison of domain architecture and biosynthetic logic;
3. genome-context analysis;
4. LC-MS/MS dereplication;
5. metabolite detection;
6. purification and structure elucidation;
7. bioactivity testing;
8. genetic or biochemical validation.

## 10. Best interpretation of this repository

The best interpretation of this repository is:

> a conservative, reproducible, reference-space workflow for reducing a large public BGC dataset into a smaller candidate set for expert natural-product genome-mining follow-up.

It is a prioritization framework, not a discovery endpoint.
