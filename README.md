# Experimental coverage and the interpretation of AlphaFold confidence in human clotting proteins

Code, cached source records and result tables for the manuscript of the same name.
Every table and figure in the manuscript and its supplement can be rebuilt from this
repository without network access.

## What the study asks

AlphaFold gives each residue a confidence score, the pLDDT. Positions that carry
pathogenic missense variants tend to score higher than positions that carry benign
ones. Pathogenic and benign variants are not spread evenly along a protein, so part
of that difference may only reflect where the variants lie. The study measures how
large that part is in factor VIII (FVIII), factor IX (FIX) and von Willebrand factor
(VWF).

<p align="center">
  <img src="analysis/Figure_1.png" width="620"
       alt="Three panels, one per protein, showing pLDDT along the sequence with domain boxes above and tracks below for positions observed in the primary crystal structure, positions observed in any PDB entry, pathogenic sites and benign sites. In factor VIII the B domain scores below 50 throughout and holds most benign sites.">
</p>

Figure 1 of the manuscript. The line is pLDDT along each reference sequence. The
tracks below it show which positions have been observed in a crystal structure and
where the annotated sites lie. In FVIII the B domain scores below 50 at every
position, has no experimental coordinates, and holds 21 of the 31 benign sites.

## What it finds

| | FVIII | FIX | VWF |
|---|---|---|---|
| Pathogenic sites / benign sites | 234 / 31 | 106 / 19 | 130 / 43 |
| Pathogenic minus benign, mean pLDDT | 43.6 | 19.2 | 4.6 |
| Share due to where the sites lie, one crystal structure | 82% | 23% | 35% |
| Share due to where the sites lie, any PDB entry | 83% | 56% | −2% |
| Share due to where the sites lie, folded domain or not | 84% | 70% | 6% |

These figures come from the main clinical analysis, which keeps every ClinVar missense
assertion whatever its indication (`main` in the tables). A sensitivity analysis
(`restricted`) keeps only indications consistent with a germline inherited disorder of
haemostasis in that protein, together with assertions recorded without a disease term.
Under it the FVIII difference is 43.5 points and the compositional share is the same.

<p align="center">
  <img src="analysis/Figure_3.png" width="620"
       alt="Top row: pLDDT at pathogenic and benign sites inside and outside the primary crystal structure for each protein. Bottom row: the pathogenic minus benign difference split into a composition part and a within-region part under three definitions of region, with 95% ranges.">
</p>

Figure 3 of the manuscript. The top row shows the score at each annotated site,
inside and outside the primary crystal structure. The bottom row splits the
difference between pathogenic and benign sites into a part due to where the sites
lie (composition) and a part that arises within regions.

- In FVIII about four-fifths of the difference is compositional under all three
  definitions of region.
- In FIX the answer depends on the definition: 23%, 56% or 70%.
- For FVIII labels, pLDDT adds 0.013 nats per site to a model that already knows
  the region, with a range that includes zero (−0.008 to 0.036).
- In the FVIII heavy chain, 54 of 693 residues hold 87% of the squared coordinate
  deviation from the crystal structure 2R7E, and 46 of the 54 have pLDDT below 50.
- On the residues resolved in the model and in both crystal structures, burial from the
  FVIII model agrees with a crystal structure 0.017 better in Spearman correlation than the two
  crystal structures agree with each other, with a range from −0.012 to 0.044. Below pLDDT 50
  only 79 of 1,082 FVIII positions are resolved anywhere, so that band cannot be tested.

<p align="center">
  <img src="analysis/Figure_S1.png" width="620"
       alt="Two panels, factor VIII and factor IX. Spearman correlation between burial or packing density computed from the AlphaFold model and from a crystal structure, in four bands of pLDDT, with 95% ranges. In factor VIII the correlation is near zero below pLDDT 50 and reaches the level at which two crystal structures agree at pLDDT 90 and above. In factor IX it is above 0.9 in every band that has enough residues.">
</p>

Supplementary Figure S1 of the manuscript. Points are the agreement between the
model and a crystal structure in each band of pLDDT. The dashed line is the
agreement between two crystal structures of the same protein.

Benign sites are few and only three proteins were studied, so the results are
descriptive. A reference pLDDT is the same for every substitution at a position.
These data cannot be used to classify single variants, predict severity or guide
treatment.

## Run it

Python 3.12 with the three packages in `requirements.txt`.

```
pip install -r requirements.txt
python verify.py      # reruns everything in a temporary copy and compares with the kept tables
python run_all.py     # reruns in analysis/ and overwrites the tables and figures
```

`verify.py` takes about four minutes and prints one line per table. It ends with
`36 of 36 tables reproduced` when every regenerated number agrees with the kept
one. The same check runs on each push (`.github/workflows/verify.yml`).

The scripts run in this order from inside `analysis/`:

| Step | Script | What it does |
|---|---|---|
| 1 | `analyse.py` | confidence profiles and primary coverage |
| 2 | `study.py` | superposition, block ranges, annotated-site contrasts |
| 3 | `extended.py` | archive-wide coverage, domains, decomposition, lDDT, label rules, AUC |
| 4 | `model_selection.py` | Bayesian comparison of four models of the label |
| 5 | `review_extras.py` | review status, FVIII regions, outlier segments, VWF fragments |
| 6 | `burial.py` | burial and packing density from the models against crystal structures |
| 7 | `phenotype.py` | labels under four indication rules, paired component ranges, numbering check |
| 8 | `matched.py` | matched-set comparisons, construct sensitivity, structure inventory |
| 9 | `figures.py` | Figures 1 to 4 and Supplementary Figure S1 (PNG, 400 dpi) |

Two scripts need network access and are not part of the run:
`fetch_coverage.py` rebuilds `pdb_observed.csv` from the RCSB PDB REST API, and
`fetch_variation.py` rebuilds the `P*.var` files from the EMBL-EBI Proteins API.

All random numbers in the analysis come from NumPy generators seeded from 20261220.
Results were checked with Python 3.12 and 3.13 and with NumPy 2.3.5 and 2.5.3.
Figures drawn on another machine can differ in font rendering.

## Where each table comes from

All files are in `analysis/`.

| Manuscript | File |
|---|---|
| Table 1 | `coverage_all.csv` |
| Table 2 | `blocks.csv` |
| Table 3 | `local_agreement.csv` |
| Table 4 | `matched_burial.csv`, `matched_lddt.csv` |
| Table 5 | `annotation.csv`, `label_sensitivity.csv` |
| Table 6 | `strata_ranges.csv` |
| Table 7 | `component_ranges.csv` |
| Table 8 | `model_selection.csv` |
| Table S1 | `vwf_fragments.csv` |
| Table S2 | `numbering_check.csv` |
| Table S3 | `pdb_observed.csv` |
| Table S4 | `structure_inventory.csv` |
| Table S5 | `phenotype_labels.csv` |
| Table S6 | `domains.csv` |
| Table S7 | `uncertainty_extra.csv` |
| Table S8 | `local_agreement.csv` |
| Table S9 | `outlier_segments.csv` |
| Table S10 | `burial_agreement.csv`, `burial_confidence.csv` |
| Table S11 | `construct_sensitivity.csv` |
| Table S12 | `matched_burial.csv` |
| Table S13 | `component_ranges.csv` |
| Table S14 | `strata_ranges.csv` |
| Table S15 | `discrimination.csv` |
| Table S16 | `fviii_domains_sites.csv` |
| Table S17 | `model_weights.csv` |
| Table S18 | `label_sensitivity.csv` |
| Table S19 | `review_status.csv` |
| Section 2.7, prior sensitivity | `prior_sensitivity.csv` |
| Figure 1 | `confidence.csv`, `sites.csv`, `pdb_observed.csv`, `domains.csv` |
| Figure 2 | `outliers.csv`, `confidence_bins.csv` |
| Figure 3 | `sites.csv`, `component_ranges.csv` |
| Figure 4 | `prequential.csv` |
| Figure S1 | `burial_agreement.csv` |

`sites.csv` lists every annotated position. `outliers.csv` lists the distance of
each FVIII heavy-chain residue from 2R7E. `decomposition.csv` holds the same component
estimates as Table 7, with ranges from resampling sites independently. `summary.csv`, `strata.csv`,
`alignments.csv` and `window_sensitivity.csv` hold intermediate values and checks
quoted in the text.

## Source records

All source records were retrieved on 20 December 2026.

| Files | Source | Terms |
|---|---|---|
| `P00451.fasta`, `P00740.fasta`, `P04275.fasta`, `*.features.json` | UniProt | CC BY 4.0 |
| `*F*_1.json`, `*F*_A.json` | RCSB PDB records for AlphaFold DB version 6 models; VWF in nine fragments | CC BY 4.0 |
| `FVIII.pdb`, `AF-P00740-F1-model_v6.pdb` | AlphaFold DB version 6 coordinates | CC BY 4.0 |
| `2R7E.pdb`, `3CDZ.pdb`, `1RFN.pdb`, `3LC3.pdb`, `1AUQ.pdb`, `1SQ0.pdb` | RCSB PDB | CC0 1.0 |
| `pdb_observed.csv` | observed positions in 130 PDB entries, built by `fetch_coverage.py` | CC0 1.0 |
| `P00451.var`, `P00740.var`, `P04275.var` | EMBL-EBI Proteins API variation service | see below |
| `phenotype_sites.csv` | the indications recorded against each annotated site | see below |

The Proteins API returns every variant it holds for a protein, with
cross-references to many upstream databases that have their own terms of use. The
`.var` files here keep only the fields the scripts read: position, residues,
consequence type, and the clinical significance labels with their source and
review status. The tables are the same from these files as from the full
responses. `variation_sha256.txt` gives the SHA-256 of each full response.
ClinVar assertions change, so a record downloaded later may differ.

Notes on the inputs:

- VWF has no single AlphaFold DB model. The scripts take the median score over the
  fragment models that cover a position. This gives a confidence profile. It does
  not give a three-dimensional model.
- Deposited sequence ranges for B-domain-deleted FVIII and for some VWF constructs
  run through the deletion. `fetch_coverage.py` realigns every construct to the
  reference sequence and does not use the deposited ranges.
- No patient records are included.

## Licence and status

Code is released under the MIT Licence (`LICENSE`). The result tables and figures
are released under CC BY 4.0. Neither licence covers the source records listed
above, which stay under their own terms.

[`CITATION.cff`](CITATION.cff) gives the citation record. The work is by Ronald
R. Mahomane and Johnny Mahlangu, Faculty of Health Sciences, University of the
Witwatersrand, Johannesburg. Each version of the analysis is tagged in this
repository, and the manuscript cites the tag it was built from. `CHANGELOG.md`
lists what changed between versions.
