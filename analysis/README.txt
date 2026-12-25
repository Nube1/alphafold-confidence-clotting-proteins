Experimental coverage and the interpretation of AlphaFold confidence in human clotting proteins
Analysis archive

RUN ORDER (offline, from a working copy of this folder)
  1. python analyse.py     confidence profiles, primary coverage        -> confidence, summary
  2. python study.py       superposition, block ranges, site contrasts  -> alignments, blocks, annotation, strata
  3. python extended.py    archive-wide coverage, domains, decomposition, lDDT, label rules, AUC (about 15 s)
  4. python model_selection.py   Bayesian comparison of four label models (about 2 min)  -> model_selection, model_weights, prequential
  5. python review_extras.py    review-status, block ranges, FVIII region sites, outlier segments, VWF fragments (about 10 s)
  6. python figures.py     Figures 1-4 (PNG, 400 dpi)
Optional, needs network: python fetch_coverage.py rebuilds pdb_observed.csv from the RCSB PDB REST API.
All source records were retrieved on 20 December 2026. Packages: requirements.txt. Results were also reproduced with Python 3.13 and NumPy 2.5.3. Seeds are fixed in the scripts.

TABLES IN THE PAPER
  Table 1 coverage_all    Table 2 blocks          Table 3 local_agreement
  Table 4 annotation, label_sensitivity           Table 5 strata_ranges    Table 6 decomposition    Table 7 model_selection
  S1 domains  S2 label_sensitivity  S3 discrimination  S4 local_agreement  S5 strata_ranges  S6 pdb_observed  S7 model_weights  S8 vwf_fragments  S9 uncertainty_extra  S10 outlier_segments
  S11 fviii_domains_sites  S12 review_status
  sites.csv lists every annotated position. outliers.csv lists FVIII heavy-chain distances.

INPUTS
  *.fasta, *.features.json   UniProt P00451, P00740, P04275 (features retrieved 20 December 2026)
  *F*_1.json, *F*_A.json     RCSB PDB sequence and confidence records for AlphaFold DB models; VWF in nine fragments
  FVIII.pdb, AF-P00740-F1-model_v6.pdb   AlphaFold DB version 6 coordinates
  2R7E, 3CDZ, 1RFN, 3LC3, 1AUQ, 1SQ0 .pdb   experimental structures, RCSB PDB
  *.var                      JSON from the EMBL-EBI Proteins API variation service; unchanged on 20 December 2026
  pdb_observed.csv           observed reference positions for 130 PDB entries (made by fetch_coverage.py)

CORRECTIONS TO THE FIRST DRAFT
  - Table 2 of the first draft did not match blocks.csv. The shipped blocks.csv reproduces exactly and is now used.
  - study.py now rejects seven-residue windows that span an unobserved gap. One 3CDZ residue (reference 1743) had been
    misplaced. The 2R7E/3CDZ comparison changes from 1,260 to 1,259 pairs and from 2.97 to 2.95 A RMSD. Nothing else changes.

NOTES
  VWF uses the median score over fragments. Fragment pooling does not produce a three-dimensional model.
  Deposited sequence ranges for B-domain-deleted FVIII and some VWF constructs run through the deletion;
  fetch_coverage.py realigns every construct instead of using them.
  AlphaFold DB and UniProt data: CC BY 4.0. No patient records are included.
