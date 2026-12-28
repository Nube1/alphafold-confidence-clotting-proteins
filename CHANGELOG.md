# Changes to the analysis

## Version 1.2.1, 28 December 2026

Documentation and code comments only. No calculation, result table or figure changes.

- The README now names the main clinical analysis correctly. Every table and figure in the main text
  uses the rule that keeps every ClinVar missense assertion (`main`). The rule limited to inherited
  disorders of haemostasis (`restricted`) is a sensitivity analysis. The version 1.2.0 README
  described it as the main one.
- The supplementary tables are renumbered in the order in which the manuscript cites them, and the
  README lists the new numbers. Entries below keep the numbers in use at the time.
- Table 7 now reports the paired block ranges from `component_ranges.csv`, as Figure 3 already did.
  The README gives that file as the source of both.

## Version 1.2.0, 26 December 2026

Added in response to review of the manuscript. No number in Tables 1 to 3 or in Supplementary
Tables S1 to S13 changes; the tables that were Tables 4 to 7 are now Tables 5 to 8, and a new
Table 4 reports the matched-set comparisons.

- **Indication of the clinical variants (`phenotype.py`).** The variation snapshots now keep the
  disease terms attached to each ClinVar assertion, and `phenotype.py` restricts the clinical
  analysis to indications consistent with a germline inherited disorder of haemostasis in that
  protein, keeping assertions recorded without a disease term. It writes `phenotype_labels.csv`
  and `phenotype_sites.csv`. The restriction drops 13 FVIII variants, 3 VWF variants and none in
  FIX, and moves the FVIII difference from 43.6 to 43.5 points. A stricter rule demanding a
  positive haemophilia or von Willebrand term is also reported: it removes every benign site,
  because benign assertions are almost always deposited without a disease term.
- **Paired ranges for both components (`phenotype.py`).** `component_ranges.csv` gives the
  composition and within-region components in points with ranges from paired circular 30-residue
  block resampling, the replicates discarded, the replicates in which a stratum held sites of only
  one group, and the smallest benign stratum. Only the folded-domain division of VWF has ten or
  more benign sites in both strata.
- **Numbering check (`phenotype.py`).** `numbering_check.csv` confirms that every retained variant
  is placed on the UniProt precursor sequence, and counts those that would also match after the
  mature-chain shift.
- **Matched-set comparisons (`matched.py`).** The model-to-crystal and crystal-to-crystal
  comparisons are recomputed on the residues resolved in the model and in both crystal structures,
  and the paired difference is formed inside each resampling replicate. It writes
  `matched_burial.csv`, `matched_lddt.csv`, `construct_sensitivity.csv` and
  `structure_inventory.csv`. The surface calculation is documented in full: probe radius, sphere
  discretisation, atom selection, occupancy and alternate locations, treatment of ligands and
  glycans, the asymmetric-unit coordinates used, and the effect of the chains present and of
  trimming the model to the crystallised construct.
- **Figures.** Figure 1 states that positions are on the precursor sequence, labels the signal
  peptide and propeptide, and adds a track for the number of VWF fragment models contributing at
  each position. Figure 2 prints the number of residues compared in each band. Figure 3 uses the
  paired block ranges and marks divisions whose strata hold fewer than ten benign sites. Figure 4
  is relabelled as posterior model probabilities under equal priors.
- `burial.py` states the probe radius and sphere discretisation explicitly; the values are
  unchanged, and so are its tables.

## Version 1.1.0, 26 December 2026

- **Burial and packing density (Section 3.2, Table S13, Figure S1).** `burial.py`
  computes relative solvent accessibility and packing density from the FVIII and
  FIX reference models and from two crystal structures of each protein, and
  compares them by band of pLDDT. At pLDDT of 70 or more the model agrees with a
  crystal structure about as well as two crystal structures agree with each
  other. Below pLDDT 50 there is no agreement in FVIII. It writes
  `burial_agreement.csv` and `burial_confidence.csv`, and `figures.py` draws
  Supplementary Figure S1 from the first.
- No other table or figure changes.

## Version 1.0.0, 26 December 2026

Changes made while preparing the archive for release. None of them alters a number
in Tables 1 to 7 or in Supplementary Tables S1 to S7 and S9 to S12.

- **Sequential model weights (Figure 4).** The Newton fit in `model_selection.py`
  took full steps and stopped after 50 iterations whether or not it had converged.
  Early in a random ordering, when nearly all sites seen so far carry one label, a
  full step can overshoot. For the two models that include pLDDT the fit then failed
  to converge for the rest of that ordering. Depending on the model, this affected up
  to 44 of the 200 orderings for FVIII, 23 for FIX and 18 for VWF. The fit now halves the step until the log
  posterior rises, stops when the largest gradient component is below 1e-8, and
  raises an error if it cannot reach that. The leave-one-out results (Table 7,
  Table S7) are unchanged, because every leave-one-out fit had converged. The
  sequential curves in `prequential.csv` and Figure 4 change: the medians move by
  up to 0.07 at some points and the bands for FVIII are narrower.
- **Prior sensitivity (Section 2.7).** `model_selection.py` now writes
  `prior_sensitivity.csv`: the leave-one-out comparisons with the prior precision
  on the slopes halved and doubled. The largest change in a per-site difference is
  0.007 nats.
- **VWF fragment table (Table S8).** `vwf_fragments.csv` counted positions covered
  by one, two or three fragment models only. Positions are covered by up to seven.
  The table now has a column for each count.
- **Outlier segments (Table S10).** `outlier_segments.csv` was in the archive but no
  script wrote it. `review_extras.py` now writes it. The values are the same.
- **Block replicates.** `label_sensitivity.csv` and `review_status.csv` have a new
  column, `valid`, with the number of block replicates that kept both groups.
- **Variation snapshots.** The `P*.var` files keep only the fields the scripts
  read. See the README.
- `run_all.py` runs the scripts in order. `verify.py` reruns them in a temporary
  copy and compares every table with the kept one.

## Corrections made before version 1.0.0

- Table 2 of the first draft did not match `blocks.csv`. The file reproduces
  exactly and the manuscript now uses it.
- `study.py` rejects seven-residue windows that span an unobserved gap. One 3CDZ
  residue (reference position 1743) had been misplaced. The 2R7E and 3CDZ
  comparison changed from 1,260 to 1,259 pairs and from 2.97 to 2.95 Å RMSD.
  Nothing else changed.
