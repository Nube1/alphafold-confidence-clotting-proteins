# Changes to the analysis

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
