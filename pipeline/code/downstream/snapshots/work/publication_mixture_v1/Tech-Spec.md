# Finite donor-matched RNA-share standardization

Date: 2026-09-20. Post-hoc publication supplement 2. No wet experiment.

## Question and estimand

How much do fixed-library direction scores and ranks change when observed
donor RNA shares are replaced by a common reference while retaining each
donor's observed within-type relative expression profiles?

This is a finite arithmetic scenario, not causal adjustment, reconstruction of
native tissue composition, or corrected edgeR differential expression.
Observed-count shares can reflect capture, RNA content and technical effects.

## Locked design before scoring

- Retain all 16 original donors (5 symptomatic non-SS, 11 SjS).
- Primary support: types with positive observed counts in every donor (12).
- Support diagnostic: types with at least 20 captured cells in every donor (4).
  Do not drop donors, invent missing profiles, or search alternative cutoffs.
- Normalize each donor/type profile by its full 36,601-gene count total.
  Within each support, normalize type library sizes to sum to one per donor.
- Three scenarios per support: observed donor shares; one reference equal to
  the mean of the two group-specific mean shares (group-balanced); one reference
  equal to the non-SS group mean shares. The latter is a sensitivity scenario.
- Equal-donor group mean contrast: 1e6 * (SjS mean proportion - non-SS mean
  proportion), in CPM. This is a new descriptive effect scale, not log2FC.
- Score only the existing historical 11,714-gene drug domain. Preserve full
  gene denominators; do not renormalize expression after gene restriction.
- Reuse fixed 461 ITCM effects (458 backgrounds, candidates 100/316, PA137).
  Score S = minus cosine, retaining the historical reversal convention.
  Signed absolute-effect average ranks, L2 units, zero tolerance 1e-10 in the
  stated units. Fixed alpha=0.5 pair with PA; best-single is a geometric baseline.
- Main comparisons: observed versus each of two standardized scenarios, in
  each support, single and fixed pair. Report Spearman, top46 overlap, median
  absolute rank shift, and median absolute score shift. Stable numeric profile
  ID resolves exact top46 ties; Spearman uses average ranks. Candidate percentile
  is lower-plus-half-tied background fraction with score tolerance 1e-10.
- Bootstrap 2,000 attempts, NumPy PCG64 seed 20260920, stratified by disease
  group. Reuse the same draw in all supports and scenarios. Recompute reference
  shares within every draw. Percentile intervals use linear quantiles, pointwise
  and conditional on observed profiles/fixed drug effects/support. No P values,
  no nominal-coverage claim. Preserve failures without replacement; >5% invalid
  draws makes an interval diagnostic-only.
- Bridge only: compare observed scenario point ranks with historical total16
  QL ranks on the same gene domain. This explicitly combines a support change
  with a change in effect scale, not an estimate of composition contribution.

## Acceptance and tasks

1. Hash inputs and source scripts; freeze support, gene domain and draw IDs
   before scoring. Verify prior bootstrap artifact index unchanged.
2. Independently reconstruct original 17-type total counts for all donors;
   restricted observed mixtures must match selected count sums. All profiles,
   shares and standardized mixtures must be nonnegative and sum to one.
3. Save observed support coverage, minimum cell numbers, scenario contrasts,
   binary score arrays, full-library and candidate tables, comparison intervals,
   actual draw IDs and environment. Do not round binary score sources before
   ranking; retain the prior CSV-tie lesson.
4. Algebra checks include zero effect when the two groups have identical
   profiles under a shared reference, and no change when donor shares already
   equal that reference. These check equations, not biological validity.
5. Independent bounded review of design, saved point scores and bootstrap
   summaries; figure visual QA and report-source correspondence. Preserve all
   earlier outputs. Update project manifest and project MEMORY at closeout.

General perturbation-axis analysis is the next separate supplement.

## Design-review clarification before computation

Replacing donor-specific W by a shared reference removes both between-group
mean-share differences and within-group W-profile covariance contributions.
Observed minus standardized is therefore not a pure composition component.
The four-type support retains substantially less observed RNA and is a different
restricted mixture, not confirmation in an equivalent tissue representation.
Low-cell profiles remain noisy; donor resampling does not estimate within-type
capture or sequencing uncertainty. Report these limits with support coverage.

## Post-run implementation correction

Independent review found the initial implementation omitted the minus sign
in the historical reversal score. Positive-cosine outputs are invalid for the
intended score and archived under positive_orientation_archive. Correct the
two score expressions, preserve all inputs/draws/scenarios, then recompute all
downstream rankings and baselines. This is a disclosed software correction
after initial output inspection, not an unobserved prospective change.
