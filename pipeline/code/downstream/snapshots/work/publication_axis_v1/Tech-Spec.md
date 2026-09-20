# Fixed library-axis and blocked-label supplement

Date: 2026-09-20. Post-hoc public-data diagnostic; no wet experiments.

## Locked scope before computation
Reuse the seven views, three gene domains, 458 background profiles, two candidates (100,316), PA anchor137 and 2000 saved bootstrap draws from publication_bootstrap_v1. No refitting count models, changing filters or optimizing axes. Build one unit centroid axis from the 458 background unit signed-absolute-rank directions per domain; exclude all three named profiles. This is a within-library diagnostic, not an out-of-sample benchmark or a biologically annotated axis.

S=-d.p; m=mean(background p); g=m/||m||; q=-d.g; b=p.g; A=q*b; R=S-A; Sres=R/(sqrt(1-q*q)*sqrt(1-b*b)). Original equal-weight pair direction is formed before projection, always using the single-profile library axis. Save all norms and unscaled remainders. Use 1e-10 zero/tie/norm threshold; reject cosine excursions above 1+1e-10, clip only smaller roundoff. If any required residual norm fails, mark that residual diagnostic unavailable; never silently drop labels to retain an exact-enumeration claim. Bootstrap intervals are conditional percentile intervals, not simultaneous or calibrated nominal coverage.

Enumerate within-batch group labels in arrays only: bulk C(8,4)*C(13,3)=20020 (all-case batch fixed), external C(7,3)=35. Preserve sample order, batch counts and identity allocation. Use FWL batch-centered group coefficients; denominators must be 56/13 and12/7. No SC label permutation because original batch metadata is not verified. Exchangeability within batch is an assumption for these observational cohorts.

For two candidates, two arrays, single/pair and full/residual, report upper-tail score and background-percentile diagnostics: 32 prespecified quantities, one BH family32. Exhaustive tail=count(value>=observed-1e-10)/N including identity, no plus-one. Undefined tests retain missing results and count toward BH family32 (p=1 internally, never reported as observed p=1). Save assignments and full precision arrays. Percentile=(number background lower beyond tolerance+half ties)/458. Profiles sort numerically; top46 exact ties use that stable order. No claim of disease specificity, drug efficacy or herb synergy.

## Acceptance
Check hashes of prior two artifact indices; source hash manifest; direct point-vector reconstruction against saved scores; original pair geometry; axis decomposition and residual direct-dot checks; identity label recovery; allocation counts/uniqueness/group counts/FWL denominator; all tails include identity; independent bounded numeric review; all report tables from output files; render and inspect every DOCX page. Record actual limitations and code corrections. Complete with report, publication claim/figure map and reproducible scripts; no submission or canonical manuscript designation.
