# Connected downstream execution

This directory connects newly reconstructed and fitted shadow-workspace inputs to the frozen publication summaries, finite-share scenarios, axis projection, blocked-label enumeration, 18 manuscript tables and four figures. No historical result table, saved model, bootstrap array or figure is staged as a new result.

`code_sources.json` identifies the frozen source snapshots by SHA-256. The bootstrap summary, mixture analysis, axis analysis and figure code are byte-identical copies. The R exporter removes its historical `.libPaths(...)` injection and inherits the explicitly configured isolated R library. Historical module Tech-Spec files retain their historical dates and statistical meaning. The current execution scope is the root connected-reproduction Tech-Spec.

The two short derivations in `derive_tables.py` preserve the scientific computations originally embedded in mixture `verify.py` and axis `build_report.py`: reference-weight amplification and catalpol label-score export. Historical invalid-orientation archives, old metadata archives, old verification reports and Chinese report assembly are not dependencies.

## Entry points

```powershell
& $Python -X utf8 outputs/connected_reproduction_v1/downstream/run_downstream.py --root $Shadow --python $Python --rscript $Rscript
& $Python -X utf8 outputs/connected_reproduction_v1/downstream/compare_outputs.py --root $Shadow --reference $Project --output $Comparison
& $Rscript --vanilla outputs/connected_reproduction_v1/downstream/compare_models.R $Shadow $Project $Comparison
```

Set the isolated runtime environment before these calls; the runner inherits it. R child commands use `--vanilla` to bypass personal profiles while inheriting the explicitly set process library variables. The runner does not install packages and never starts the upstream 2,000-draw model fitter. Python needs NumPy and pandas. The R exporter needs jsonlite; figures use base graphics and Cairo support. The R comparator loads edgeR and jsonlite. The original script-specific NumPy thread limits remain unchanged.

`--start-at` and `--stop-after` select a contiguous execution slice: `bootstrap_summary`, `mixture_prepare`, `mixture_run`, `mixture_derived`, `axis_export`, `axis_run`, `axis_derived`, `assemble_tables`, `manuscript_figures`. A completed or existing mixture preparation is not silently overwritten. Resume at the first unfinished step after inspecting its log; rerun only a failed computation's incomplete outputs as appropriate. For example, a successful preparation can resume at `mixture_run`. It does not rerun upstream model fits.

The runner writes fresh artifact indices from the shadow outputs at each completed module. Downstream hash checks therefore validate this execution's own dependencies, not copied historical indices. Every manuscript table is copied only from the newly calculated shadow output named in `table_mapping.csv`. The historical hash column is replaced with the current source hash during assembly.

## Required inputs from the preceding connected run

- `work/publication_bootstrap_v1/drug_effects.csv.gz`: prelocked drug summaries, explicitly a conditioning input.
- `work/publication_bootstrap_v1/bootstrap_inputs.rds`, `count_models.rds`, `draws.rds`: newly prepared model inputs, newly fitted models and regenerated donor-draw identities.
- `outputs/publication_bootstrap_v1/gene_domains.json`, `gene_domain_sizes.csv`, `point_single_scores.csv`, `all_type_point_single_scores.csv`: newly constructed domains and point effects.
- `outputs/publication_bootstrap_v1/bootstrap_single_scores.rds`, `bootstrap_single_scores.csv.gz`, `bootstrap_diagnostics.csv.gz`, `donor_draws.csv.gz`: all newly fitted 2,000 draws and their diagnostics.
- `outputs/public_run_v4/SG_pseudobulk_counts.tsv.gz`, `SG_pseudobulk_samples.csv`; `outputs/public_run_v7/donor_total_counts.tsv.gz`, `donor_total_samples.csv`: newly reconstructed integer counts and author-linked metadata.
- `outputs/public_run_v7/total_fits.rds`, `outputs/public_run_v4/single_cell/Ductal_fits.rds`, `Serous_acini_fits.rds`: newly fitted count models used by the R axis exporter.

All historical source algorithms, table mappings and original comparison references exist locally. The new shadow inputs are supplied by the upstream task; their existence and successful recomputation must be checked at execution. Archived ITCM availability is distinct from live reacquisition or redistribution rights.

## Comparison scope

`compare_outputs.py` requires 42 core scientific CSV files, seven NPZ files, all 18 manuscript tables and the ordered gene domains; it additionally compares any other newly generated scientific CSV in the three module output directories. Numeric tolerance is fixed at absolute `1e-10` plus relative `1e-12`. Ordered columns, row counts, missingness, labels and all NPZ members are compared. Source-hash/path registers, manuscript text and timing are not treated as numerical results. Runtime `seconds` is the only ignored column in otherwise-scientific CSVs.

The new `publication_bootstrap_v1/refit_checks.csv` is a connected-run QA record with no historical counterpart and is explicitly excluded from historical result-table comparison. Its checks remain part of the upstream QA evidence. This exclusion does not remove any of the 42 required scientific outputs or any model/score comparison.

`compare_models.R` checks every one of the 6,454,000 bootstrap doubles, all donor-draw identities, counts/sample metadata/design/all QL fit fields for 15 models, and all 12,000 model-diagnostic rows excluding `seconds`. Historical qlf and voom fits are outside the present manuscript computation and are not required in the new model containers. The same numeric tolerances apply. A mismatch is reported and fails; no automatic tolerance expansion or rank-result replacement occurs.

PNG/PDF generation is executed from the new tables. Visual or pixel-level figure validation is separate from these numeric checks and must be recorded by the coordinating task. Successful source parsing and comparison sentinels establish tool behavior only, not completion of the scientific rerun.

### Verified metadata representation difference

Historical matched-total15 `y$samples` and `fit$samples` retain `group.1`, `lib.size.1`, and `norm.factors.1` inherited from the earlier total16 metadata. New fitting starts from donor metadata and omits these inactive annotations. The comparator verifies their exact donor-matched total16 origin and removes only these three fields from local reference comparison copies. Actual group, library size, TMM factors, design and all fitted quantities remain compared. Independent source inspection and all19171x15 offset checks confirm that fitting uses the active unsuffixed fields. No production input is changed, arbitrary metadata is not ignored, and no numerical tolerance is widened. See the root verification metadata_difference evidence.
