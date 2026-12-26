# Sjogren disease transcriptomic reversal reanalysis

Author-generated code for an applied public-data reanalysis of cross-cohort ranking transferability, donor-conditional uncertainty, fixed-axis diagnostics, and design-compatible sample-label evidence. This code accompanies a manuscript being prepared for PLOS ONE; the manuscript has not been submitted or accepted.

The calculations compare 458 background profiles and three fixed compound examples. They do not identify whole-herb efficacy, a clinical treatment effect, or biological drug synergy. Linear pair scores describe transcriptional direction geometry.

## Contents

- `pipeline/`: frozen analysis functions, complete 2000-draw workflow, and 18 derived comparison fixtures. Fixtures are checked after computation; they do not supply fitted models or scores to production.
- `access/`: strict public-source retrieval and ITCM reconstruction.
- `upstream/`: CEL-to-expression and author-processed H5AD-to-count reconstruction, followed by input assembly.
- `config/`: public sample-selection records, gene/probe identifiers, source digests, and serialization settings.
- `environment/`: exact Windows dependency locks and installation/verification scripts. No dependency binaries or third-party package source are vendored.
- `provenance/`: original package manifest and concise validation scope.

No retained ITCM response payload, drug-effect matrix, raw CEL/H5AD, or patient expression/count input is distributed. The small selection records use public GEO identifiers. The comparison fixtures are project-derived results, not primary treatment observations. Retrieve source datasets directly from their providers; their terms remain separate from this code's license.

## Supported environment

Recorded platform: Windows x86-64, Python 3.12.14, R 4.5.0 and Rtools45. Key dependencies are edgeR 4.8.2, affy 1.88.0, numpy 2.3.5, pandas 3.0.1 and h5py 3.16.0. The hash-locked binary installer targets this platform. Other platforms have not been validated. Install R/Python/Rtools from their official sources first.

PowerShell examples below run from the repository root. Replace only the interpreter paths in the first two lines. Use fresh output directories; existing results are refused.

```powershell
$PythonBase = 'C:/path/to/Python312/python.exe'
$RscriptPath = 'C:/Program Files/R/R-4.5.0/bin/Rscript.exe'
& $PythonBase -I environment/install_environment.py --target-dir runtime --rscript $RscriptPath --python-base $PythonBase --rtools-root C:/rtools45
$AnalysisPython = (Resolve-Path runtime/venv/Scripts/python.exe).Path
$AnalysisRLibrary = (Resolve-Path runtime/Rlib).Path
$env:R_LIBS_USER = $AnalysisRLibrary
$env:R_LIBS_SITE = (Join-Path (Get-Location) 'no-site-library')
$env:R_LIBS = ''

& $AnalysisPython -I access/prepare_sources.py --source-dir raw --work-dir work --download
& $RscriptPath --vanilla upstream/reproduce_arrays.R work/arrays_config.json work/arrays
& $AnalysisPython -I upstream/reconstruct_single_cell.py --h5ad raw/SG_annotated.h5ad --outdir work/single_cell --expected-md5 141226587c886624c330802a9e8c9022 --expected-sha256 e72489f143878cd42a1eb69df1aef54e7978af31b06542320c312194c58aabef
& $AnalysisPython -I access/itcm/fetch_itcm.py --output work/itcm_downloads
& $AnalysisPython -I access/itcm/rebuild_matrix.py --downloads work/itcm_downloads --output work/itcm_matrix
& $AnalysisPython -I upstream/assemble_inputs.py --arrays work/arrays --single-cell work/single_cell --drug-matrix work/itcm_matrix/drug_effects.csv.gz --output-dir pipeline/inputs
& $AnalysisPython -I pipeline/run.py --run-root work/analysis --rscript $RscriptPath --rlib $AnalysisRLibrary --validate-only
& $AnalysisPython -I pipeline/run.py --run-root work/analysis --rscript $RscriptPath --rlib $AnalysisRLibrary
```

The four disease source downloads total approximately 3.45 GB; the 461 ITCM responses add approximately 1.06 GB before local compression. Execution needs additional storage for extracted CEL files, count matrices and bootstrap outputs. The original complete analysis took approximately 40 minutes on an eight-worker Windows workstation; this is not a runtime guarantee.

For existing local raw files, place the four filenames listed in `config/public_sources.json` in a source directory and omit `--download`. Every source digest is still checked. Array selection uses all 49 discovery and 15 external arrays for preprocessing, retaining the original 31/7 primary comparisons. Single-cell aggregation starts from the authors' processed H5AD, not FASTQ.

## Identity and failure handling

The supplied pipeline manifest keeps all nine original input digests and all frozen statistical-code and fixture digests. Public packaging removes only unrelated historical documentation from the execution manifest; the original full manifest is retained in provenance. Input assembly first checks all reconstructed values/bytes and only then writes the complete set. For gzip files, historical header metadata and text flush behavior are replayed after decoded content verification; those timestamps are serialization parameters, not new acquisition dates.

The public upstream adapters do not require private old fitted/expression matrices. Optional single-cell comparison references remain supported as an all-or-none group. Missing comparison references are explicitly recorded as not run; input assembly provides the independent frozen-byte gate. The array adapter retains the fixed probe-map check and source/shape/finite-value checks. A Windows file-path fix supplies CEL basenames and `celfile.path` separately to affy; the RMA parameters are unchanged. Adapter diffs are included.

Stop on missing files, hash drift, failed fits or existing output directories. Preserve failed logs and investigate the cause. Do not edit frozen digests to accept changed provider data. ITCM access uses the provider's public HTTP interface, checks every decoded response, and fails closed on drift; transport confidentiality and future provider availability are not guaranteed.

## Validation and interpretation

The original complete analysis was independently repeated from preprocessed inputs, including 2000 donor resamples and all 20020/35 array label allocations. It passed 686 R comparisons and comparisons of 60 CSV files and 43 NPZ members. Public-package adaptation is validated separately; see `provenance/validation_summary.json` for what actually ran. Installation checks alone do not establish numerical reproduction. This release does not claim a single newly executed raw-download-to-paper command or another full model rerun.

The historical filtering, annotations, fixed drug summaries, post-hoc design and disease-sample limitations remain part of the estimand. High library rank is distinct from disease-label evidence. Author approval of the manuscript, ethics determinations and journal submission are separate from publishing this code.

## Citation and licenses

Use the exact tagged release and commit rather than the moving default branch. The release title is **Sjogren disease transcriptomic reversal reanalysis: reproducible code v1.0.0**. No DOI is asserted until an archival service actually issues one. The GitHub account identifies the repository maintainer, not the manuscript author list.

The [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE) applies to the author-generated materials listed in [LICENSE_SCOPE.md](LICENSE_SCOPE.md). Third-party resources retain their own terms. Dataset citations are in `DATA_SOURCES.md`.
