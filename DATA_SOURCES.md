# Data sources and reuse boundaries

- [GSE40611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40611): discovery parotid microarrays. [Original study](https://doi.org/10.1186/ar4081).
- [GSE23117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23117): external salivary-gland microarrays. [Original study](https://doi.org/10.1002/art.30465). The source ambiguity for GSM569477 is retained in the fixed selection record.
- [Zenodo 10884425](https://doi.org/10.5281/zenodo.10884425): author-processed SG_annotated.h5ad; the record states CC BY 4.0. [Xiang et al.](https://doi.org/10.1016/j.isci.2023.107943). This code does not reconstruct raw sequencing reads.
- [ITCM](http://itcm.biotcm.net/): 458 background effect summaries and fixed profiles 100, 316 and 137. [Original study](https://doi.org/10.1093/bib/bbad027). All 461 study responses were reacquired and matched the frozen digests on 21 September 2026. This is the selected study set, not the whole database. No payload-specific redistribution license has been verified; no response or expression matrix is distributed here.

Source URLs and SHA-256 digests are explicit in `config/public_sources.json` and `access/itcm/profiles.csv`. The GPL570 annotation is hash-frozen; any changed provider snapshot must fail verification. Public accessibility is separate from permission to redistribute a provider's data.

Third-party Python/R dependencies are downloaded from the locked official package sources and retain their own licenses. Their source code and binaries are not bundled. Comparison CSVs in `pipeline/validation_reference` are derived project outputs retained for result verification, not author-supplied raw expression inputs.
