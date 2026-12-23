# Changelog

## 2.0.0

Restructured to match [oucru-id/tb-to-fhir-full](https://github.com/oucru-id/tb-to-fhir-full), so
the two pipelines read the same way, and realigned with the bundles that pipeline writes today.

### Breaking

- `--results_dir` is now `--outdir`. The old name is refused with a message.
- Sample ids no longer keep the `.genomic` suffix: `ERR3287338.genomic.fhir.json` is sample
  `ERR3287338`, not `ERR3287338.genomic`. Matrix labels, tree tips and metadata all change
  accordingly.
- `metadata.tsv` columns are now `sample_id, role, lineage, lineage_main, resistance_profile,
  n_variants, n_snv, n_skipped, n_filtered, bundle_type, source_file`. The old `patient_id`,
  `latitude` and `longitude` columns were always `NA` for current bundles, which carry no Patient
  resource, and only fed the transmission-network tooltips. Anchors are marked by `role=anchor`
  instead of `patient_id=Reference`.
- Visual outputs are gone: `transmission_network.html`, `stats_histogram.png`,
  `stats_heatmap.png`, `stats_violin.png` and `phylo_tree_rectangular.png`. Trees are Newick only,
  distances are tables only. `snp_clusters.tsv` carries the grouping the network drew and
  `snp_distance_stats.tsv` the numbers the plots showed. This also drops the pandas, networkx,
  pyvis, matplotlib and seaborn dependencies.
- The whole-genome consensus FASTA is gone. It was written into the work directory and never
  declared as an output, so it was always discarded; `--publish_alignment` writes a variable-site
  alignment instead.
- Outputs moved: `phylo/` keeps the matrix and tables, the tree is in `tree/`, fetched bundles and
  upload results in `fhir/`, and reports in `pipeline_info/` rather than `runningstat/`.
- `scripts/` is now `bin/` (on `PATH` inside tasks); the token helper moved to
  `tools/satusehat/get_access_token.py`.

### Added

- `nextflow_schema.json` with typed parameter validation, so `--snp_threshold twelve` fails before
  any task starts.
- Container and conda profiles (`docker`, `podman`, `singularity`, `apptainer`, `conda`, `mamba`)
  and per-process `conda`/`container` directives.
- `-stub-run` support on every process, plus `test` and `test_stub` profiles over a synthetic
  cohort.
- A pytest suite, including a check that the neighbour-joining port reproduces Biopython exactly.
- Per-process `versions.yml`, collected into `pipeline_info/software_versions.yml`.
- `--min_variant_depth` and `--min_variant_af`, applied where the bundle reports depth (LOINC
  82121-5) and allele fraction (81258-6). Both default to 0, so results match earlier versions.
- `--outgroup`, defaulting to `auto`: a lineage 5, 6 or 7 sample if the cohort has one, then an
  animal lineage (`La1` *M. bovis*, `La2` *M. caprae*, `La3` *M. orygis*), else the H37Rv
  reference, which sits inside lineage 4. Previously only a lineage 5 sample was considered, by
  matching report text.
- `--publish_alignment`, `--spot_check_pairs`, `--write_pairs`, `--max_pairs`, `--anchor_dir`,
  `--input` (samplesheet), `--fhir_auth`, `--max_cpus`, `--max_memory`, `--max_time`.
- `matrix.npy` and `matrix.npy.samples`, which the federated pooling step reads.
- `snp_positions.tsv`, listing the variable sites behind the matrix.
- Nextflow secrets (`TBFHIR_CLIENT_ID`, `TBFHIR_CLIENT_SECRET`) for the FHIR server steps, with
  the token file kept as a fallback.
- `.gitignore` for the bundles, fetched data and credential files that sit in a working checkout.

### Changed

- One process per sample for parsing, so adding a sample re-parses only that sample.
- Lineage now comes from Observation LOINC `614-8` rather than a regular expression over the
  DiagnosticReport text, and the resistance profile from `conclusionCode`. Animal lineages
  (`La1.7.1`, `La2`, `La3`) are read as lineages instead of being reported as `NA`; in a
  50-sample cohort on the analysis VM that was 3 samples.
- Non-substitution calls are classified and counted (`n_skipped`) instead of being dropped
  silently. Deletions written VCF-style by the earlier pipeline (`g.24698GCCGCG...>G`) used to be
  read as a substitution of the first base; they are now excluded like any other indel.
- Distances are computed with set algebra and blocked GEMMs, and the tree with a numpy port of
  Biopython's neighbour joining, which is what makes cohorts of thousands of samples feasible.
  Both reproduce the earlier numbers; `--spot_check_pairs` checks the first on every run.
- Dropped `errorStrategy = 'terminate'` and the fixed 6 CPU / 14 GB request for every process in
  favour of per-label resources with `resourceLimits`.
