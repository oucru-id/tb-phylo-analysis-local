# TB FHIR Phylogeny Analysis Pipeline (Local)

A Nextflow pipeline for local *Mycobacterium tuberculosis* phylogenetic analysis from HL7 FHIR
Genomics bundles. It turns the bundles written by
[oucru-id/tb-to-fhir-full](https://github.com/oucru-id/tb-to-fhir-full) into a pairwise SNP
distance matrix, transmission clusters and a Newick tree, and can send the matrix (the pooled
coefficient of the federated model) back to a FHIR server.
[Full documentation](https://federated-tb-docs.readthedocs.io)

## What it produces

| Output | Description |
|---|---|
| `phylo/distance_matrix.tsv` | Pairwise SNP distances, `snp-dists` layout |
| `phylo/matrix.npy` + `.samples` | The same matrix as int32, for the federated pooling step |
| `phylo/snp_clusters.tsv` | Single-linkage clusters at `--snp_threshold` |
| `phylo/snp_distance_pairs.tsv` | One row per pair, flagged against the threshold |
| `phylo/snp_distance_stats.tsv` | Cohort summary: min/median/mean/max, clusters, singletons |
| `phylo/metadata.tsv` | Per sample: role, lineage, resistance profile, variant counts |
| `phylo/snp_positions.tsv` | The variable sites, with reference base and carrier count |
| `tree/phylo_tree.nwk` | Neighbour-joining tree, Newick only |
| `alignment/snp_alignment.fasta` | Variable-site alignment (only with `--publish_alignment`) |
| `fhir/fetched/*.json` | Bundles pulled from a FHIR server |
| `fhir/upload/upload_result.json` | The Binary and DocumentReference created on upload |
| `pipeline_info/` | `software_versions.yml`, execution report, timeline, trace, DAG |

There are no generated images or HTML reports: the transmission network, heatmap, histogram,
violin plot and tree picture were removed in 2.0.0. `snp_clusters.tsv` carries the grouping the
network drew, and `snp_distance_stats.tsv` the numbers the plots showed.

## Requirements

- [Nextflow](https://www.nextflow.io/) 25.04 or newer
- Python 3.10+ with `biopython` and `numpy`, or one of the container/conda profiles

```bash
nextflow run oucru-id/tb-phylo-analysis-local -profile docker
```

With `-profile docker`, `singularity`, `apptainer`, `podman`, `conda` or `mamba` nothing needs to
be installed locally. Without a profile the pipeline uses the Python on `PATH`.

## Input

One FHIR Bundle JSON per sample, named `<sample_id>.genomic.fhir.json` (the current
tb-to-fhir-full output) or `<sample_id>.merged.fhir.json` (the earlier generation). The parser
reads both.

- `--fhir_dir` (default `data/JSON`) — the local cohort
- `--anchor_dir` (default `data/anchor`) — context samples, marked `role=anchor` in
  `metadata.tsv` and available as the tree outgroup
- `--input samplesheet.csv` — explicit list, columns `sample,bundle,role`
- `--use_fhir_server true --fhir_server_url <url>` — fetch from a server instead

From each bundle the pipeline takes the single-base substitutions (gHGVS component LOINC
`81290-9`, position from `81254-5`), the lineage (Observation LOINC `614-8`, human `lineage4.8`
or animal `La1`/`La2`/`La3` for *M. bovis*, *M. caprae* and *M. orygis*) and the resistance
profile (`DiagnosticReport.conclusionCode`). Insertions, deletions, duplications and multi-base
alleles never enter the phylogeny; they are counted per sample as `n_skipped`.

### Example

```bash
# local cohort, results in results/
nextflow run . --fhir_dir data/JSON --anchor_dir data/anchor

# tighter cluster definition, keep the alignment, drop low-confidence calls
nextflow run . --snp_threshold 5 --publish_alignment true \
    --min_variant_depth 10 --min_variant_af 0.9

# fetch from a FHIR server and send the matrix back
nextflow secrets set TBFHIR_CLIENT_ID '<client-id>'
nextflow secrets set TBFHIR_CLIENT_SECRET '<client-secret>'
nextflow run . --use_fhir_server true --upload_results true \
    --fhir_server_url https://<host>/fhir --fhir_auth_url https://<host>/realms/<realm>
```

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | – | Samplesheet CSV (`sample,bundle,role`); overrides `--fhir_dir` |
| `--fhir_dir` | `data/JSON` | Directory of cohort bundles |
| `--anchor_dir` | `data/anchor` | Directory of anchor bundles |
| `--outdir` | `results` | Output directory (was `--results_dir` before 2.0.0) |
| `--reference` | `data/H37Rv.fasta` | Reference genome FASTA |
| `--snp_threshold` | `12` | Cluster threshold ([Walker *et al.*](https://doi.org/10.1016/S1473-3099(12)70277-3)) |
| `--min_variant_depth` | `0` | Drop variants below this allelic read depth (0 = keep all) |
| `--min_variant_af` | `0` | Drop variants below this allele fraction (0 = keep all) |
| `--outgroup` | `auto` | `auto` (lineage 5/6/7, then La1/La2/La3, else H37Rv), a sample id, or `none` |
| `--publish_alignment` | `false` | Also write `snp_alignment.fasta` |
| `--spot_check_pairs` | `2000` | Pairs re-derived by direct comparison to prove the fast path |
| `--write_pairs` | `auto` | Per-pair table: `auto` (skip past `--max_pairs`), `always`, `never` |
| `--use_fhir_server` | `false` | Fetch bundles from a FHIR server |
| `--fhir_server_url` | – | FHIR base URL, for fetching and uploading |
| `--fhir_auth_url` | – | OIDC realm URL used to exchange the client credentials |
| `--fhir_auth` | `secrets` | `secrets` or `token_file` |
| `--access_token_file` | `data/access_token.json` | Token file, when `--fhir_auth token_file` |
| `--fetch_since` | – | Only fetch records updated after `YYYY-MM-DD` |
| `--upload_results` | `false` | Upload the matrix as a Binary plus DocumentReference |
| `--max_cpus` / `--max_memory` / `--max_time` | `8` / `16 GB` / `24h` | Per-task ceilings |

## Credentials

Preferred: Nextflow secrets, the same pair tb-to-fhir-full uses, so one set serves both pipelines.

```bash
nextflow secrets set TBFHIR_CLIENT_ID '<client-id>'
nextflow secrets set TBFHIR_CLIENT_SECRET '<client-secret>'
```

Fallback for offline or manual runs:

```bash
python3 tools/satusehat/get_access_token.py --sso data/input_sso.json   # writes data/access_token.json
nextflow run . --fhir_auth token_file --use_fhir_server true --fhir_server_url <url>
```

`data/access_token.json` and `data/input_sso.json` are git-ignored; so are the bundles under
`data/JSON` and `data/anchor`.

## Structure

```
main.nf                      entry point: parameter validation, then PHYLO
workflows/phylo.nf           orchestrator and version collection
subworkflows/local/          bundles (input), snp_matrix, upload, utils_params
modules/local/               one process per file, each with conda, container, versions and a stub
bin/                         the Python the processes call, on PATH inside tasks
conf/                        base (resources), modules (publishing), test, test_stub
assets/                      samplesheet schema
templates/                   fetch and upload shell templates
tools/satusehat/             operator token helper
tests/                       pytest suite and synthetic fixtures
```

## Development

```bash
pytest -q                                      # Python logic, no Nextflow needed
nextflow run . -profile test_stub -stub-run    # wiring only
nextflow run . -profile test                   # end-to-end on the synthetic cohort
python3 tests/fixtures/make_fixtures.py        # regenerate the fixtures
```

`tests/data/expected_distance_matrix.tsv` is computed by direct character comparison in the
fixture generator, independent of the matrix code, and the end-to-end test compares against it.

## Scale

Distances are counted with set algebra over each sample's variant set
(`|X_i| + |X_j| - |P_i ∩ P_j| - |X_i ∩ X_j|`) using blocked float32 GEMMs, and the tree is built
by a numpy port of Biopython's neighbour joining that keeps its exact operation order and
tie-breaking. Both are needed beyond a few hundred samples, where the per-site loops and
Biopython's pure-Python NJ stop being usable; `--spot_check_pairs` re-derives random pairs the
slow way on every run, and `tests/test_tree.py` pins the tree against Biopython.

## Support

[GitHub Issues](https://github.com/oucru-id/tb-phylo-analysis-local/issues)
