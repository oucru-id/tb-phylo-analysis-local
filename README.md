# TB FHIR Phylogeny Analysis Pipeline (Local)

A Nextflow pipeline for local *Mycobacterium tuberculosis* phylogenetic analysis from HL7 FHIR
Genomics bundles. It turns the bundles written by
[oucru-id/tb-to-fhir-full](https://github.com/oucru-id/tb-to-fhir-full) into a pairwise SNP
distance matrix, transmission clusters and a Newick tree, and can send the matrix (the pooled
coefficient of the federated model).
[Full documentation](https://federated-tb-docs.readthedocs.io)

## Requirements

- [Nextflow](https://www.nextflow.io/) 25.04 or newer
- Python 3.10+ with `biopython` and `numpy`, or one of the container/conda profiles

```bash
nextflow run oucru-id/tb-phylo-analysis-local -profile docker
```

With `-profile docker`, `singularity`, `apptainer`, `podman`, `conda` or `mamba` nothing needs to
be installed locally. Without a profile the pipeline uses the Python on `PATH`.

## Input

One FHIR Bundle JSON per sample, named `<sample_id>.genomic.fhir.json`.
- `--fhir_dir` (default `data/JSON`) — the local cohort
- `--anchor_dir` (default `data/anchor`) — context samples, marked `role=anchor` in
  `metadata.tsv` and available as the tree outgroup
- `--input samplesheet.csv` — explicit list, columns `sample,bundle,role`
- `--use_fhir_server true --fhir_server_url <url>` — fetch from a server instead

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

## Support

[GitHub Issues](https://github.com/oucru-id/tb-phylo-analysis-local/issues)
