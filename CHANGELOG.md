# Changelog

## 2.0.0

- Visual outputs are gone.
- The whole-genome consensus FASTA is gone. It was written into the work directory and never
  declared as an output.
- Outputs moved: `phylo/` keeps the matrix and tables, the tree is in `tree/`, fetched bundles and
  upload results in `fhir/`, and reports in `pipeline_info/` rather than `runningstat/`.
