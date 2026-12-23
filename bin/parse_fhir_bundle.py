#!/usr/bin/env python3
"""Read one TB FHIR Genomics bundle into a compact variants file.

Runs once per sample, so adding a sample to a cohort re-parses only that
sample. Writes:

  <id>.variants.json   positions and alternate alleles of the single-base
                       substitutions, plus lineage, resistance profile and the
                       counts of everything excluded
  <id>.metadata.tsv    the one metadata.tsv row for this sample
"""

import argparse
import csv
import json
import sys

from phylo_common import METADATA_FIELDS, metadata_row, parse_bundle


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", required=True, help="FHIR Bundle JSON file")
    parser.add_argument("--sample-id", help="override the id taken from the filename")
    parser.add_argument("--role", default="query", choices=["query", "anchor"],
                        help="anchor samples are context, not part of the local cohort")
    parser.add_argument("--min-depth", type=float, default=0.0,
                        help="drop variants whose allelic read depth is below this")
    parser.add_argument("--min-af", type=float, default=0.0,
                        help="drop variants whose allele fraction is below this")
    parser.add_argument("--variants-out", help="default: <id>.variants.json")
    parser.add_argument("--metadata-out", help="default: <id>.metadata.tsv")
    args = parser.parse_args(argv)

    parsed = parse_bundle(args.bundle, role=args.role, sample_id=args.sample_id,
                          min_depth=args.min_depth, min_af=args.min_af)
    sample_id = parsed["sample_id"]

    variants_out = args.variants_out or f"{sample_id}.variants.json"
    metadata_out = args.metadata_out or f"{sample_id}.metadata.tsv"

    with open(variants_out, "w", encoding="utf-8") as handle:
        json.dump(parsed, handle, sort_keys=True)
        handle.write("\n")

    row = metadata_row(parsed)
    with open(metadata_out, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=METADATA_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerow(row)

    counts = parsed["counts"]
    print(f"{sample_id}: {counts['snv']} substitutions kept of {counts['observations']} "
          f"variant observations ({row['n_skipped']} not substitutions, "
          f"{row['n_filtered']} filtered), lineage {row['lineage']}", file=sys.stderr)
    if counts["observations"] and not counts["snv"]:
        print(f"WARNING: {sample_id} contributed no substitutions", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
