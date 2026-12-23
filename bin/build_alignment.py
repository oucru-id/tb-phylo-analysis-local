#!/usr/bin/env python3
"""Optional SNP alignment over the cohort's variable positions.

Only the variable sites, not whole genomes: the earlier pipeline wrote a
4.4 Mb consensus per sample into its work directory and then discarded it. Rows
follow the same order and the same absence-is-reference convention as the
distance matrix, so the alignment reproduces it site by site.
"""

import argparse
import json
import sys

from phylo_common import REFERENCE_ID, read_reference

ROLE_ORDER = {"reference": 0, "anchor": 1, "query": 2}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", nargs="+", required=True,
                        help="<id>.variants.json files from parse_fhir_bundle.py")
    parser.add_argument("--reference", required=True, help="reference genome FASTA")
    parser.add_argument("--out", default="snp_alignment.fasta")
    parser.add_argument("--wrap", type=int, default=60, help="line width, 0 for one line")
    args = parser.parse_args(argv)

    reference, _name = read_reference(args.reference)
    records = []
    for path in args.variants:
        with open(path, "r", encoding="utf-8") as handle:
            records.append(json.load(handle))
    records.sort(key=lambda r: (ROLE_ORDER.get(r["role"], 9), r["sample_id"]))
    records.insert(0, {"sample_id": REFERENCE_ID, "role": "reference", "variants": {}})

    positions = sorted({int(key) for record in records for key in record["variants"]})
    size = len(records) * max(len(positions), 1)
    if size > 2_000_000_000:
        print(f"WARNING: alignment is {len(records)} x {len(positions)} = {size} bytes; "
              "consider running without --publish_alignment", file=sys.stderr)

    with open(args.out, "w", encoding="utf-8") as handle:
        for record in records:
            variants = {int(k): v for k, v in record["variants"].items()}
            bases = []
            for position in positions:
                if position > len(reference):
                    bases.append("N")
                else:
                    bases.append(variants.get(position, reference[position - 1])[0])
            sequence = "".join(bases)
            handle.write(f">{record['sample_id']}\n")
            if args.wrap > 0:
                for start in range(0, len(sequence), args.wrap):
                    handle.write(sequence[start:start + args.wrap] + "\n")
            else:
                handle.write(sequence + "\n")
    print(f"wrote {args.out}: {len(records)} sequences x {len(positions)} sites",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
