#!/usr/bin/env python3
"""Pairwise SNP distances over per-sample variant sets.

Distances are counted exactly as the character comparison would, under the
pipeline's absence-is-reference convention, but without ever materialising an
n x L alignment:

    d(i, j) = |X_i| + |X_j| - |P_i & P_j| - |X_i & X_j|

where P is a sample's set of non-reference positions and X its set of
(position, base) pairs. The two intersections are counted with blocked float32
GEMMs, which stay exact because a block's counts never reach 2^24. At one
substitution per position this is the same number the n x L loop produces, and
--spot-check re-derives a random sample of pairs the slow way to prove it.

This is the engine from the cohort-scale work in tbphylo/fhir_phylo_fast_v2.py
(n ~ 6,600), where the pure-Python pair loop is not usable.

Writes distance_matrix.tsv (snp-dists layout), matrix.npy + matrix.npy.samples
for the federated pooling step, metadata.tsv and snp_positions.tsv.
"""

import argparse
import csv
import json
import sys
import time

import numpy as np

from phylo_common import (METADATA_FIELDS, REFERENCE_ID, metadata_row, read_reference,
                          reference_row)

ROLE_ORDER = {"reference": 0, "anchor": 1, "query": 2}


def log(message):
    print(f"[{time.strftime('%H:%M:%S')}] {message}", file=sys.stderr, flush=True)


def load_variant_files(paths):
    """Read the per-sample files and order them reference, anchors, queries."""
    parsed = []
    for path in paths:
        with open(path, "r", encoding="utf-8") as handle:
            parsed.append(json.load(handle))
    duplicates = {}
    for record in parsed:
        duplicates.setdefault(record["sample_id"], []).append(record["source_file"])
    clashes = {k: v for k, v in duplicates.items() if len(v) > 1}
    if clashes:
        raise SystemExit("ERROR: sample id used more than once: " + "; ".join(
            f"{k} ({', '.join(v)})" for k, v in sorted(clashes.items())))
    parsed.sort(key=lambda r: (ROLE_ORDER.get(r["role"], 9), r["sample_id"]))
    return parsed


def build_sets(records, reference, samples):
    """Per-sample position and (position, base) column indices."""
    length = len(reference)
    position_column, allele_column = {}, {}
    p_rows, p_cols, x_rows, x_cols = [], [], [], []
    counts = np.zeros(len(samples), dtype=np.int64)
    beyond_reference = 0

    for row, record in enumerate(records):
        for key, alt in record["variants"].items():
            position = int(key)
            if position > length:
                # every sample is 'N' at such a column, so it is never a difference
                beyond_reference += 1
                continue
            if position < 1:
                raise SystemExit(f"ERROR: {record['sample_id']}: position {position} < 1")
            base = alt[0]
            reference_base = reference[position - 1]
            if base == "N" or reference_base == "N":
                raise SystemExit(
                    f"ERROR: {record['sample_id']}:{position} has an N base; "
                    "the exact set-algebra path does not cover missing data")
            if base == reference_base:
                continue
            p_rows.append(row)
            p_cols.append(position_column.setdefault(position, len(position_column)))
            x_rows.append(row)
            x_cols.append(allele_column.setdefault((position, base), len(allele_column)))
            counts[row] += 1
    if beyond_reference:
        log(f"warning: {beyond_reference} variant positions fall past the end of the "
            f"reference ({length} bp) and were ignored")
    return position_column, allele_column, p_rows, p_cols, x_rows, x_cols, counts


def _gram(rows, cols, n_columns, n_samples, block):
    """G[i, j] = number of columns shared by samples i and j (i != j)."""
    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    gram = np.zeros((n_samples, n_samples), dtype=np.float64)
    if rows.size == 0:
        return gram, 0
    # a column seen in only one sample cannot contribute to an intersection
    per_column = np.bincount(cols, minlength=n_columns)
    keep = per_column[cols] >= 2
    rows, cols = rows[keep], cols[keep]
    shared = np.flatnonzero(per_column >= 2)
    remap = np.full(n_columns, -1, dtype=np.int64)
    remap[shared] = np.arange(len(shared))
    cols = remap[cols]
    order = np.argsort(cols, kind="stable")
    rows, cols = rows[order], cols[order]
    width = len(shared)
    starts = np.searchsorted(cols, np.arange(0, width + block, block))
    for index, start in enumerate(range(0, width, block)):
        low, high = starts[index], starts[index + 1]
        chunk = np.zeros((n_samples, min(block, width - start)), dtype=np.float32)
        chunk[rows[low:high], cols[low:high] - start] = 1.0
        gram += (chunk @ chunk.T).astype(np.float64)
    return gram, width


def snp_distances(records, reference, samples, block=16384):
    position_column, allele_column, p_rows, p_cols, x_rows, x_cols, counts = build_sets(
        records, reference, samples)
    n = len(samples)
    gram_positions, shared_positions = _gram(p_rows, p_cols, len(position_column), n, block)
    gram_alleles, shared_alleles = _gram(x_rows, x_cols, len(allele_column), n, block)

    distances = counts[:, None] + counts[None, :] - gram_positions - gram_alleles
    # singleton columns were dropped, which is exact off the diagonal only
    np.fill_diagonal(distances, 0.0)
    integral = np.rint(distances).astype(np.int64)
    if not np.array_equal(integral, distances):
        raise SystemExit("ERROR: non-integer distance, the GEMM was not exact")
    if integral.min() < 0 or not np.array_equal(integral, integral.T):
        raise SystemExit("ERROR: distance matrix is negative or asymmetric")
    log(f"distances: n={n} variable_positions={len(position_column)} "
        f"shared_positions={shared_positions} shared_alleles={shared_alleles}")
    return integral.astype(np.int32), position_column, allele_column


def spot_check(records, reference, samples, matrix, pairs, seed=7):
    """Recompute random pairs with the plain character comparison."""
    if pairs <= 0 or len(samples) < 2:
        return
    rng = np.random.default_rng(seed)
    length = len(reference)
    variants = [{int(k): v for k, v in record["variants"].items()} for record in records]
    for _ in range(pairs):
        i, j = (int(x) for x in rng.choice(len(samples), 2, replace=False))
        left, right = variants[i], variants[j]
        distance = 0
        for position in set(left) | set(right):
            if position > length:
                continue
            a = left.get(position, reference[position - 1])[0]
            b = right.get(position, reference[position - 1])[0]
            if a != "N" and b != "N" and a != b:
                distance += 1
        if distance != matrix[i, j]:
            raise SystemExit(f"ERROR: {samples[i]} vs {samples[j]}: character comparison "
                             f"gives {distance}, matrix has {matrix[i, j]}")
    log(f"spot check: {pairs} random pairs match the character comparison")


def write_matrix(path, samples, matrix):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("snp-dists\t" + "\t".join(samples) + "\n")
        for index, sample in enumerate(samples):
            handle.write(sample + "\t" + "\t".join(map(str, matrix[index].tolist())) + "\n")


def write_metadata(path, records):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=METADATA_FIELDS, delimiter="\t")
        writer.writeheader()
        for record in records:
            writer.writerow(reference_row() if record["sample_id"] == REFERENCE_ID
                            else metadata_row(record))


def write_positions(path, records, reference, position_column, allele_column):
    """One row per variable position: reference base, alternates, carrier count."""
    alternates, carriers = {}, {}
    for record in records:
        for key, alt in record["variants"].items():
            position = int(key)
            if position > len(reference) or alt[0] == reference[position - 1]:
                continue
            alternates.setdefault(position, set()).add(alt[0])
            carriers[position] = carriers.get(position, 0) + 1
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["position", "reference_base", "alt_alleles", "n_samples_with_alt"])
        for position in sorted(position_column):
            writer.writerow([position, reference[position - 1],
                             ",".join(sorted(alternates.get(position, ()))),
                             carriers.get(position, 0)])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--variants", nargs="+", required=True,
                        help="<id>.variants.json files from parse_fhir_bundle.py")
    parser.add_argument("--reference", required=True, help="reference genome FASTA")
    parser.add_argument("--spot-check", type=int, default=2000,
                        help="random pairs to re-derive the slow way (0 disables)")
    parser.add_argument("--block", type=int, default=16384, help="GEMM column block size")
    parser.add_argument("--matrix-out", default="distance_matrix.tsv")
    parser.add_argument("--metadata-out", default="metadata.tsv")
    parser.add_argument("--positions-out", default="snp_positions.tsv")
    parser.add_argument("--npy-out", default="matrix.npy",
                        help="int32 matrix for the federated pooling step ('' disables)")
    args = parser.parse_args(argv)

    reference, reference_name = read_reference(args.reference)
    log(f"reference {reference_name}: {len(reference)} bp")

    records = load_variant_files(args.variants)
    # H37Rv itself is a sample with no variants: every distance to it is that
    # sample's substitution count
    records.insert(0, {"sample_id": REFERENCE_ID, "role": "reference", "variants": {},
                       "source_file": "NA", "counts": {}})
    samples = [record["sample_id"] for record in records]
    roles = {}
    for record in records:
        roles[record["role"]] = roles.get(record["role"], 0) + 1
    log(f"samples: {len(samples)} ({', '.join(f'{k}: {v}' for k, v in sorted(roles.items()))})")

    matrix, position_column, allele_column = snp_distances(records, reference, samples,
                                                           block=args.block)
    spot_check(records, reference, samples, matrix,
               min(args.spot_check, len(samples) * (len(samples) - 1) // 2))

    write_matrix(args.matrix_out, samples, matrix)
    write_metadata(args.metadata_out, records)
    write_positions(args.positions_out, records, reference, position_column, allele_column)
    if args.npy_out:
        np.save(args.npy_out, matrix, allow_pickle=False)
        with open(args.npy_out + ".samples", "w", encoding="utf-8") as handle:
            handle.write("\n".join(samples))
    upper = matrix[np.triu_indices(len(samples), 1)] if len(samples) > 1 else np.array([0])
    log(f"wrote {args.matrix_out}: min={int(upper.min())} median={int(np.median(upper))} "
        f"max={int(upper.max())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
