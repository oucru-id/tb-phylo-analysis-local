#!/usr/bin/env python3
"""Neighbour-joining tree from the SNP distance matrix, written as Newick.

nj_exact() is a numpy port of Bio.Phylo.TreeConstruction.DistanceTreeConstructor
.nj: Biopython's own implementation is a pure-Python O(n^3) loop over a
DistanceMatrix (about 1e11 lookups at n = 6,600, i.e. days), while this keeps
Biopython's exact operation order -- sequential row sums, (d - nd_i) - nd_j,
((a + b) - c) / 2 -- and its exact tie-breaking, so it chooses the same joins
and branch lengths rather than merely an equivalent tree. tests/test_tree.py
asserts that equivalence against Biopython on small matrices.

Ported from the cohort-scale work in tbphylo/fhir_phylo_fast_v2.py.
"""

import argparse
import csv
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from Bio import Phylo
from Bio.Phylo import BaseTree

from phylo_common import REFERENCE_ID

# M. africanum (5, 6) and lineage 7 are basal to lineages 1-4, so they make the
# best available outgroup, followed by the animal lineages (La1 M. bovis, La2
# M. caprae, La3 M. orygis). The reference genome, which sits inside lineage 4,
# is only the fallback.
OUTGROUP_PREFERENCE = ("5", "6", "7", "La1", "La2", "La3")


def log(message):
    print(f"[{time.strftime('%H:%M:%S')}] {message}", file=sys.stderr, flush=True)


def read_matrix(path):
    with open(path, "r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        rows = [line.rstrip("\n").split("\t")[1:] for line in handle if line.strip()]
    matrix = np.array([[int(value) for value in row] for row in rows], dtype=np.int64)
    return header, matrix


def read_metadata(path):
    if not path:
        return {}
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def nj_exact(distances, names, threads=1):
    """Neighbour joining, matching Biopython join-for-join."""
    n = len(names)
    clades = {index: BaseTree.Clade(None, name) for index, name in enumerate(names)}
    matrix = np.array(distances, dtype=np.float64)   # Biopython stores float(d)
    slot = np.arange(n)                              # array row -> original slot
    active = np.ones(n, dtype=bool)
    pool = ThreadPoolExecutor(max_workers=threads) if threads > 1 else None

    def alloc(size):
        # additive mask: +0.0 on the strict lower triangle (x + 0.0 == x), +inf elsewhere
        mask = np.where(np.tril(np.ones((size, size), dtype=bool), -1), 0.0, np.inf)
        return np.empty((size, size)), np.empty((size, size)), mask

    def spans_for(size):
        count = max(1, min(threads * 4, size // 64))
        bounds = np.unique(np.linspace(0, size, count + 1).astype(np.int64))
        return list(zip(bounds[:-1].tolist(), bounds[1:].tolist()))

    def run(function, spans):
        return [function(span) for span in spans] if pool is None else list(pool.map(function, spans))

    buffer, q_matrix, mask = alloc(n)
    spans = spans_for(n)
    inner_count = 0
    inner_clade = None
    remaining = n
    started = time.time()

    while remaining > 2:
        size = matrix.shape[0]
        if remaining < 0.9 * size and size - remaining >= 16:   # compact, keeping row order
            index = np.flatnonzero(active)
            matrix = matrix[np.ix_(index, index)]
            slot = slot[index]
            active = np.ones(len(index), dtype=bool)
            size = len(index)
            buffer, q_matrix, mask = alloc(size)
            spans = spans_for(size)

        # node_dist: a sequential left-to-right sum, as Biopython's += loop does
        # (inactive rows and columns are exactly 0.0, and x + 0.0 == x)
        def row_sums(span, matrix=matrix, buffer=buffer):
            low, high = span
            np.cumsum(matrix[low:high], axis=1, out=buffer[low:high])
        run(row_sums, spans)
        node_dist = buffer[:, -1] / (remaining - 2)

        def best_in(span, matrix=matrix, q_matrix=q_matrix, mask=mask,
                    node_dist=node_dist, size=size):
            low, high = span
            block = q_matrix[low:high]
            np.subtract(matrix[low:high], node_dist[low:high, None], out=block)
            np.subtract(block, node_dist[None, :], out=block)
            np.add(block, mask[low:high], out=block)
            flat = int(np.argmin(block))
            return (block.flat[flat], low * size + flat)

        value, flat_index = min(run(best_in, spans))        # first minimum, C order
        row_i, row_j = divmod(int(flat_index), size)        # row_i > row_j
        first_two = np.flatnonzero(active)[:2]
        if row_i == first_two[1] and row_j == first_two[0]:
            # Biopython starts at min_i=0, min_j=1 and only replaces on a strict '<'
            row_i, row_j = row_j, row_i

        left, right = clades[slot[row_i]], clades[slot[row_j]]
        inner_count += 1
        inner_clade = BaseTree.Clade(None, "Inner" + str(inner_count))
        inner_clade.clades.append(left)
        inner_clade.clades.append(right)
        pair_distance = matrix[row_i, row_j]
        left.branch_length = (pair_distance + node_dist[row_i] - node_dist[row_j]) / 2.0
        right.branch_length = pair_distance - left.branch_length
        clades[slot[row_j]] = inner_clade
        del clades[slot[row_i]]

        merged = (matrix[row_i, :] + matrix[row_j, :] - pair_distance) / 2.0
        keep = active.copy()
        keep[row_i] = keep[row_j] = False
        matrix[row_j, keep] = merged[keep]
        matrix[keep, row_j] = merged[keep]
        matrix[row_i, :] = 0.0
        matrix[:, row_i] = 0.0
        mask[row_i, :] = np.inf
        mask[:, row_i] = np.inf
        active[row_i] = False
        remaining -= 1
        if inner_count % 1000 == 0:
            log(f"nj: {inner_count} joins, {remaining} left, {time.time() - started:.0f}s")

    rows = np.flatnonzero(active)
    first, second = rows[0], rows[1]
    clade_a, clade_b = clades[slot[first]], clades[slot[second]]
    if clade_a is inner_clade:
        clade_a.branch_length = 0
        clade_b.branch_length = matrix[second, first]
        clade_a.clades.append(clade_b)
        root = clade_a
    else:
        clade_a.branch_length = matrix[second, first]
        clade_b.branch_length = 0
        clade_b.clades.append(clade_a)
        root = clade_b
    log(f"nj: {inner_count} joins in {time.time() - started:.0f}s")
    if pool is not None:
        pool.shutdown()
    return BaseTree.Tree(root, rooted=False)


def small_tree(names, matrix):
    """Trees of fewer than three tips, which neighbour joining does not cover."""
    if not names:
        return None
    if len(names) == 1:
        return BaseTree.Tree(BaseTree.Clade(0.0, names[0]), rooted=False)
    clades = [BaseTree.Clade(float(matrix[1, 0]) / 2.0, name) for name in names]
    root = BaseTree.Clade(None, None)
    root.clades.extend(clades)
    return BaseTree.Tree(root, rooted=False)


def choose_outgroup(tree, names, metadata, requested):
    """Resolve --outgroup to a terminal clade, or None to leave the tree unrooted."""
    if requested == "none":
        return None
    terminals = {clade.name: clade for clade in tree.get_terminals()}
    if requested and requested != "auto":
        if requested not in terminals:
            raise SystemExit(f"ERROR: --outgroup {requested!r} is not a sample in the matrix; "
                             f"choose one of {len(terminals)} tips or 'auto'")
        return terminals[requested]
    for wanted in OUTGROUP_PREFERENCE:
        for name in names:
            row = metadata.get(name, {})
            main = row.get("lineage_main") or ""
            if main == wanted:
                log(f"outgroup: {name} (lineage {row.get('lineage', main)})")
                return terminals.get(name)
    if REFERENCE_ID in terminals:
        log(f"outgroup: {REFERENCE_ID} (reference genome; no lineage "
            f"{'/'.join(OUTGROUP_PREFERENCE)} sample in the cohort)")
        return terminals[REFERENCE_ID]
    return None


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix", required=True, help="distance_matrix.tsv")
    parser.add_argument("--npy", help="matrix.npy, read instead of the TSV values")
    parser.add_argument("--metadata", help="metadata.tsv, for lineage-based outgroup choice")
    parser.add_argument("--outgroup", default="auto",
                        help="'auto' (lineage 5/6/7, else H37Rv), a sample id, or 'none'")
    parser.add_argument("--threads", type=int, default=1, help="row-block threads for NJ")
    parser.add_argument("--out", default="phylo_tree.nwk")
    args = parser.parse_args(argv)

    # rooting and Newick writing recurse over tree depth; thousands of tips
    # exceed the default limit. Output is unaffected.
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 200000))

    names, matrix = read_matrix(args.matrix)
    if args.npy:
        matrix = np.load(args.npy, allow_pickle=False)
        if matrix.shape[0] != len(names):
            raise SystemExit("ERROR: matrix.npy does not match the TSV sample list")
    metadata = read_metadata(args.metadata)

    if len(names) < 3:
        tree = small_tree(names, matrix)
        if tree is None:
            with open(args.out, "w", encoding="utf-8") as handle:
                handle.write("();\n")
            log("no samples: wrote an empty tree")
            return 0
    else:
        tree = nj_exact(matrix, names, threads=max(1, args.threads))
        outgroup = choose_outgroup(tree, names, metadata, args.outgroup)
        if outgroup is not None:
            tree.root_with_outgroup(outgroup)

    Phylo.write(tree, args.out, "newick")
    log(f"wrote {args.out} with {len(names)} tips")
    return 0


if __name__ == "__main__":
    sys.exit(main())
