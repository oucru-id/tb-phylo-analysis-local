#!/usr/bin/env python3
"""Text summaries of the SNP distance matrix.

These replace the transmission network and the distribution plots that earlier
versions drew: the same information (which samples sit within --snp-threshold of
each other, and how the pairwise distances are distributed) as tables.

  snp_clusters.tsv        single-linkage groups at the threshold, the rule the
                          network edges used
  snp_distance_pairs.tsv  one row per pair, with a within-threshold flag
  snp_distance_stats.tsv  cohort-level numbers (min/median/mean/max, how many
                          pairs are within the threshold, cluster counts)
"""

import argparse
import csv
import sys

import numpy as np


def read_matrix(path):
    with open(path, "r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        rows = [line.rstrip("\n").split("\t")[1:] for line in handle if line.strip()]
    return header, np.array([[int(v) for v in row] for row in rows], dtype=np.int64)


def read_metadata(path):
    if not path:
        return {}
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def single_linkage(names, matrix, threshold):
    """Group samples joined by any chain of pairs at or below the threshold."""
    parent = list(range(len(names)))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    close = np.argwhere(np.triu(matrix <= threshold, 1))
    for i, j in close:
        root_i, root_j = find(int(i)), find(int(j))
        if root_i != root_j:
            parent[max(root_i, root_j)] = min(root_i, root_j)

    groups = {}
    for index in range(len(names)):
        groups.setdefault(find(index), []).append(index)
    members = [sorted(group) for group in groups.values() if len(group) > 1]
    members.sort(key=lambda group: (-len(group), names[group[0]]))
    return members


def write_clusters(path, names, matrix, clusters, metadata):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["cluster_id", "n_samples", "max_distance", "lineages", "samples"])
        for number, group in enumerate(clusters, start=1):
            block = matrix[np.ix_(group, group)]
            lineages = sorted({(metadata.get(names[i], {}).get("lineage") or "NA")
                               for i in group})
            writer.writerow([f"cluster_{number:03d}", len(group), int(block.max()),
                             ",".join(lineages), ",".join(names[i] for i in group)])
    return len(clusters)


def write_pairs(path, names, matrix, threshold):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_a", "sample_b", "snp_distance", "within_threshold"])
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                distance = int(matrix[i, j])
                writer.writerow([names[i], names[j], distance,
                                 "true" if distance <= threshold else "false"])


def write_stats(path, names, matrix, threshold, clusters, pairs_written):
    upper = matrix[np.triu_indices(len(names), 1)]
    clustered = sum(len(group) for group in clusters)
    rows = [
        ("n_samples", len(names)),
        ("n_pairs", int(upper.size)),
        ("snp_threshold", threshold),
        ("min_distance", int(upper.min()) if upper.size else 0),
        ("median_distance", float(np.median(upper)) if upper.size else 0.0),
        ("mean_distance", round(float(upper.mean()), 3) if upper.size else 0.0),
        ("max_distance", int(upper.max()) if upper.size else 0),
        ("pairs_within_threshold", int((upper <= threshold).sum()) if upper.size else 0),
        ("n_clusters", len(clusters)),
        ("n_clustered_samples", clustered),
        ("n_singletons", len(names) - clustered),
        ("pairs_file_written", "true" if pairs_written else "false"),
    ]
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(rows)
    return dict(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix", required=True, help="distance_matrix.tsv")
    parser.add_argument("--metadata", help="metadata.tsv, for the lineages column")
    parser.add_argument("--snp-threshold", type=int, default=12,
                        help="pairs at or below this are the same transmission cluster")
    parser.add_argument("--write-pairs", default="auto", choices=["auto", "always", "never"],
                        help="the per-pair table grows as n^2; 'auto' skips it past --max-pairs")
    parser.add_argument("--max-pairs", type=int, default=2_000_000)
    parser.add_argument("--clusters-out", default="snp_clusters.tsv")
    parser.add_argument("--pairs-out", default="snp_distance_pairs.tsv")
    parser.add_argument("--stats-out", default="snp_distance_stats.tsv")
    args = parser.parse_args(argv)

    names, matrix = read_matrix(args.matrix)
    if matrix.shape != (len(names), len(names)):
        raise SystemExit(f"ERROR: {args.matrix} is not square: {matrix.shape} for "
                         f"{len(names)} samples")
    metadata = read_metadata(args.metadata)

    clusters = single_linkage(names, matrix, args.snp_threshold)
    write_clusters(args.clusters_out, names, matrix, clusters, metadata)

    n_pairs = len(names) * (len(names) - 1) // 2
    wanted = args.write_pairs == "always" or (args.write_pairs == "auto"
                                              and n_pairs <= args.max_pairs)
    if wanted:
        write_pairs(args.pairs_out, names, matrix, args.snp_threshold)
    else:
        # the process declares this output, so leave a readable placeholder
        with open(args.pairs_out, "w", encoding="utf-8") as handle:
            handle.write("sample_a\tsample_b\tsnp_distance\twithin_threshold\n")
        print(f"note: {n_pairs} pairs exceeds --max-pairs {args.max_pairs}; "
              f"{args.pairs_out} left empty (see distance_matrix.tsv)", file=sys.stderr)

    stats = write_stats(args.stats_out, names, matrix, args.snp_threshold, clusters, wanted)
    print(f"{stats['n_samples']} samples, {stats['n_clusters']} clusters at "
          f"<= {args.snp_threshold} SNPs covering {stats['n_clustered_samples']} samples; "
          f"distances min={stats['min_distance']} median={stats['median_distance']} "
          f"max={stats['max_distance']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
