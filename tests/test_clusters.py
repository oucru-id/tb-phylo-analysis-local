"""Cluster and summary tables replace the old network and plots."""
from conftest import read_tsv, run_script


def run_clusters(distances, tmp_path, threshold, *extra):
    run_script("snp_clusters.py", "--matrix", distances / "distance_matrix.tsv",
               "--metadata", distances / "metadata.tsv", "--snp-threshold", threshold,
               *extra, cwd=tmp_path)
    return ({row["cluster_id"]: row for row in read_tsv(tmp_path / "snp_clusters.tsv")},
            {row["metric"]: row["value"] for row in read_tsv(tmp_path / "snp_distance_stats.tsv")})


def test_threshold_three_groups_the_two_near_samples(distances, tmp_path):
    clusters, stats = run_clusters(distances, tmp_path, 3)
    members = [set(row["samples"].split(",")) for row in clusters.values()]
    assert {"SAMPLE01", "SAMPLE02"} in members
    assert stats["snp_threshold"] == "3"
    assert int(stats["n_samples"]) == 7
    assert int(stats["n_pairs"]) == 21


def test_a_wide_threshold_merges_everything(distances, tmp_path):
    clusters, stats = run_clusters(distances, tmp_path, 100)
    assert len(clusters) == 1
    assert int(stats["n_clustered_samples"]) == 7
    assert int(stats["n_singletons"]) == 0


def test_a_tight_threshold_leaves_no_cluster(distances, tmp_path):
    clusters, stats = run_clusters(distances, tmp_path, 1)
    assert clusters == {}
    assert int(stats["n_clusters"]) == 0
    assert int(stats["n_singletons"]) == 7


def test_pairs_table_flags_pairs_within_the_threshold(distances, tmp_path):
    run_clusters(distances, tmp_path, 3)
    pairs = read_tsv(tmp_path / "snp_distance_pairs.tsv")
    assert len(pairs) == 21
    within = {(row["sample_a"], row["sample_b"]) for row in pairs
              if row["within_threshold"] == "true"}
    assert ("SAMPLE01", "SAMPLE02") in within
    assert ("SAMPLE01", "SAMPLE03") not in within


def test_pairs_table_is_skipped_when_the_cohort_is_too_large(distances, tmp_path):
    run_clusters(distances, tmp_path, 3, "--max-pairs", 5)
    assert read_tsv(tmp_path / "snp_distance_pairs.tsv") == []
    stats = {row["metric"]: row["value"] for row in read_tsv(tmp_path / "snp_distance_stats.tsv")}
    assert stats["pairs_file_written"] == "false"


def test_cluster_rows_carry_lineages_and_the_widest_distance(distances, tmp_path):
    clusters, _stats = run_clusters(distances, tmp_path, 100)
    row = next(iter(clusters.values()))
    assert int(row["n_samples"]) == 7
    assert int(row["max_distance"]) == 9
    assert "lineage5.1.1" in row["lineages"]
