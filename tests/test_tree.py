"""Neighbour joining: the fast port must agree with Biopython join for join."""
import numpy as np
import pytest
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from build_tree import choose_outgroup, nj_exact
from conftest import read_tsv, run_script


def root_children(tree):
    """Names of the root's own children; root_with_outgroup makes one of them the outgroup."""
    return [clade.name for clade in tree.root.clades]


def biopython_nj(matrix, names):
    lower = [[float(matrix[i][j]) for j in range(i + 1)] for i in range(len(names))]
    return DistanceTreeConstructor().nj(DistanceMatrix(list(names), lower))


def as_newick(tree):
    from io import StringIO
    handle = StringIO()
    Phylo.write(tree, handle, "newick")
    return handle.getvalue().strip()


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
@pytest.mark.parametrize("size", [3, 5, 12])
def test_nj_exact_reproduces_biopython(seed, size):
    rng = np.random.default_rng(seed)
    matrix = rng.integers(0, 40, size=(size, size))
    matrix = np.triu(matrix, 1)
    matrix = matrix + matrix.T
    names = [f"S{index:02d}" for index in range(size)]
    assert as_newick(nj_exact(matrix, names)) == as_newick(biopython_nj(matrix.tolist(), names))


@pytest.mark.parametrize("size", [4, 9])
def test_nj_exact_is_thread_invariant(size):
    rng = np.random.default_rng(99)
    matrix = rng.integers(0, 25, size=(size, size))
    matrix = np.triu(matrix, 1)
    matrix = matrix + matrix.T
    names = [f"T{index}" for index in range(size)]
    assert as_newick(nj_exact(matrix, names, threads=1)) == \
           as_newick(nj_exact(matrix, names, threads=4))


def test_tree_has_every_tip_and_is_rooted_on_the_basal_lineage(distances, tmp_path):
    run_script("build_tree.py", "--matrix", distances / "distance_matrix.tsv",
               "--npy", distances / "matrix.npy",
               "--metadata", distances / "metadata.tsv", cwd=tmp_path)
    tree = Phylo.read(tmp_path / "phylo_tree.nwk", "newick")
    tips = sorted(clade.name for clade in tree.get_terminals())
    names = [row["sample_id"] for row in read_tsv(distances / "metadata.tsv")]
    assert tips == sorted(names)
    # ANCHOR01 is the only lineage 5 sample, so --outgroup auto must pick it
    assert "ANCHOR01" in root_children(tree)


def test_outgroup_can_be_named_or_switched_off(distances, tmp_path):
    run_script("build_tree.py", "--matrix", distances / "distance_matrix.tsv",
               "--metadata", distances / "metadata.tsv", "--outgroup", "SAMPLE03",
               "--out", "named.nwk", cwd=tmp_path)
    assert "SAMPLE03" in root_children(Phylo.read(tmp_path / "named.nwk", "newick"))

    run_script("build_tree.py", "--matrix", distances / "distance_matrix.tsv",
               "--metadata", distances / "metadata.tsv", "--outgroup", "none",
               "--out", "unrooted.nwk", cwd=tmp_path)
    assert Phylo.read(tmp_path / "unrooted.nwk", "newick").get_terminals()


def test_unknown_outgroup_is_refused(distances, tmp_path):
    result = run_script("build_tree.py", "--matrix", distances / "distance_matrix.tsv",
                        "--metadata", distances / "metadata.tsv", "--outgroup", "NOPE",
                        cwd=tmp_path, check=False)
    assert result.returncode != 0
    assert "not a sample" in result.stdout + result.stderr


def test_choose_outgroup_prefers_the_basal_lineages_in_order():
    matrix = np.array([[0, 3, 4], [3, 0, 5], [4, 5, 0]])
    names = ["A", "B", "C"]
    tree = nj_exact(matrix, names)
    metadata = {"A": {"lineage_main": "4"}, "B": {"lineage_main": "7"}, "C": {"lineage_main": "6"}}
    assert choose_outgroup(tree, names, metadata, "auto").name == "C"
    metadata["A"] = {"lineage_main": "5"}
    assert choose_outgroup(tree, names, metadata, "auto").name == "A"

    # an animal lineage still beats rooting on the reference, which sits in lineage 4
    animal = {"A": {"lineage_main": "4"}, "B": {"lineage_main": "La1"},
              "C": {"lineage_main": "2"}}
    assert choose_outgroup(tree, names, animal, "auto").name == "B"


def test_outgroup_falls_back_to_the_reference():
    matrix = np.array([[0, 3, 4], [3, 0, 5], [4, 5, 0]])
    names = ["H37Rv", "B", "C"]
    tree = nj_exact(matrix, names)
    metadata = {"H37Rv": {"lineage_main": "NA"}, "B": {"lineage_main": "4"},
                "C": {"lineage_main": "2"}}
    assert choose_outgroup(tree, names, metadata, "auto").name == "H37Rv"
