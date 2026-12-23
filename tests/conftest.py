"""Shared pytest helpers: run the bin/ scripts over the synthetic fixtures."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
BIN = REPO / "bin"
DATA = REPO / "tests" / "data"
FIXTURES = REPO / "tests" / "fixtures"
REFERENCE = DATA / "ref_mini.fasta"
EXPECTED_MATRIX = DATA / "expected_distance_matrix.tsv"

sys.path.insert(0, str(BIN))

QUERY_BUNDLES = sorted((DATA / "fhir").glob("*.json"))
ANCHOR_BUNDLES = sorted((DATA / "anchor").glob("*.json"))


def script_env():
    env = dict(os.environ)
    env["PYTHONPATH"] = str(BIN)
    return env


def run_script(name, *args, cwd=None, check=True):
    process = subprocess.run([sys.executable, str(BIN / name), *map(str, args)],
                             cwd=cwd, env=script_env(), capture_output=True, text=True)
    if check and process.returncode != 0:
        raise AssertionError(f"{name} exited {process.returncode}\n"
                             f"stdout:\n{process.stdout}\nstderr:\n{process.stderr}")
    return process


def read_tsv(path):
    rows = []
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def read_matrix(path):
    with open(path, encoding="utf-8") as handle:
        names = handle.readline().rstrip("\n").split("\t")[1:]
        values = {}
        for line in handle:
            if not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            values[cells[0]] = [int(cell) for cell in cells[1:]]
    return names, values


@pytest.fixture(scope="session")
def parsed(tmp_path_factory):
    """Every fixture bundle parsed once, into one directory."""
    folder = tmp_path_factory.mktemp("variants")
    for bundle in QUERY_BUNDLES:
        run_script("parse_fhir_bundle.py", "--bundle", bundle, "--role", "query", cwd=folder)
    for bundle in ANCHOR_BUNDLES:
        run_script("parse_fhir_bundle.py", "--bundle", bundle, "--role", "anchor", cwd=folder)
    return folder


@pytest.fixture(scope="session")
def distances(parsed, tmp_path_factory):
    """distance_matrix.tsv and friends for the whole fixture cohort."""
    folder = tmp_path_factory.mktemp("distance")
    variants = sorted(str(path) for path in parsed.glob("*.variants.json"))
    run_script("snp_distance.py", "--variants", *variants, "--reference", REFERENCE,
               "--spot-check", "100", cwd=folder)
    return folder


def load_variants(folder, sample_id):
    return json.loads((folder / f"{sample_id}.variants.json").read_text(encoding="utf-8"))
