"""Fetching bundles from a FHIR server and uploading the matrix back."""
import json

import pytest

from conftest import REPO, read_matrix, run_script
from fhir_stub_server import make_server


@pytest.fixture
def server():
    server, thread, state = make_server(["PAT001", "PAT002", "PAT003"])
    base = f"http://127.0.0.1:{server.server_address[1]}"
    yield base, state
    server.shutdown()
    thread.join(timeout=5)


@pytest.fixture
def token_file(tmp_path):
    path = tmp_path / "access_token.json"
    path.write_text(json.dumps({"access_token": "file-token",
                                "expires_at": "2099-01-01T00:00:00+00:00"}), encoding="utf-8")
    return path


def test_fetch_writes_one_bundle_per_patient(server, token_file, tmp_path):
    base, state = server
    result = run_script("fetch_fhir_bundles.py", "--url", base, "--token-file", token_file,
                        "--outdir", "fetched", cwd=tmp_path)
    written = sorted(path.name for path in (tmp_path / "fetched").glob("*.json"))
    assert written == ["PAT001.fhir.json", "PAT002.fhir.json", "PAT003.fhir.json"]
    assert state["search_pages"] == 3, "the next link must be followed"
    bundle = json.loads((tmp_path / "fetched" / "PAT001.fhir.json").read_text(encoding="utf-8"))
    kinds = [entry["resource"]["resourceType"] for entry in bundle["entry"]]
    assert "Patient" in kinds and "Observation" in kinds and "DiagnosticReport" in kinds
    assert "3 bundle(s)" in result.stderr


def test_a_fetched_bundle_parses_into_variants(server, token_file, tmp_path):
    base, _state = server
    run_script("fetch_fhir_bundles.py", "--url", base, "--token-file", token_file,
               "--outdir", "fetched", cwd=tmp_path)
    run_script("parse_fhir_bundle.py", "--bundle", tmp_path / "fetched" / "PAT002.fhir.json",
               cwd=tmp_path)
    parsed = json.loads((tmp_path / "PAT002.variants.json").read_text(encoding="utf-8"))
    assert parsed["sample_id"] == "PAT002"
    assert parsed["lineage"] == "lineage4.8"
    assert parsed["resistance_profile"] == "MDR-TB"
    assert sorted(parsed["variants"]) == ["1000", "1001"]


def test_fetch_exchanges_the_client_credentials_for_a_token(server, tmp_path, monkeypatch):
    base, state = server
    monkeypatch.setenv("TBFHIR_CLIENT_ID", "client")
    monkeypatch.setenv("TBFHIR_CLIENT_SECRET", "secret")
    run_script("fetch_fhir_bundles.py", "--url", base, "--auth-base-url", base,
               "--outdir", "fetched", cwd=tmp_path)
    assert state["token_requests"] == 1
    assert state["token_form"]["grant_type"] == "client_credentials"
    assert state["token_form"]["client_id"] == "client"
    assert len(list((tmp_path / "fetched").glob("*.json"))) == 3


def test_upload_posts_a_binary_and_a_document_reference(server, token_file, distances, tmp_path):
    base, state = server
    matrix = distances / "distance_matrix.tsv"
    run_script("upload_distance_matrix.py", "--matrix", matrix, "--url", base,
               "--token-file", token_file, cwd=tmp_path)

    kinds = [item["resource"]["resourceType"] for item in state["posted"]]
    assert kinds == ["Binary", "DocumentReference"]
    binary, document = (item["resource"] for item in state["posted"])
    assert binary["contentType"] == "text/tab-separated-values"

    import base64
    assert base64.b64decode(binary["data"]).decode() == matrix.read_text(encoding="utf-8")
    assert document["content"][0]["attachment"]["url"].endswith("/Binary/stub-binary-1")
    assert document["meta"]["tag"][0]["code"] == "tb-distance-matrix"
    assert state["posted"][0]["authorization"] == "Bearer file-token"

    result = json.loads((tmp_path / "upload_result.json").read_text(encoding="utf-8"))
    assert result["binary"]["id"] == "stub-binary-1"


def test_an_expired_token_file_is_refused(server, distances, tmp_path):
    base, _state = server
    expired = tmp_path / "old_token.json"
    expired.write_text(json.dumps({"access_token": "x",
                                   "expires_at": "2020-01-01T00:00:00+00:00"}), encoding="utf-8")
    result = run_script("upload_distance_matrix.py", "--matrix", distances / "distance_matrix.tsv",
                        "--url", base, "--token-file", expired, cwd=tmp_path, check=False)
    assert result.returncode != 0
    assert "expired" in result.stdout + result.stderr


def test_the_uploaded_matrix_round_trips(server, token_file, distances, tmp_path):
    """What lands on the server must be the matrix the pipeline wrote."""
    base, state = server
    run_script("upload_distance_matrix.py", "--matrix", distances / "distance_matrix.tsv",
               "--url", base, "--token-file", token_file, cwd=tmp_path)
    import base64
    payload = base64.b64decode(state["posted"][0]["resource"]["data"]).decode()
    (tmp_path / "round_trip.tsv").write_text(payload, encoding="utf-8")
    assert read_matrix(tmp_path / "round_trip.tsv") == read_matrix(distances / "distance_matrix.tsv")
