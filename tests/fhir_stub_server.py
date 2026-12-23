"""A tiny in-process FHIR server, so the fetch and upload paths can be tested.

Serves just enough of the API that bin/fetch_fhir_bundles.py and
bin/upload_distance_matrix.py exercise: a paged Observation search, per-patient
reads, and POST /Binary and /DocumentReference.
"""
import json
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer


def make_server(patients, variants_per_patient=2, page_size=1, port=0):
    """patients: list of patient ids. Returns (server, thread, state)."""
    state = {"posted": [], "token_requests": 0, "search_pages": 0}

    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, *args):
            pass

        def _send(self, payload, status=200):
            body = json.dumps(payload).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/fhir+json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _observation(self, patient, index):
            return {"resource": {
                "resourceType": "Observation",
                "id": f"{patient}-obs-{index}",
                "status": "final",
                "code": {"coding": [{"system": "http://loinc.org", "code": "69548-6"}]},
                "subject": {"reference": f"Patient/{patient}"},
                "component": [
                    {"code": {"coding": [{"system": "http://loinc.org", "code": "81290-9"}]},
                     "valueCodeableConcept": {"coding": [
                         {"system": "http://varnomen.hgvs.org",
                          "code": f"NC_000962.3:g.{1000 + index}A>G"}]}},
                    {"code": {"coding": [{"system": "http://loinc.org", "code": "81254-5"}]},
                     "valueRange": {"low": {"value": 1000 + index}}},
                ]}}

        def do_GET(self):
            path, _, query = self.path.partition("?")
            params = dict(pair.split("=", 1) for pair in query.split("&") if "=" in pair)
            if path.endswith("/Observation") and "code" in params:
                # paged search over patients, one patient per page
                offset = int(params.get("_offset", 0))
                state["search_pages"] += 1
                page = patients[offset:offset + page_size]
                bundle = {"resourceType": "Bundle", "type": "searchset",
                          "entry": [{"resource": {"resourceType": "Observation",
                                                  "subject": {"reference": f"Patient/{p}"}}}
                                    for p in page]}
                if offset + page_size < len(patients):
                    bundle["link"] = [{"relation": "next",
                                       "url": f"/Observation?code=69548-6&_offset={offset + page_size}"}]
                return self._send(bundle)
            if path.endswith("/Observation"):
                patient = params.get("patient", "")
                return self._send({"resourceType": "Bundle", "type": "searchset",
                                   "entry": [self._observation(patient, index)
                                             for index in range(variants_per_patient)]})
            if "/Patient/" in path:
                return self._send({"resourceType": "Patient", "id": path.rsplit("/", 1)[-1]})
            if path.endswith("/DiagnosticReport"):
                patient = params.get("patient", "")
                return self._send({"resourceType": "Bundle", "type": "searchset", "entry": [
                    {"resource": {"resourceType": "DiagnosticReport",
                                  "id": f"{patient}-report",
                                  "status": "final",
                                  "conclusionCode": [{"text": "MDR-TB"},
                                                     {"text": "Lineage lineage4.8"}],
                                  "conclusion": "MDR-TB. TB Lineage lineage4.8 detected."}}]})
            return self._send({"resourceType": "OperationOutcome"}, status=404)

        def do_POST(self):
            length = int(self.headers.get("Content-Length", 0))
            raw = self.rfile.read(length)
            if self.path.endswith("/token"):
                # the token endpoint takes application/x-www-form-urlencoded
                form = dict(pair.split("=", 1) for pair in raw.decode().split("&")
                            if "=" in pair)
                state["token_requests"] += 1
                state["token_form"] = form
                return self._send({"access_token": "stub-token", "token_type": "Bearer",
                                   "expires_in": 3600})
            body = json.loads(raw or b"{}")
            state["posted"].append({"path": self.path, "resource": body,
                                    "authorization": self.headers.get("Authorization")})
            resource_type = body.get("resourceType", "Resource")
            return self._send({"resourceType": resource_type,
                               "id": f"stub-{resource_type.lower()}-1"}, status=201)

    server = HTTPServer(("127.0.0.1", port), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    return server, thread, state


def main(argv=None):
    """Run the stub standalone, for trying the pipeline's FHIR steps by hand."""
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--patients", default="PAT001,PAT002,PAT003")
    parser.add_argument("--variants", type=int, default=2)
    args = parser.parse_args(argv)

    patients = [p for p in args.patients.split(",") if p]
    server, thread, _state = make_server(patients, variants_per_patient=args.variants,
                                         port=args.port)
    print(f"http://127.0.0.1:{server.server_address[1]}", flush=True)
    try:
        thread.join()
    except KeyboardInterrupt:
        server.shutdown()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
