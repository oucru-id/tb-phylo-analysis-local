"""Access tokens and HTTP for the FHIR server steps.

Credentials come from Nextflow secrets (TBFHIR_CLIENT_ID / TBFHIR_CLIENT_SECRET,
the same pair oucru-id/tb-to-fhir-full uses, so one set serves both pipelines)
exchanged for a token at run time. A token file written earlier by
tools/satusehat/get_access_token.py is accepted as a fallback for offline or
manual runs.

Only the standard library is used, so the plain python container is enough.
"""

import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

USER_AGENT = "tb-phylo-analysis-local"


def request(url, data=None, headers=None, method="GET", timeout=120, retries=4):
    """HTTP with retries on 429/5xx. Returns (status, body-text)."""
    headers = dict(headers or {})
    headers.setdefault("User-Agent", USER_AGENT)
    delay = 2.0
    for attempt in range(retries + 1):
        req = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as response:
                return response.status, response.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            body = exc.read().decode("utf-8", "replace")
            if exc.code in (429, 500, 502, 503, 504) and attempt < retries:
                print(f"  HTTP {exc.code} from {url}, retrying in {delay:.0f}s",
                      file=sys.stderr)
                time.sleep(delay)
                delay *= 2
                continue
            return exc.code, body
        except urllib.error.URLError as exc:
            if attempt < retries:
                print(f"  {exc.reason}, retrying in {delay:.0f}s", file=sys.stderr)
                time.sleep(delay)
                delay *= 2
                continue
            raise SystemExit(f"ERROR: cannot reach {url}: {exc.reason}")
    raise SystemExit(f"ERROR: giving up on {url}")


def fetch_access_token(auth_base_url, client_id, client_secret, scope="openid", timeout=30):
    token_url = f"{auth_base_url.rstrip('/')}/protocol/openid-connect/token"
    form = urllib.parse.urlencode({
        "grant_type": "client_credentials", "client_id": client_id,
        "client_secret": client_secret, "scope": scope,
    }).encode()
    status, body = request(token_url, data=form,
                           headers={"Content-Type": "application/x-www-form-urlencoded"},
                           method="POST", timeout=timeout)
    if status != 200:
        raise SystemExit(f"ERROR: token request to {token_url} failed (HTTP {status})")
    try:
        token = json.loads(body).get("access_token")
    except ValueError:
        token = None
    if not token:
        raise SystemExit("ERROR: token response carried no access_token")
    return token


def token_from_file(path):
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"ERROR: token file not found: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    token = data.get("access_token")
    if not token:
        raise SystemExit(f"ERROR: no access_token in {path}")
    expires_at = data.get("expires_at")
    if expires_at:
        try:
            expiry = datetime.fromisoformat(expires_at)
        except ValueError:
            return token
        if datetime.now(expiry.tzinfo) >= expiry:
            raise SystemExit(f"ERROR: the token in {path} expired at {expires_at}; "
                             "run tools/satusehat/get_access_token.py again, or set the "
                             "TBFHIR_CLIENT_ID / TBFHIR_CLIENT_SECRET secrets")
    return token


def resolve_token(auth_base_url=None, token_file=None, scope="openid"):
    """Secrets first, then a token file, then an unauthenticated server."""
    client_id = os.environ.get("TBFHIR_CLIENT_ID", "").strip()
    client_secret = os.environ.get("TBFHIR_CLIENT_SECRET", "").strip()
    if client_id and client_secret:
        if not auth_base_url:
            raise SystemExit("ERROR: TBFHIR_CLIENT_ID is set but --auth-base-url is missing")
        print("auth: client credentials from Nextflow secrets", file=sys.stderr)
        return fetch_access_token(auth_base_url, client_id, client_secret, scope=scope)
    if token_file and str(token_file) and Path(token_file).name != "NO_FILE":
        print(f"auth: token file {token_file}", file=sys.stderr)
        return token_from_file(token_file)
    print("auth: none (open FHIR server)", file=sys.stderr)
    return None


def fhir_headers(token, content_type=None):
    headers = {"Accept": "application/fhir+json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    if content_type:
        headers["Content-Type"] = content_type
    return headers
