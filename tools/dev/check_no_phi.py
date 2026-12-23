#!/usr/bin/env python3
"""Refuse to commit patient data or credentials.

A working checkout holds real bundles under data/, a token file and SSO
credentials. .gitignore covers them, but a `git add -f` or a renamed directory
would slip past, so this runs in CI and as a pre-commit hook.

    python3 tools/dev/check_no_phi.py [files...]      # default: every tracked file
"""

import json
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
# the synthetic cohort is generated, carries no Patient resource and is meant to be committed
ALLOWED = ("tests/data/", "tests/fixtures/")
CREDENTIAL_KEYS = ("access_token", "client_secret", "refresh_token", "id_token", "api_key")
NIK = re.compile(r"(?<!\d)\d{16}(?!\d)")


def tracked_files():
    out = subprocess.run(["git", "ls-files"], cwd=REPO, capture_output=True, text=True)
    return [line for line in out.stdout.splitlines() if line]


def problems_in(path):
    relative = path.as_posix()
    found = []
    if relative.startswith(ALLOWED):
        return found
    if path.suffix.lower() not in (".json", ".tsv", ".csv", ".txt", ".yml", ".yaml"):
        return found
    try:
        text = (REPO / path).read_text(encoding="utf-8", errors="replace")
    except (OSError, UnicodeError):
        return found

    if path.suffix.lower() == ".json":
        try:
            data = json.loads(text)
        except ValueError:
            data = None
        if isinstance(data, dict):
            if data.get("resourceType") == "Bundle":
                found.append("a FHIR Bundle: real bundles never belong in the repository")
            for key in CREDENTIAL_KEYS:
                value = data.get(key)
                if isinstance(value, str) and value.strip():
                    found.append(f"a non-empty {key}")
    for match in NIK.findall(text):
        found.append(f"a 16-digit number that looks like a NIK ({match[:4]}...)")
        break
    return found


def main(argv):
    candidates = [Path(a) for a in argv[1:]] or [Path(p) for p in tracked_files()]
    failures = []
    for path in candidates:
        if not (REPO / path).is_file():
            continue
        for problem in problems_in(path):
            failures.append(f"{path}: {problem}")
    if failures:
        print("Refusing to commit:", file=sys.stderr)
        for failure in failures:
            print(f"  {failure}", file=sys.stderr)
        print("\nPatient data and credentials stay out of the repository "
              "(see .gitignore).", file=sys.stderr)
        return 1
    print(f"checked {len(candidates)} file(s): no patient data or credentials")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
