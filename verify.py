"""Verify the Astra release, optionally regenerating all reference data offline.

Tested on CPython 3.12. The default checks need only the standard library.
Use --reproduce NEW_DIRECTORY with the pinned benchmark requirements installed.
"""
import argparse
import csv
from hashlib import file_digest
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MODEL = ROOT / "research" / "复算"
BENCH = ROOT / "benchmark"


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def verify_files():
    seen = set()
    problems = []
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if (not path.is_relative_to(ROOT) or path in seen or
                not re.fullmatch("[0-9a-f]{64}", expected)):
            raise ValueError(f"Malformed manifest entry for {name}")
        seen.add(path)
        if not path.is_file() or digest(path) != expected:
            problems.append(name)
    if problems:
        raise ValueError("Missing or changed files:\n" + "\n".join(problems))
    if not {MODEL / "run.py", MODEL / "核验.py", BENCH / "check.py",
            BENCH / "gw_crosscheck.py", ROOT / "verify.py"}.issubset(seen):
        raise ValueError("The manifest is missing required files.")
    print(f"SHA-256 matches for {len(seen)} listed files.", flush=True)
    with (BENCH / "gw_cases.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 287:
        raise ValueError("Expected 287 synthetic cases.")
    err = max(float(row["abs_error_Lmax4"]) for row in rows)
    print(f"GWMemory reference table: 287 cases, max |error| = {err:.3e}", flush=True)


def run(script, *args):
    subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(script),
                    *(str(a) for a in args)], cwd=ROOT, check=True)


def reproduce(output):
    output = output.resolve()
    if output.is_relative_to(ROOT / "research") or output.is_relative_to(BENCH):
        raise ValueError("Choose a new directory outside research/ and benchmark/.")
    output.mkdir(parents=True, exist_ok=False)
    print(f"Writing new results to {output}", flush=True)
    fresh = output / "model"
    gw = output / "gw_cases.csv"
    run(MODEL / "run.py", "--out", fresh)
    run(BENCH / "check.py", "--curve", BENCH / "spin_boundary.csv")
    run(BENCH / "gw_crosscheck.py", "--out", gw)
    run(MODEL / "核验.py", "--compare", fresh)
    if digest(gw) != digest(BENCH / "gw_cases.csv"):
        raise ValueError("gw_cases.csv differs. Compare floating-point values and package versions.")
    print("All 32 model outputs and gw_cases.csv match byte for byte.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reproduce", type=Path, metavar="NEW_DIRECTORY",
                        help="Run the model and the two benchmark programs.")
    args = parser.parse_args()
    verify_files()
    run(MODEL / "核验.py")
    if args.reproduce is not None:
        reproduce(args.reproduce)
    print("Checks complete. These tests do not establish physical feasibility.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Verification failed: {exc}")

