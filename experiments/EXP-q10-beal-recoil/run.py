"""Run the two-step Q10 test with exact comparison against all published data."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from importlib.metadata import version

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=["fast"], default="fast")
    parser.parse_args()
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Checksum mismatch: {name}")
    with tempfile.TemporaryDirectory() as tmp:
        result = subprocess.run(
            [sys.executable, str(ROOT / "check.py"), tmp],
            check=True, text=True, stdout=subprocess.PIPE,
        )
        stats = json.loads(result.stdout)
        expected = ROOT / "results"
        files = sorted(p.name for p in expected.iterdir())
        checks = {
            "no_violations": stats["violations"] == 0,
            "all_cases": [stats[k] for k in ("exhaustive", "permutations", "targeted")] == [2026, 160, 7],
            "inverse": stats["reverse_steps"] == 4386,
            "power_parts": stats["positive_power_parts_243"] == [27, 216],
            "same_files": sorted(p.name for p in Path(tmp).iterdir()) == files,
            "exact_data": all((Path(tmp) / p).read_bytes() == (expected / p).read_bytes() for p in files),
        }
    print(json.dumps({"assertions": checks, "results": stats, "shuffle_seed": 243,
                      "dependencies": {k: version(k) for k in ("numpy", "scipy")}}, indent=2))
    if not all(checks.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
