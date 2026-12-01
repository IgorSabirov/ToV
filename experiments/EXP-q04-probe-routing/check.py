"""Recompute the observations and verify the digests of all published series."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def replay(script, *args):
    return subprocess.check_output([sys.executable, "-B", str(ROOT / script), *args], cwd=ROOT)


def verify(profile, out):
    reference = json.loads((ROOT / "observations.json").read_text())
    comparisons = {}
    if out:
        out.mkdir(parents=True, exist_ok=True)

    def record(name, payload):
        expected = reference["journals"][name]
        if len(payload) != expected["bytes"] or hashlib.sha256(payload).hexdigest() != expected["sha256"]:
            raise ValueError(f"Output differs from {name}")
        if payload != (ROOT / "observations" / name).read_bytes():
            raise ValueError(f"Committed journal differs from the replay: {name}")
        if out:
            (out / name).write_bytes(payload)
        comparisons[name] = True

    inputs = {"two_contacts.py": "two-results.json", "marked.py": "marked-results.json"}
    if profile == "deep":
        inputs.update({f"{name}.py": f"{name}.json" for name in
                       ("one_probe", "actuator", "emitter", "permanent", "fork", "continuation", "measure")})
    for script, name in inputs.items():
        payload = replay(script)
        record(name, payload)
        values = json.loads(payload)
        if name == "two-results.json":
            assert values["by_model"] == reference["models"]
        elif name == "marked-results.json":
            assert all(values[k] == v for k,v in reference["marked"].items())
        elif name == "continuation.json":
            assert values == reference["independent_cuts"]
        elif name == "measure.json":
            assert values[:4] == reference["distance_by_size"]
        elif name == "fork.json":
            assert values["permanent_from_launch"] == reference["permanent_from_launch"]
    if profile == "deep":
        for script, name in (("two_contacts.py", "two-runs.jsonl"), ("marked.py", "marked-runs.jsonl")):
            rows = json.loads(replay(script, "--all"))
            encoded = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows)
            record(name, encoded.encode())
        assert comparisons.keys() == reference["journals"].keys()
    return {"profile": profile, "assertions": comparisons, "dependencies": {"python": platform.python_version()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), default="fast")
    parser.add_argument("--out", type=Path, help="Save the verified journals in this directory.")
    args = parser.parse_args()
    print(json.dumps(verify(args.profile, args.out), indent=2))
