from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from paired import EXP, OUT, SHA, SOURCE

OUT.mkdir(exist_ok=True)
output = OUT / "calibration"
raw = Path(os.environ["RUNNER_TEMP"]) / "x27-reuse-calibration-traces"
assert subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=SOURCE, text=True).strip() == SHA
subprocess.run([sys.executable, "tools/reproduce.py", EXP, "--profile", "fast", "--out", str(output)],
               cwd=SOURCE, env={**os.environ, "X27_REUSE_OUT":str(raw)}, check=True)
folder, = output.glob("RUN-*")
manifest = json.loads((folder/"manifest.json").read_bytes())
assert manifest["status"] == "passed" and not manifest["source"]["dirty_worktree"]
result = manifest["diagnostics"]["details"]
assert (result["histories"], result["sigkills"]) == (12, 24)
archive, = raw.glob("*/evidence.jsonl.xz")
assert hashlib.sha256(archive.read_bytes()).hexdigest() == result["evidence_sha256"]
shutil.copyfile(archive, folder / archive.name)
timing = manifest["execution"]
elapsed = (datetime.fromisoformat(timing["finished_at_utc"]) - datetime.fromisoformat(timing["started_at_utc"])).total_seconds()
numbers = dict(run_id=folder.name, seconds=elapsed, histories=12, predicted_seconds_per_deep=4*elapsed)
(OUT/"CALIBRATION.json").write_text(json.dumps(numbers,indent=2)+"\n")
print(json.dumps(numbers),flush=True)
