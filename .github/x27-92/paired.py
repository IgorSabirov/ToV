"""Run each preregistered deep trajectory twice in separate clean source checkouts."""
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
SOURCE = Path(os.environ["GITHUB_WORKSPACE"]) / "source"
SHA = "c02e199ac5f0f04b5008009f2875bee4f2af4298"
EXP = "EXP-x27-ingress-fence"


def write(name, value):
    target = OUT / name
    tmp = target.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n")
    tmp.replace(target)


def main():
    OUT.mkdir(exist_ok=True)
    with (OUT / "STARTED.json").open("x") as lock:
        json.dump({"source": SHA}, lock)
    calibration = json.loads((OUT / "CALIBRATION.json").read_text())
    forecast = dict(seconds_each=round(calibration["seconds"] * 4, 2), two_run_interval_seconds=[4, 60],
                    calibration_seconds=calibration["seconds"], calibration_histories=10,
                    calibration_id=calibration["run_id"], compute_excludes_setup_queue_and_publication=True)
    env = dict(runner_os=os.environ["RUNNER_OS"], runner_arch=os.environ["RUNNER_ARCH"],
               image=os.environ.get("ImageOS"), image_version=os.environ.get("ImageVersion"),
               kernel=platform.release(), python=platform.python_version(), cpu=platform.machine())
    info = dict(status="RUNNING", source=SHA, github_run_id=os.environ["GITHUB_RUN_ID"],
                forecast=forecast, environment=env, commands=[])
    write("FORECAST.json", dict(source=SHA, forecast=forecast, environment=env))
    write("EXECUTION_RECEIPT.json", info)
    try:
        previous = None
        for label in ("primary", "repeat"):
            work = Path(os.environ["RUNNER_TEMP"]) / ("source-x27-92-" + label)
            subprocess.run(["git", "-C", str(SOURCE), "worktree", "add", "--detach", str(work), SHA], check=True)
            assert not subprocess.check_output(["git", "status", "--porcelain"], cwd=work)
            phase = OUT / label
            command = [sys.executable, "tools/reproduce.py", EXP, "--profile", "deep", "--out", str(phase)]
            raw = Path(os.environ["RUNNER_TEMP"]) / ("x27-traces-" + label)
            result = subprocess.run(command, cwd=work, env={**os.environ, "X27_INGRESS_OUT":str(raw)})
            folder, = phase.glob("RUN-*")
            manifest = json.loads((folder / "manifest.json").read_text())
            execution = manifest["execution"]
            elapsed = (datetime.fromisoformat(execution["finished_at_utc"])
                       - datetime.fromisoformat(execution["started_at_utc"])).total_seconds()
            item = dict(phase=label, run_id=folder.name, exit_code=result.returncode, seconds=elapsed)
            info["commands"].append(item)
            write("EXECUTION_RECEIPT.json", info)
            result.check_returncode()
            assert manifest["status"] == "passed" and not manifest["source"]["dirty_worktree"]
            assert manifest["source"]["commit"] == SHA
            evidence, = raw.glob("*/evidence.jsonl.xz")
            archive = folder / evidence.name
            shutil.copyfile(evidence, archive)
            verifier = ["python3", f"experiments/{EXP}/verify_ingress.py", str(archive), "--profile", "deep"]
            verified = subprocess.check_output(verifier, cwd=work)
            original = (folder / "stdout.txt").read_bytes()
            assert verified == original
            details = json.loads(verified)
            digest = hashlib.sha256(archive.read_bytes()).hexdigest()
            assert (details["histories"], details["sigkills"]) == (40, 40)
            assert sum(g["strict"] for g in details["results"].values()) == 32
            assert details["results"]["snapshot/transit"]["old_impulses"] == 8
            assert details["evidence_sha256"] == digest and all(details["assertions"].values())
            manifest["outputs"].append({"path":archive.name, "sha256":digest})
            (folder / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
            observed = (original, (folder / "stderr.txt").read_bytes(), archive.read_bytes())
            if previous is not None:
                assert previous == observed
            previous = observed
            item.update(evidence_sha256=digest, verified_in_separate_process=True)
            write("EXECUTION_RECEIPT.json", info)
        info.update(status="COMPLETE_MATCH", code_wall_seconds=sum(x["seconds"] for x in info["commands"]),
                    stdout_stderr_and_raw_archives_identical=True)
    except BaseException as exc:
        info.update(status="FAILED", error=repr(exc))
        raise
    finally:
        write("EXECUTION_RECEIPT.json", info)


if __name__ == "__main__":
    main()
