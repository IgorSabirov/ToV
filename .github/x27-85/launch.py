"""Single fixed Copilot request; GitHub may run the same task if Copilot never started it."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

root = Path(__file__).resolve().parent
out = root / "results"
out.mkdir(exist_ok=True)
token = os.environ.pop("COPILOT_GITHUB_TOKEN", "")
cli = shutil.which("copilot") if token else None
receipt = {"executor": "GitHub Actions", "copilot_session": "credential unavailable" if not token else "CLI unavailable"}
if cli:
    cfg = {"mcpServers":{"x27":{"command": sys.executable, "args":[str(root/"reproduction_tool.py")],
                                "tools":["execute","status"]}}}
    args = [cli, "-C", str(root), "--model", "auto", "--max-ai-credits", "30", "--disable-builtin-mcps",
            "--additional-mcp-config", json.dumps(cfg), "--excluded-tools", "bash", "powershell", "edit",
            "create", "apply_patch", "view", "glob", "grep", "web_fetch", "task", "ask_user", "skill",
            "read_bash", "write_bash", "list_bash", "stop_bash", "--allow-tool", "x27(execute)",
            "--allow-tool", "x27(status)", "--deny-tool", "shell", "--deny-tool", "write", "--deny-tool",
            "url", "--no-custom-instructions", "--no-ask-user", "--no-auto-update",
            "--disable-client-telemetry", "--log-level", "warning", "-s"]
    prompt = ("For ToV PR #85 call x27.execute with no arguments exactly once. "
              "Then call x27.status until completion. Report the actual status. "
              "The fixed task executes the preregistered primary and repeat on GitHub.")
    result = subprocess.run(args, cwd=root, input=prompt, text=True, capture_output=True,
                            env={**os.environ, "COPILOT_GITHUB_TOKEN":token,
                                 "COPILOT_HOME":str(Path(os.environ["RUNNER_TEMP"])/"x27-cli")})
    receipt.update(copilot_session="completed", cli_returncode=result.returncode)
    if (out/"COPILOT_TOOL_START.json").is_file():
        receipt["executor"]="Copilot via fixed x27.execute on GitHub Actions"
(out/"EXECUTOR.json").write_text(json.dumps(receipt, indent=2)+"\n")
if (out/"COPILOT_TOOL_START.json").is_file():
    while True:
        rec=out/"EXECUTION_RECEIPT.json"
        if rec.exists() and json.loads(rec.read_text())["status"] != "RUNNING":
            break
        pid=json.loads((out/"COPILOT_TOOL_START.json").read_text())["pid"]
        os.kill(pid,0)
        time.sleep(3)
elif not (out/"STARTED.json").exists():
    subprocess.run([sys.executable,str(root/"paired.py")], cwd=root, check=True)
sys.exit(0 if json.loads((out/"EXECUTION_RECEIPT.json").read_text())["status"]=="COMPLETE_MATCH" else 1)
