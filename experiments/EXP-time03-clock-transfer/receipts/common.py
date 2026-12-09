"""Identities shared by both participants of the TIME-03 receipt run."""
import hashlib
import re


def payload(run, attempt, event):
    if not re.fullmatch(r"E0[1-5]|M(?:0[1-9]|1[0-2])|GO|STOP", event):
        raise ValueError(f"Unknown event {event}")
    if event.startswith("M"):
        # Main events retain the input format expected by the original analysis.
        return f"ToV TIME-03 VM pilot v1 {run} {attempt} {event[1:]}\n"
    return f"ToV TIME-03 receipt v2 {run} {attempt} {event}\n"


def blob_id(text):
    data = text.encode("ascii")
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def prefix(run, attempt, event, cue):
    return f"time03r-{run}-{attempt}-{event}-{cue}-"


def receipt(artifacts, run, attempt, event, cue):
    stem = prefix(run, attempt, event, cue)
    matches = [a for a in artifacts if a["name"].startswith(stem)]
    if not matches:
        return None
    if len(matches) != 1:
        raise ValueError("Ambiguous receipt")
    a = matches[0]
    raw = a["name"][len(stem):]
    if a.get("expired") or not str(a["id"]).isdigit() or int(a["id"]) < 1 or not re.fullmatch(r"[1-9][0-9]{0,19}",raw):
        raise ValueError("Malformed receipt")
    return dict(artifact_id=int(a["id"]), name=a["name"], github_ns=int(raw))
