"""Named events of the (1,12,2) orbit of the pinned R130 dynamics."""
import hashlib
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "EXP-r130-crosscheck" / "r130_reference.py"
TARGETS = {5:9, 12:16, 21:25, 28:32}


def encode(data):
    return json.dumps(data, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def digest(data):
    return hashlib.sha256(encode(data)).hexdigest()


def marked_name(step, root):
    left, right = ("l", root), ("r", root)
    for _ in range(step):
        left, right = ("r", left), ("l", right)
    return ("v", left, right) if step else root


def events(atom_ids=(0,1,2), rotation=0):
    r = runpy.run_path(str(SOURCE))
    state = tuple((("atom",i),s) for i,s in zip(atom_ids,(1,12,2)))
    state = state[rotation:]+state[:rotation]
    rows = []
    for step in range(max(TARGETS)+1):
        marked = [i for i,(_,s) in enumerate(state) if s==12]
        if len(marked)!=1 or state[marked[0]][0]!=marked_name(step,("atom",atom_ids[1])):
            raise ValueError(f"Named-port identity failed at step {step}")
        if step in TARGETS:
            i = marked[0]
            ring = state[i:]+state[:i]   # Directed cyclic order starting at the marked port.
            if len(ring)!=TARGETS[step]:
                raise ValueError("Unexpected ring size")
            rows.append(dict(step=step,N=len(ring),marked_name_sha256=digest(ring[0][0]),
                             directed_named_state_sha256=digest(ring)))
        if step < max(TARGETS):
            state = r["forward"](state,(1,-1))
    return rows


if __name__=="__main__":
    print(json.dumps(dict(source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                          events=events()),indent=2))
