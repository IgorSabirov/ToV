"""Software-only receiver controls. Generate only the requested stage."""
import argparse
import json
from named_events import HERE


def capture(kind, stage):
    registry=json.loads((HERE/"events.json").read_bytes())["events"]
    rows=registry[:2] if stage=="calibration" else registry[2:]
    # The receiver samples a round-trip range front at integer ticks.
    # Its squared range in cell units is t^2 / 2_000_003; select the first crossing.
    events=[]
    for row in rows:
        n=row["N"]
        if kind=="optical":
            tick=0
            while tick*tick < 2_000_003*n:
                tick+=1
        else:
            tick=350*row["step"]
        events.append(dict(step=row["step"],N=n,name=row["marked_name_sha256"],
                           state=row["directed_named_state_sha256"],ticks=100_000+tick))
    return dict(run="bench-"+kind+"-01",receiver="simulated-counter-01",origin="single-launch-01",
                tick_unit="virtual-tick",error_ticks=1,source_type="synthetic_"+kind,
                registration="R130-cell-count-flat-echo-v1",events=events)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=["optical","equal_step"])
    p.add_argument("stage",choices=["calibration","holdout"])
    a=p.parse_args()
    print(json.dumps(capture(a.kind,a.stage),indent=2))
