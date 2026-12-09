"""Analyze one registered TIME-03 two-VM measurement from its JSON journal."""
import hashlib
import json
import math
import statistics
import sys


def summarize(journal):
    rows = journal["events"]
    run = journal["run"]
    attempt = journal["attempt"]
    if len(rows) != 12:
        raise ValueError("Incomplete series")
    for i, row in enumerate(rows, start=1):
        payload = f"ToV TIME-03 VM pilot v1 {run} {attempt} {i:02d}\n".encode()
        sha = hashlib.sha1(f"blob {len(payload)}\0".encode() + payload).hexdigest()
        if row["event"] != i or sha != row["cue"] or row["send_ns"] > row["ack_ns"]:
            raise ValueError(f"Invalid event {i}")
        if i > 1:
            previous = rows[i - 2]
            if row["send_ns"] - previous["ack_ns"] < 8_000_000_000:
                raise ValueError(f"Gap shorter than 8 guest seconds at event {i}")
            if row["github_ns"] <= previous["github_ns"]:
                raise ValueError(f"Runner clock reversed at event {i}")
    x = [(r["github_ns"] - rows[0]["github_ns"]) / 1e9 for r in rows]
    lo = [(r["send_ns"] - rows[0]["send_ns"]) / 1e9 for r in rows]
    hi = [(r["ack_ns"] - rows[0]["send_ns"]) / 1e9 for r in rows]
    mid = [(l+h)/2 for l,h in zip(lo, hi)]
    mx, my = statistics.mean(x[:6]), statistics.mean(mid[:6])
    slope = sum((xx-mx)*(yy-my) for xx,yy in zip(x[:6],mid[:6])) / sum((xx-mx)**2 for xx in x[:6])
    intercept = my - slope*mx
    training_pairs = [(i,j) for j in range(1,6) for i in range(j)]
    smin = max([0.0]+[(lo[j]-hi[i])/(x[j]-x[i]) for i,j in training_pairs])
    smax = min((hi[j]-lo[i])/(x[j]-x[i]) for i,j in training_pairs)
    feasible = smax > 0 and smin <= smax and math.isfinite(slope) and slope > 0
    def decision(a,b):
        if a > 5 or b < -5:
            return "FAIL"
        if a >= -5 and b <= 5:
            return "PASS"
        return "INCONCLUSIVE"
    def verdict(states):
        if "FAIL" in states:
            return "FAIL"
        return "PASS" if all(s=="PASS" for s in states) else "INCONCLUSIVE"
    pairs = []
    for j in range(7,12):
        for i in range(6,j):
            dx=x[j]-x[i]
            l,h=lo[j]-hi[i],hi[j]-lo[i]
            a,b=l-slope*dx,h-slope*dx
            c,d=l-smax*dx,h-smin*dx
            pairs.append(dict(start=i+1,end=j+1,github_s=dx,predicted_local_s=slope*dx,
                              observed_local_s=[l,h],residual_s=[a,b],status=decision(a,b),
                              slope_sensitivity_residual_s=[c,d] if feasible else None,
                              sensitivity_status=decision(c,d) if feasible else None))
    mids=[statistics.mean(p["residual_s"]) for p in pairs]
    return dict(result=verdict([p["status"] for p in pairs]) if feasible else "INCOMPATIBLE_CALIBRATION",
                sensitivity=verdict([p["sensitivity_status"] for p in pairs]) if feasible else None,
                tolerance_local_s=5,fit=dict(b=slope,relative_intercept_s=intercept,
                compatible_slopes=[smin,smax] if feasible else None),
                registration_width_s=[h-l for l,h in zip(lo,hi)],
                midpoint_mean_residual_s=statistics.mean(mids),midpoint_sd_residual_s=statistics.stdev(mids),
                pairs=pairs)


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        print(json.dumps(summarize(json.load(f)),indent=2,allow_nan=False))
