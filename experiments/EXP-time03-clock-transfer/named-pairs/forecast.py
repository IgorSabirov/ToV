"""Freeze one receiver prediction before opening the held-out pair."""
import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import sys

from named_events import HERE

REGISTRY = HERE / "events.json"
TOL = F(1,50)
DEN = 10**24
LOW = F(math.isqrt(32*DEN**2), DEN)-5
HIGH = LOW + F(1,DEN)
RUN_TYPES = ("apparatus", "synthetic_optical", "synthetic_equal_step")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(yes, reason):
    if not yes:
        raise ValueError(reason)


def load_json(path):
    def unique(pairs):
        data = dict(pairs)
        require(len(data)==len(pairs), "Duplicate JSON key")
        return data
    return json.loads(path.read_bytes(),object_pairs_hook=unique)


def interval(log, expected):
    rows = log["events"]
    require(len(rows)==2, "Exactly two receiver events required at each stage")
    ticks=[]
    for raw, ref in zip(rows,expected):
        require((raw["step"],raw["N"],raw["name"],raw["state"]) == (
            ref["step"], ref["N"], ref["marked_name_sha256"], ref["directed_named_state_sha256"]),
            "Wrong named event or order")
        require(type(raw["ticks"]) is int and raw["ticks"]>=0, "Unwrapped integer ticks required")
        ticks.append(raw["ticks"])
    require(ticks[1]>ticks[0], "Receiver readings must increase")
    return ticks[1]-ticks[0]


def metadata(record):
    fields=("run","receiver","origin","tick_unit","error_ticks","source_type","registration")
    meta={f:record[f] for f in fields}
    require(all(isinstance(meta[f],str) and meta[f].strip() for f in fields if f!="error_ticks"),
            "Missing run, receiver, unit, origin or registration")
    require(type(meta["error_ticks"]) is int and meta["error_ticks"]>=0, "Bad error bound")
    require(meta["source_type"] in RUN_TYPES, "Unknown source type")
    return meta


def bounds(pair):
    return [str(pair[0]),str(pair[1])]


def verify_setup(log, setup):
    if log["source_type"] != "apparatus":
        return
    require(setup is not None and sha(setup.read_bytes())==log["registration"],
            "Apparatus requires its previously registered setup file")
    manifest=load_json(setup)
    for field in ("run","receiver","origin","tick_unit","error_ticks"):
        require(manifest[field]==log[field],"Apparatus setup mismatch: "+field)
    for field in ("named_event_source","coincidence_detector","independent_geometry",
                  "receiver_worldline","propagation_channel","uncertainty_budget"):
        require(isinstance(manifest[field],str) and manifest[field].strip(),"Missing setup field: "+field)
    require(isinstance(log.get("raw_record"),str) and log["raw_record"].strip(),
            "Missing independently acquired primary record reference")


def predict(calpath,setup=None):
    cal=load_json(calpath)
    meta=metadata(cal)
    verify_setup(cal,setup)
    registry=load_json(REGISTRY)["events"]
    c=interval(cal,registry[:2])
    e=meta["error_ticks"]
    require(c>=1000*e and c-2*e>0,"Insufficient calibration resolution")
    return dict(version=1,calibration_sha256=sha(calpath.read_bytes()), **meta,
                registry_sha256=sha(REGISTRY.read_bytes()),calibration_ticks=c,
                optical_ratio="sqrt(32)-5", ratio_exact_enclosure=bounds((LOW,HIGH)),
                optical_point_ticks_approx=float(c*(LOW+HIGH)/2),
                optical_calibration_only_ticks=bounds(((c-2*e)*LOW,(c+2*e)*HIGH)),
                optical_with_tolerance_ticks=bounds(((c-2*e)*(LOW-TOL),(c+2*e)*(HIGH+TOL))),
                equal_step_point_ticks=c,tolerance_ratio=str(TOL))


def classify(observed, inner, outer):
    if observed[0]>=inner[0] and observed[1]<=inner[1]:
        return "COMPATIBLE"
    if observed[1]<outer[0] or observed[0]>outer[1]:
        return "EXCLUDED"
    return "UNRESOLVED"


def score(calpath,forecast_path,published_digest,holdpath,setup=None):
    require(sha(forecast_path.read_bytes())==published_digest, "Forecast hash mismatch")
    frozen = load_json(forecast_path)
    require(frozen==predict(calpath,setup),"Forecast differs from frozen calibration")
    hold=load_json(holdpath)
    verify_setup(hold,setup)
    require(metadata(hold)=={k:frozen[k] for k in metadata(hold)}, "Different receiver or preparation")
    cal=load_json(calpath)
    h=interval(hold,load_json(REGISTRY)["events"][2:])
    require(cal["events"][-1]["ticks"] < hold["events"][0]["ticks"],"Overlapping pairs or changed origin")
    c,e=frozen["calibration_ticks"],frozen["error_ticks"]
    observed=(F(max(0,h-2*e),c+2*e),F(h+2*e,c-2*e))
    return dict(source_type=frozen["source_type"],measured_ticks=h,observed_ratio=bounds(observed),
                optical=classify(observed,(HIGH-TOL,LOW+TOL),(LOW-TOL,HIGH+TOL)),
                equal_step=classify(observed,(1-TOL,1+TOL),(1-TOL,1+TOL)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    pred=sub.add_parser("predict"); pred.add_argument("calibration",type=Path)
    test=sub.add_parser("score")
    for name in ("calibration","forecast","digest","holdout"):
        test.add_argument(name,type=str if name=="digest" else Path)
    for stage in (pred,test):
        stage.add_argument("--setup",type=Path)
    args=parser.parse_args()
    try:
        if args.command=="predict":
            result=predict(args.calibration,args.setup)
        else:
            result=score(args.calibration,args.forecast,args.digest,args.holdout,args.setup)
    except (ValueError,KeyError,TypeError,IndexError,OSError) as error:
        sys.exit(f"INVALID_INPUT: {error}")
    print(json.dumps(result,indent=2,allow_nan=False))
