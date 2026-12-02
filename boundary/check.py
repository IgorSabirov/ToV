"""Recompute the five finite boundary schemes and lock them to data/presets.json."""

from __future__ import annotations

import json
import math
from pathlib import Path

from model import analyze


ROOT = Path(__file__).resolve().parent


def main() -> None:
    presets = json.loads((ROOT / "data" / "presets.json").read_text(encoding="utf-8"))
    by_id = {item["id"]: item for item in presets}
    for item in presets:
        fresh = analyze(item["scheme"])
        stored = item["report"]
        if fresh["counts"] != stored["counts"]:
            raise SystemExit(f"{item['id']}: counts {fresh['counts']} != {stored['counts']}")
        if fresh["domains"] != stored["domains"]:
            raise SystemExit(f"{item['id']}: domains {fresh['domains']} != {stored['domains']}")
        if fresh["chain"] != stored["chain"]:
            raise SystemExit(f"{item['id']}: chain {fresh['chain']} != {stored['chain']}")
        if not math.isclose(fresh["excludedShare"], stored["excludedShare"], rel_tol=0, abs_tol=1e-12):
            raise SystemExit(f"{item['id']}: excluded share drifted")
        if fresh["totalChain"] != stored["totalChain"]:
            raise SystemExit(f"{item['id']}: totality drifted")
        if not fresh["pullAgrees"] or not fresh["implicationHolds"]:
            raise SystemExit(f"{item['id']}: pull or implication failed")
        stored_alpha = {row["id"]: row for row in stored["alphas"]}
        for row in fresh["alphas"]:
            previous = stored_alpha[row["id"]]
            for key in ("alive", "sameMark", "sameState", "localJoin", "inDomain", "omega"):
                if row[key] != previous[key]:
                    raise SystemExit(f"{item['id']} {row['id']}: {key} {row[key]} != {previous[key]}")

    label = analyze(by_id["label"]["scheme"])
    foreign = analyze(by_id["foreign"]["scheme"])
    diagonal = analyze(by_id["diagonal"]["scheme"])
    dead = analyze(by_id["deadend"]["scheme"])
    total = analyze(by_id["total"]["scheme"])

    # (c) without (b): the chain returns the same mark, not the same state.
    assert label["counts"] == {"alive": 1, "sameMark": 1, "sameState": 0, "total": 2}
    assert label["chain"] == [[False, True], [False, False]]
    # (a) without (c): same path, a different mark.
    assert foreign["counts"]["alive"] == 1 and foreign["counts"]["sameMark"] == 0
    # (b): s1 maps back to the same state.
    assert diagonal["counts"]["sameState"] == 1
    assert diagonal["chain"] == [[True, False], [False, False]]
    # Backward pull cuts the dead branch. Local compatibility is not enough.
    assert dead["domains"] == {"D1": ["a1"], "D2": ["v1"], "D3": ["m1"], "D4": ["s1"]}
    dead_alpha = {row["id"]: row for row in dead["alphas"]}
    assert dead_alpha["a2"]["localJoin"] and not dead_alpha["a2"]["inDomain"]
    assert not dead_alpha["a2"]["alive"]
    # A total chain makes (a) true and statistically empty.
    assert total["totalChain"] and total["excludedShare"] == 0
    assert total["counts"]["alive"] == total["counts"]["total"]
    assert total["cutByLaw"] == 0

    ruled = analyze(by_id["law"]["scheme"])
    # Four transitions reach α2. The diagonal law refuses that pair.
    assert ruled["chain"] == [[False, True], [False, False]]
    assert ruled["counts"] == {"alive": 0, "sameMark": 0, "sameState": 0, "total": 2}
    assert ruled["cutByLaw"] == 1
    print("boundary chain: schemes agree, and the law is not a fifth transition")


if __name__ == "__main__":
    main()
