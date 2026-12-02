"""Finite relational boundary chain.

Composition uses the standard order: (S ∘ R)(x, z) iff there is a y with
(x, y) in R and (y, z) in S. The typed chain is therefore

    R_chain = R_SI ∘ R_MS ∘ R_VM ∘ R_IV ⊆ X_I × X_I

A boundary condition is a relation of admissible pairs between two channels.
It constrains realizations; it is not a map that produces the next level.

The initial and final I-boundary roles are distinct. The finite schema uses
one carrier X_I for both roles, but alpha and omega are separate points unless
the diagonal return criterion is independently satisfied.
"""

from __future__ import annotations

REL_ORDER = ("IV", "VM", "MS", "SI")
REL_ENDS = {"IV": ("I", "V"), "VM": ("V", "M"), "MS": ("M", "S"), "SI": ("S", "I")}


def _has(rel: list[str], left: str, right: str) -> bool:
    return f"{left}|{right}" in rel


def _domain(rel: list[str], domain: list[dict], codomain: list[dict]) -> list[str]:
    return [
        a["id"]
        for a in domain
        if any(_has(rel, a["id"], b["id"]) for b in codomain)
    ]


def _preimage(rel: list[str], domain: list[dict], target: set[str]) -> list[str]:
    found = []
    for atom in domain:
        for key in rel:
            left, right = key.split("|", 1)
            if left == atom["id"] and right in target:
                found.append(atom["id"])
                break
    return found


def _witness(scheme: dict, alpha_id: str, target_id: str) -> bool:
    spaces = scheme["spaces"]
    rels = scheme["rels"]
    for vacuum in spaces["V"]:
        if not _has(rels["IV"], alpha_id, vacuum["id"]):
            continue
        for matter in spaces["M"]:
            if not _has(rels["VM"], vacuum["id"], matter["id"]):
                continue
            for substance in spaces["S"]:
                if not _has(rels["MS"], matter["id"], substance["id"]):
                    continue
                if _has(rels["SI"], substance["id"], target_id):
                    return True
    return False


def analyze(scheme: dict) -> dict:
    spaces = scheme["spaces"]
    rels = scheme["rels"]
    eye, vacuum, matter, substance = spaces["I"], spaces["V"], spaces["M"], spaces["S"]

    d4 = _domain(rels["SI"], substance, eye)
    d3 = _preimage(rels["MS"], matter, set(d4))
    d2 = _preimage(rels["VM"], vacuum, set(d3))
    d1 = _preimage(rels["IV"], eye, set(d2))
    d1_set = set(d1)
    dom_vm = set(_domain(rels["VM"], vacuum, matter))

    chain = [
        [_witness(scheme, row["id"], col["id"]) for col in eye]
        for row in eye
    ]
    law = set(scheme["law"]) if isinstance(scheme.get("law"), list) else {
        f"{a['id']}|{b['id']}" for a in eye for b in eye
    }
    realized = [
        [bit and f"{row['id']}|{col['id']}" in law for col, bit in zip(eye, row_bits)]
        for row, row_bits in zip(eye, chain)
    ]
    cut = sum(
        1
        for row_bits, kept in zip(chain, realized)
        for bit, stay in zip(row_bits, kept)
        if bit and not stay
    )
    alphas = []
    for index, alpha in enumerate(eye):
        admitted = [atom["name"] for atom, bit in zip(eye, chain[index]) if bit]
        omega = [atom["name"] for atom, bit in zip(eye, realized[index]) if bit]
        image = [atom for atom in vacuum if _has(rels["IV"], alpha["id"], atom["id"])]
        alphas.append(
            {
                "id": alpha["id"],
                "name": alpha["name"],
                "alive": bool(omega),
                "sameMark": any(
                    atom["mark"] == alpha["mark"] for atom, bit in zip(eye, realized[index]) if bit
                ),
                "sameState": realized[index][index],
                "localJoin": any(atom["id"] in dom_vm for atom in image),
                "inDomain": alpha["id"] in d1_set,
                "omega": omega,
                "admitted": admitted,
            }
        )

    excluded_pairs = 0
    possible_pairs = 0
    for rel_id in REL_ORDER:
        left_name, right_name = REL_ENDS[rel_id]
        left, right = spaces[left_name], spaces[right_name]
        possible = len(left) * len(right)
        left_ids = {atom["id"] for atom in left}
        right_ids = {atom["id"] for atom in right}
        pairs = sum(
            1
            for key in rels[rel_id]
            if key.split("|", 1)[0] in left_ids and key.split("|", 1)[1] in right_ids
        )
        excluded_pairs += possible - pairs
        possible_pairs += possible

    dom_chain = [atom["id"] for atom, row in zip(eye, chain) if any(row)]
    return {
        "alphas": alphas,
        "domains": {"D1": d1, "D2": d2, "D3": d3, "D4": d4},
        "chain": chain,
        "cutByLaw": cut,
        "excludedShare": 0 if possible_pairs == 0 else excluded_pairs / possible_pairs,
        "totalChain": all(
            _density_excluded(scheme, rel_id) == 0 and _possible(scheme, rel_id) > 0
            for rel_id in REL_ORDER
        ),
        "counts": {
            "alive": sum(item["alive"] for item in alphas),
            "sameMark": sum(item["sameMark"] for item in alphas),
            "sameState": sum(item["sameState"] for item in alphas),
            "total": len(alphas),
        },
        "pullAgrees": set(dom_chain) == set(d1) and len(dom_chain) == len(d1),
        "implicationHolds": all(
            (not item["sameState"] or item["sameMark"])
            and (not item["sameState"] or item["alive"])
            and (not item["sameMark"] or item["alive"])
            for item in alphas
        ),
    }


def _possible(scheme: dict, rel_id: str) -> int:
    left_name, right_name = REL_ENDS[rel_id]
    return len(scheme["spaces"][left_name]) * len(scheme["spaces"][right_name])


def _density_excluded(scheme: dict, rel_id: str) -> float:
    possible = _possible(scheme, rel_id)
    if possible == 0:
        return 0
    left_name, right_name = REL_ENDS[rel_id]
    left_ids = {atom["id"] for atom in scheme["spaces"][left_name]}
    right_ids = {atom["id"] for atom in scheme["spaces"][right_name]}
    pairs = sum(
        1
        for key in scheme["rels"][rel_id]
        if key.split("|", 1)[0] in left_ids and key.split("|", 1)[1] in right_ids
    )
    return (possible - pairs) / possible
