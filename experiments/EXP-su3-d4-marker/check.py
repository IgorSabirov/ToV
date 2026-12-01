"""Reproduce the #165 exact graph controls without opening any field data."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "marker165"))
from closure_audit import run_audit
from graph_test import check_three, family, graph, registration
from markov_control import run as markov_control


def check(profile):
    words = registration()["words"]
    a, b = [tuple(map(int, words[key])) for key in ("A", "B")]
    check_three(a, b)
    first, second = graph(a), graph(b)
    signed = Fraction(first["k4_one_line"]) - Fraction(second["k4_one_line"])
    pooled = "k4_after_averaging_colour_and_orientation"
    assertions = {
        "three_site_tables_at_576_offset_pairs": len(a) == len(b) == 24,
        "monochromatic_six_counts": [first["h6_count"], second["h6_count"]] == [4, 0],
        "adjacent_singleton_pairs": [first["adjacent_singleton_domain_pairs"], second["adjacent_singleton_domain_pairs"]] == [4, 2],
        "signed_cumulant_difference": signed == Fraction(1, 12),
        "symmetrized_cumulant_difference": Fraction(first[pooled]) - Fraction(second[pooled]) == signed,
    }
    results = {"A": first, "B": second}
    # Only the two pinned JSON inputs are opened by the retrospective audit.
    closure = run_audit()
    encoded = json.dumps(closure, indent=2, default=str) + "\n"
    reference = Path(__file__).resolve().parent / "marker165" / "closure_audit.json"
    assertions["closure_replays_exactly"] = encoded == reference.read_text()
    results["closure"] = json.loads(encoded)
    if profile == "deep":
        sweep = family(a, b)
        chain = markov_control()
        assertions.update({
            "family_size": (sweep["raw_words"], sweep["dihedral_representatives"], sweep["distinct_three_decks"]) == (4096, 102, 96),
            "independent_orderings": sweep["pairs_excluding_development"] == {"concordant": 1, "h_tie_only": 2, "same_both": 2},
            "markov_counterexample": chain == {"1/3": {"H6": "1/243", "K4": "0"}, "2/3": {"H6": "32/243", "K4": "-1/216"}},
        })
        results.update(family=sweep, markov=chain)
    return {"assertions": assertions, "results": results, "dependencies": {}, "scope": "Rings and existing calibration H6 aggregates only. Held-out fields were never opened."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", choices=("fast", "deep"), required=True)
    report = check(parser.parse_args().profile)
    print(json.dumps(report, indent=2))
    sys.exit(0 if all(report["assertions"].values()) else 1)
