"""Analytic forecast using the two exact material contrasts; no ray readings."""
from fractions import Fraction
from math import cos, sqrt
import json


def forecast(case_chi):
    areas = {}
    for label, chi in case_chi.items():
        singlet = chi / 2
        areas[label] = {}
        for channel, brightness in (("singlet", singlet), ("triplet", 1-singlet), ("off", 0)):
            areas[label][channel] = dict(source=str(brightness), front=1.0,
                                         back=cos(sqrt(float(brightness)/2))**2)
    return dict(cases=areas, contrast_B_minus_A={k:areas["B"][k]["back"]-areas["A"][k]["back"]
                 for k in areas["A"]}, area_abs_tolerance=2e-9, contrast_abs_tolerance=4e-9)


if __name__ == "__main__":
    print(json.dumps(forecast(dict(A=Fraction(288,625), B=Fraction(5177376,9765625))), indent=2))
