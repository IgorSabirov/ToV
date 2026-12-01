"""Create exchange and visibility forecasts from one-particle calibrations."""
import cmath
import json
import math
import sys
from pathlib import Path

EXPS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXPS / "EXP-q06-native-radius"))
import freeze

add, meter = freeze.add, freeze.meter
# L, second site, number of F, instantaneous and delayed hits, final exchange
PREPS = {
    "C4_exchange": (4, 2, 4, 8, 0, True),
    "C6_exchange": (6, 3, 6, 0, 6, True),
    "C6_double": (6, 3, 12, 0, 12, False),
    "C6_near": (6, 2, 12, 12, 0, False),
    "C8_exchange": (8, 4, 8, 0, 0, True),
    "C8_double": (8, 4, 16, 0, 0, False),
    "C8_near": (8, 3, 16, 0, 8, False),
}


def forecasts():
    for label, (length, second, steps, instant, delayed, exchange) in PREPS.items():
        traces = [freeze.history(length, i, steps) for i in (0, second)]
        assert [path[-1] for path in traces] == ([second,0] if exchange else [0,second])
        for case, (g,p,q) in meter.cases():
            u,v = [math.prod(p if j == 0 else q for j in path) for path in traces]
            vac = freeze.probs(g)
            if exchange:
                x,y = freeze.probs(g*(u+v)/2), freeze.probs(1j*g*(v-u)/2)
                controls = {"vac":vac, "X":x, "Y":y}
                b = (meter.amplitude(x)**2+meter.amplitude(y)**2)/meter.amplitude(vac)
            else:
                first, other = freeze.probs(g*u), freeze.probs(g*v)
                controls = {"vac":vac, "first":first, "second":other}
                b = meter.amplitude(first)*meter.amplitude(other)/meter.amplitude(vac)
            factor = cmath.exp(1j*math.pi*(instant/8+delayed/6))
            yield dict(prep=label,case=case,controls=controls,baseline=meter.encode(b),
                       clean=meter.encode(b*factor),fock=meter.encode(-b if exchange else b))


if __name__ == "__main__":
    for row in forecasts():
        print(json.dumps(row,separators=(",",":")))
