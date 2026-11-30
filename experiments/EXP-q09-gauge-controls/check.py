"""Produce the Q09 controls consumed by Q10."""
import argparse
import json

import numpy as np
import scipy

import ring
import sheets


def main(profile):
    ring_data, ring_diag, ring_checks = ring.measure(profile)
    sheet_data, sheet_diag, sheet_checks = sheets.measure()
    direction = dict(producer='Q-09', recipient='Q10', interface='IF-Q09-Q10-GAUGE')
    assertions = {k: bool(v) for k, v in (ring_checks | sheet_checks).items()}
    report = dict(assertions=assertions, dependencies={'numpy':np.__version__, 'scipy':scipy.__version__},
                  outputs={'q09_fixed_measure': direction | ring_data, 'q09_centre_flux': direction | sheet_data},
                  diagnostics={'ring':ring_diag, 'sheets':sheet_diag})
    print(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False))
    return all(assertions.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
