"""Run the ring calculation and its controls against the canonical R130 reference."""
import argparse
import json

from controls import additional_controls
from model import calculate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    args = parser.parse_args()
    data = calculate()
    controls = additional_controls()
    checks = data.pop('checks')
    checks['native_budget'] = controls['first_native_step']['released_h'] == 2
    checks['native_gap_threshold'] = controls['first_native_step']['uniform_exclusion_for_kappa_over_h_at_least'] == '1/8'
    checks['probe_origin'] = controls['shift']['mean_delta_V_over_h_at_plus_half'] == '1/36'
    print(json.dumps(dict(profile=args.profile, assertions=checks, dependencies=data['runtime'],
                          primary=data, controls=controls), ensure_ascii=False, indent=2))
    return all(checks.values())


if __name__ == '__main__':
    raise SystemExit(0 if main() else 1)
