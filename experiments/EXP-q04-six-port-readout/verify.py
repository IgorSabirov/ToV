"""Verify the two published experiments, including the stored frame logs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def read(path):
    return json.loads((ROOT / path).read_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), default='fast')
    profile = parser.parse_args().profile
    sources = read('sources.json')
    checks = {}
    for source in sources:
        members = source['members']
        checks[source['archive']] = all(
            hashlib.sha256((ROOT / m['path']).read_bytes()).hexdigest() == m['sha256']
            and (ROOT / m['path']).stat().st_size == m['bytes'] for m in members
        )

    runs = read('memory/data/one_through_six.json')
    checks['all_sizes_and_masks'] = all(
        len(runs[str(n)]) == 2**n and all(v['ok'] for v in runs[str(n)].values())
        for n in range(1, 7)
    )
    mask_runs = read('actuator/data/blind.json')
    checks['cargo_release'] = len(mask_runs) == 64 and all(
        v['cargo_releases_on_D'] == ([2] if mask == '111111' else [])
        and v['retained'] for mask, v in mask_runs.items()
    )
    wired = read('actuator/data/early_hardware.json')
    checks['false_releases'] = sum(
        v['cargo_first_off'] is not None for mask, v in wired.items() if mask != '111111'
    ) == 56
    delayed = read('actuator/data/delayed.json')
    checks['delayed_false_opening'] = (
        delayed['101111']['early']['first_out'] == [49]
        and delayed['101111']['early']['first_read_F'] is None
        and delayed['111111']['early']['first_read_F'] == 127
    )
    if profile == 'deep':
        with TemporaryDirectory() as tmp:
            for name, entry in [('memory', 'experiment.py'), ('actuator', 'check.py')]:
                out = Path(tmp) / name
                subprocess.run([sys.executable, '-B', str(ROOT / name / entry), '--out', str(out)],
                               check=True, stdout=sys.stderr)
                original = ROOT / name / 'data'
                checks[name + '_exact_replay'] = (
                    {p.name for p in out.iterdir()} == {p.name for p in original.iterdir()}
                    and all((out / p.name).read_bytes() == p.read_bytes() for p in original.iterdir())
                )

    print(json.dumps({'assertions': checks, 'profile': profile,
                      'archive_members': sum(len(s['members']) for s in sources),
                      'dependencies': {'python': sys.version.split()[0]}}, ensure_ascii=False))
    return 0 if all(checks.values()) else 1


if __name__ == '__main__':
    sys.exit(main())
