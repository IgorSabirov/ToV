"""Replay each experiment and compare its entire stdout against the accompanying journal."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    files = (
        ('experiment.py', 'results.json'),
        ('independent.py', 'independent-results.json'),
        ('nonabsorbing.py', 'nonabsorbing-results.json'),
        ('independent_preserved.py', 'independent-preserved-results.json'),
        ('local_release.py', 'local-release-results.json'),
        ('neighbour_control.py', 'neighbour-control-results.json'),
    )
    for script, journal in files:
        output = subprocess.check_output([sys.executable, str(root / script)], cwd=root)
        if output != (root / journal).read_bytes():
            raise SystemExit(f'Mismatch: {journal}')
        print(f'OK {journal}', flush=True)


if __name__ == '__main__':
    main()
