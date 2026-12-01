"""Replay the BH1 receiver experiments and verify their distributed research inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STAGES = ROOT / 'stages'
LAST = STAGES / 'source-delivery-preserved-companion'


def execute(directory, args):
    return subprocess.check_output(args, cwd=directory)


def compare(directory, args, expected):
    observed = execute(directory, args)
    if observed != (directory / expected).read_bytes():
        raise ValueError(f'{directory.name}/{expected} does not match the replay')


def validate_sources():
    sources = json.loads((ROOT / 'sources.json').read_bytes())
    count = 0
    for source in sources:
        for name, original in source['files'].items():
            path = ROOT / source['directory'] / name
            expected = source.get('public_link_edits_sha256', {}).get(name, original)
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f'Unexpected research input: {path.relative_to(ROOT)}')
            count += 1
    return count


def run(profile):
    assertions = {}
    imported_files = validate_sources()
    assertions['source_files_match_manifest'] = True
    execute(LAST, [sys.executable, 'verify_all.py'])
    assertions['six_source_and_companion_journals_reproduced'] = True
    named = json.loads((LAST / 'local-release-results.json').read_bytes())
    if profile == 'deep':
        replays = {
            'hc-port-test': 'check.py', 'a2-edge-control': 'check.py',
            'a2-transverse-path': 'check.py', 'hc-operation-search': 'check.py',
            'channel-input-and-continuation': 'verify.py', 'common-seam-routing': 'check.py',
            'native-seam-and-add-receiver': 'experiment.py'
        }
        for stage, script in replays.items():
            compare(STAGES / stage, [sys.executable, script], 'result.json')
            assertions[stage] = True
        compare(STAGES / 'independent-receiver-check', ['node', 'verify.mjs', 'observations-original.json'], 'verified.json')
        assertions['independent_javascript_receiver'] = True
        blind = STAGES / 'blind-material-port-readout'
        execute(blind, [sys.executable, 'trial.py', 'verify', 'evidence'])
        execute(blind, [sys.executable, 'tamper_test.py', 'evidence'])
        assertions['blind_evidence_and_tamper_controls'] = True
        compare(ROOT / 'clock-99', [sys.executable, 'BH1-99-check.py'], 'new-results.json')
        compare(ROOT / 'clock-99', [sys.executable, 'BH1-99-check.py', '--background', 'output_background.tsv'], 'full-results.json')
        assertions['clock_99_and_archived_background'] = True
    example = named['runs']['8']
    intervention = {mode: example[mode]['at_arrival'] for mode in
                    ('on', 'at_hit_source_off', 'at_hit_signal_off', 'new_inlet_off')}
    return dict(profile=profile, assertions=assertions, source_members=imported_files,
                compared_runs=named['compared_runs'], compared_cuts=named['compared_cuts'],
                simultaneous_readouts_n8=intervention, dependencies={'python':platform.python_version()},
                range_checked=[5, 64], native_transverse_geometry_established=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=('fast', 'deep'), required=True)
    print(json.dumps(run(parser.parse_args().profile), indent=2, ensure_ascii=False))
