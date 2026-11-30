"""Compare the printed ADD topology with two reconstructions of the local guard."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import tempfile
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
EXTRACTOR = HERE.parent / 'EXP-add-contact-law' / 'inspect_figure16.py'
DIGEST = hashlib.sha256


def primary_input(spec, folder):
    override = os.environ.get(spec['env'])
    if override:
        path = Path(override)
    else:
        path = folder / spec['filename']
        with urlopen(spec['url'], timeout=90) as stream, path.open('wb') as output:
            shutil.copyfileobj(stream, output)
    if DIGEST(path.read_bytes()).hexdigest() != spec['sha256']:
        raise ValueError(f"Source hash mismatch for {spec['filename']}")
    return path


def run(profile):
    fixture = json.loads((HERE / 'samples.json').read_text())
    expected = fixture['samples']
    observed = expected
    checks = {}
    dependencies = {}
    if profile == 'deep':
        import PIL
        import pymupdf
        dependencies.update(Pillow=PIL.__version__, PyMuPDF=pymupdf.VersionBind)
        extract = runpy.run_path(str(EXTRACTOR))
        with tempfile.TemporaryDirectory() as tmp:
            archive, thesis = (primary_input(spec, Path(tmp)) for spec in fixture['sources'])
            observed = dict(arxiv=extract['inspect'](archive),
                            thesis=extract['thesis_panel'](thesis, include_rows=True))
        checks['fresh_extraction_matches_pinned_samples'] = observed == expected

    panel = observed['thesis']
    rows = {y: [color for length, color in runs for _ in range(length)]
            for y, runs in panel['scanlines'].items()}
    boundaries = {y: {i for i, color in enumerate(row) if color == '000000'}
                  for y, row in rows.items()}
    midpoints = set(range(10, 1280, 20))
    added, lost = boundaries['30'] - midpoints, midpoints - boundaries['30']
    positions = (820, 830, 835, 840, 845, 850, 860)
    sequence = [rows['30'][i] for i in positions]
    jpeg = observed['arxiv']['RGB']
    rgb_distance = max(max(abs(a-b) for a,b in zip(bytes.fromhex(pixel),jpeg[str(i)]))
                       for i,pixel in zip(positions,sequence))
    model = runpy.run_path(str(HERE.parent / 'EXP-add-contact-law' / 'check.py'))
    w = (0, 1, 16, 32, 0, 0)
    outcomes = [model['three_lane'](w, padding) for padding in (0, 1)]
    lengths = [len(state) for state, valid in outcomes]
    checks.update(opaque_source=panel['opaque'],
        boundaries=all(len(row) == 1280 for row in rows.values())
            and boundaries['10'] == set(range(0, 1280, 20)) and added == {100,840} and lost == {10},
        local_pattern=sequence == ['505050','000000','00dd82','000000','0082dd','000000','505050'],
        jpeg_and_lossless=rgb_distance <= 42,
        guard_control=lengths == [5,6] and all(valid for state, valid in outcomes))
    print(json.dumps(dict(assertions=checks, profile=profile, original_files_read=profile=='deep',
        source_files=[{'url':s['url'],'sha256':s['sha256']} for s in fixture['sources']],
        arxiv_panel_sha256=observed['arxiv']['figure_sha256'], thesis_rgb_sha256=panel['rgb_sha256'],
        row_boundaries={y:len(b) for y,b in boundaries.items()}, added=sorted(added), lost=sorted(lost),
        local_rgb=sequence, max_local_jpeg_channel_distance=rgb_distance, guard_lengths=lengths,
        phase_identified=False, guard_identified=False, dependencies=dependencies),indent=2))
    return all(checks.values())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    raise SystemExit(0 if run(parser.parse_args().profile) else 1)
