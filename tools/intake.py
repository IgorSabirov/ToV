"""Intake never executes donor content. Run from the repository root."""
import argparse
import hashlib
import json
import re
from pathlib import Path, PurePosixPath
from urllib.parse import quote
from urllib.request import urlopen


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source_lines(data, keepends=False):
    """Split UTF-8 source on Unicode line boundaries without changing its bytes."""
    return data.decode('utf-8').splitlines(keepends=keepends)

def valid_path(value):
    return (isinstance(value, str) and bool(value) and '\\' not in value
            and not PurePosixPath(value).is_absolute()
            and all(part not in ('', '.', '..') for part in value.split('/')))


def download(repo, commit, path):
    if not re.fullmatch(r'[\w.-]+/[\w.-]+', repo) or not re.fullmatch('[a-f0-9]{40}', commit) or not valid_path(path):
        raise ValueError('Expected owner/repo, immutable Git SHA and repository-relative path')
    url = f'https://raw.githubusercontent.com/{repo}/{commit}/{quote(path)}'
    with urlopen(url, timeout=30) as response:
        data = response.read(8_000_001)
    if len(data) > 8_000_000:
        raise ValueError('Large inputs require an external versioned dataset with checksum')
    return data


def prepare(source_id, repo, commit, path, pr, out):
    if not re.fullmatch('SRC-[A-Za-z0-9-]+', source_id):
        raise ValueError('Invalid source ID')
    data = download(repo, commit, path)
    lines = len(source_lines(data))
    if not lines:
        raise ValueError('Empty source')
    sha = digest(data)
    existing = [json.loads(p.read_text()) for p in Path('provenance').glob('*/source.json')]
    duplicate = [s['id'] for s in existing if s['sha256'] == sha or (s['repository'], s['commit'], s['path']) == (repo, commit, path)]
    if source_id in {s['id'] for s in existing}:
        raise ValueError('Source ID already registered')
    target = out / source_id
    target.mkdir(parents=True, exist_ok=False)
    file = 'source.txt'
    (target / file).write_bytes(data)
    excerpt = dict(file=f'provenance/{source_id}/{file}', lines=[1, lines], sha256=sha)
    source = dict(id=source_id, repository=repo, commit=commit, path=path, pr=pr, sha256=sha,
                  line_count=lines, excerpts=[excerpt], admission='SOURCE_ONLY')
    allocation = dict(source=source_id, targets=[], state='PARTIAL', coverage=[dict(lines=[1,lines], targets=[])],
                      unallocated=f'Lines 1–{lines} await extraction and target review.', duplicates=duplicate)
    for name, record in [('source.json', source), ('allocation.json', allocation)]:
        (target / name).write_text(json.dumps(record, ensure_ascii=False, indent=2) + '\n')
    return target


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source_id')
    parser.add_argument('commit')
    parser.add_argument('path')
    parser.add_argument('--repo', default='IgorSabirov/vm-lab')
    parser.add_argument('--pr', type=int)
    parser.add_argument('--out', type=Path, default=Path('build/intake'))
    print(prepare(**vars(parser.parse_args())))
