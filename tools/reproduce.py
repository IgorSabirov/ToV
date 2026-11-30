"""Execute one registered protocol at the checked-out revision and preserve its output."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import subprocess
import sys
import uuid

from intake import digest, valid_path


def now():
    return datetime.now(timezone.utc)


def run_experiment(experiment, profile, out):
    protocols = {p.parent.name: p for p in Path('experiments').glob('EXP-*/protocol.json')}
    if experiment not in protocols:
        raise ValueError(f'Unknown experiment {experiment}')
    protocol = protocols[experiment]
    spec = json.loads(protocol.read_text())
    if profile not in spec['profiles']:
        raise ValueError('Unknown profile')
    entry = protocol.parent / spec['entry']
    files = [protocol, entry, Path(__file__).resolve().relative_to(Path.cwd()), Path('tools/intake.py')]
    extra = spec.get('code_paths', []) + spec.get('data_paths', [])
    if not all(valid_path(p) for p in extra):
        raise ValueError('Invalid experiment input path')
    files += [Path(p) for p in spec.get('code_paths', [])]
    data_files = [Path(p) for p in spec.get('data_paths', [])]
    commit = subprocess.check_output(['git','rev-parse','HEAD'], text=True).strip()
    for file in files + data_files:
        committed = subprocess.check_output(['git','show',f'{commit}:{file}'])
        if committed != file.read_bytes():
            raise ValueError(f'Commit the exact research inputs before running: {file}')
    dirty = bool(subprocess.check_output(['git','status','--porcelain']))
    start = now()
    run_id = f'RUN-{start:%Y%m%d}-{uuid.uuid4().hex[:12]}'
    folder = out / run_id
    folder.mkdir(parents=True, exist_ok=False)
    args = [sys.executable, str(entry), '--profile', profile]
    report = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    end = now()
    outputs = []
    for file, data in [('stdout.txt', report.stdout), ('stderr.txt', report.stderr)]:
        (folder/file).write_bytes(data)
        outputs.append(dict(path=file,sha256=digest(data)))
    try:
        diagnostics = json.loads(report.stdout)
        checks = diagnostics['assertions']
        valid = isinstance(checks, dict) and bool(checks) and all(x is True for x in checks.values())
    except (KeyError, ValueError, TypeError):
        diagnostics, valid = {'assertions':{}}, False
    passed = report.returncode == 0 and valid
    manifest = dict(run_id=run_id, experiment_id=experiment, experiment_version=spec['version'],
        status='passed' if passed else 'failed',
        source=dict(repository='IgorSabirov/ToV', commit=commit, dirty_worktree=dirty,
                    code_files=[dict(path=str(f), sha256=digest(f.read_bytes())) for f in files]),
        inputs=dict(config_sha256=digest(protocol.read_bytes()),config_path=str(protocol),
                    data=[dict(path=str(f), sha256=digest(f.read_bytes())) for f in data_files]),
        environment=dict(os=platform.platform(),python=platform.python_version(),hardware=platform.machine(),
                         dependencies=diagnostics.get('dependencies', {})),
        execution=dict(command=' '.join(args),profile=profile,seeds=[],started_at_utc=start.isoformat(),
                       finished_at_utc=end.isoformat(),exit_code=report.returncode,
                       outcome='EXECUTION_PASS' if report.returncode == 0 else 'EXECUTION_FAIL'),
        diagnostics=dict(numerical='NUMERICAL_VALIDATION_PASS' if valid else 'NUMERICAL_VALIDATION_FAIL',details=diagnostics),
        outputs=outputs, conclusion=dict(bounded_result=spec['criterion'] if passed else 'Protocol failed. Inspect diagnostics and stderr.',
            scientific_status_change='none',non_conclusions=[spec['limit']],next_test=spec.get('next_test', 'Independent implementation of named-state dynamics.')))
    (folder/'manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    print(folder)
    return passed


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('experiment')
    parser.add_argument('--profile', choices=['fast','deep'], default='fast')
    parser.add_argument('--out', type=Path, default=Path('build/runs'))
    raise SystemExit(0 if run_experiment(**vars(parser.parse_args())) else 1)
