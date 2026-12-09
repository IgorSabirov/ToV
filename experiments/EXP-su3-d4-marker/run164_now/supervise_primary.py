"""Supervise the frozen primary driver. No modifications to the registered kernel or runner."""
from datetime import datetime, timezone
from pathlib import Path
import argparse
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import time
from uuid import UUID

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PILOT = BASE / 'pilot164'
RUN = PILOT / 'primary_run'
SEEDS = range(13501, 13505)
TARGET = 2048


def use_store(mount, identifier):
    """Select an existing job on a separately mounted filesystem, never create a job."""
    global HERE, BASE, PILOT, RUN
    mount = mount.resolve(strict=True)
    key = str(UUID(identifier))
    if not mount.is_mount() or mount == Path('/') or os.stat(mount).st_dev == os.stat(BASE).st_dev:
        raise ValueError("Recovery requires a separate mounted volume")
    root = mount / key
    if root.resolve(strict=True) != root:
        raise ValueError("Job directory must reside on the requested volume")
    marker = root / 'store-id'
    run = root / 'pilot164' / 'primary_run'
    log = root / 'run164_now'
    for path in (marker, run, run / 'active.lock', log, root / 'pilot164' / 'primary.py'):
        if path.resolve(strict=True) != path or path.stat().st_dev != mount.stat().st_dev:
            raise ValueError(f"Unexpected store path: {path}")
    if marker.read_text().strip() != key:
        raise ValueError("Store identity mismatch")
    HERE, BASE, PILOT, RUN = log, root, root / 'pilot164', run


def record(event, **details):
    data = dict(time=datetime.now(timezone.utc).isoformat(), event=event, **details)
    with (HERE / 'supervisor.jsonl').open('a') as log:
        log.write(json.dumps(data) + '\n')
        log.flush()
        os.fsync(log.fileno())


def verify():
    cycles = []
    for seed in SEEDS:
        folder = RUN / str(seed)
        files = sorted(folder.glob('sample-*.json'))
        if not files or len(files) > TARGET // 8:
            raise ValueError(f'Unexpected number of records for {seed}')
        for index, path in enumerate(files, 1):
            row = json.loads(path.read_text())
            cycle = 8 * index
            if (path.name, row['seed'], row['cycle'], row['sweep'], row['role'],
                row['geometry'], row['beta']) != (f'sample-{cycle:05}.json', seed, cycle,
                cycle, 'calibration', [8, 48, 48, 48], 6.06239):
                raise ValueError(f'Invalid record {path}')
        state = row['state']
        if len(state) != 4 or not any(state) or not all(type(n) is int and 0 <= n < 2**64 for n in state):
            raise ValueError(f'Invalid RNG state for {seed}')
        u = np.load(folder / f'links-{cycle:05}.npy', mmap_mode='r', allow_pickle=False)
        if hashlib.sha256(memoryview(u).cast('B')).hexdigest() != row['source_sha256']:
            raise ValueError(f'Invalid checkpoint for {seed} at {cycle}')
        cycles.append(cycle)
    return cycles


def main():
    with (HERE / 'supervisor.lock').open('a') as guard:
        try:
            fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return
        record('supervisor_started')
        child = None
        previous_attempt = None
        last_heartbeat = 0
        with (RUN / 'active.lock').open('r') as lock, (HERE / 'primary.log').open('ab') as output:
            while True:
                if child is not None:
                    code = child.poll()
                    if code is not None:
                        record('driver_exited', returncode=code)
                        child = None
                if time.monotonic() - last_heartbeat >= 60:
                    record('heartbeat', saved=[len(list((RUN / str(s)).glob('sample-*.json'))) for s in SEEDS])
                    last_heartbeat = time.monotonic()
                if child is None:
                    try:
                        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        time.sleep(10)
                        continue
                    try:
                        cycles = verify()
                    finally:
                        fcntl.flock(lock, fcntl.LOCK_UN)
                    if min(cycles) == TARGET:
                        record('target_verified', cycles=cycles)
                        return
                    if previous_attempt == cycles:
                        raise RuntimeError(f'Repeated exit without a committed block at {cycles}; inspect primary.log')
                    previous_attempt = cycles
                    record('restart_from_verified_checkpoints', cycles=cycles)
                    # The driver obtains its own nonblocking exclusive flock before any field updates.
                    child = subprocess.Popen([sys.executable, '-u', str(PILOT / 'primary.py'),
                                              '--target', str(TARGET)], cwd=BASE,
                                             env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'),
                                             stdout=output, stderr=subprocess.STDOUT)
                time.sleep(10)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--mount', type=Path)
    parser.add_argument('--store-id')
    parser.add_argument('--check', action='store_true', help='verify checkpoint files without starting the driver')
    args = parser.parse_args()
    if args.mount is None or args.store_id is None:
        parser.error("Supply the existing shared --mount and --store-id; the local workspace is not a recovery store")
    use_store(args.mount, args.store_id)
    if args.check:
        with (RUN / 'active.lock').open('r') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            print(json.dumps(dict(zip(SEEDS, verify()))))
        sys.exit(0)
    try:
        main()
    except Exception as error:
        record('supervisor_error', detail=repr(error))
        raise

