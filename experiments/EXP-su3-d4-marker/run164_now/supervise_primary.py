"""Supervise the frozen primary driver. No modifications to the registered kernel or runner."""
from datetime import datetime, timezone
from pathlib import Path
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PILOT = BASE / 'pilot164'
RUN = PILOT / 'primary_run'
SEEDS = range(13501, 13505)
TARGET = 2048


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
    try:
        main()
    except Exception as error:
        record('supervisor_error', detail=repr(error))
        raise
