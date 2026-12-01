"""One time-bounded segment of the registered ToV #164 four-chain calibration."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'pilot164'))
from driver import atomic_json, digest, filehash, SEEDS, row_path
from primary import BETA, GEOMETRY, DEST, one_block
import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = 2048
STATE = DEST / 'handoff.json'


def progress():
    return [len(list((DEST / str(s)).glob('sample-*.json'))) * 8 for s in SEEDS]


def check():
    totals = progress()
    if max(totals)-min(totals)>8 or any(v < 72 or v > TARGET for v in totals):
        raise ValueError(f'Unexpected checkpoint positions: {totals}')
    histories = {}
    for seed, last in zip(SEEDS, totals):
        folder = DEST / str(seed)
        history = hashlib.sha256()
        for cycle in range(8, last + 1, 8):
            source = row_path(folder, cycle).read_bytes()
            r = json.loads(source)
            assert (r['seed'],r['cycle'],r['sweep'],r['role'],r['beta'],r['geometry']) == (seed,cycle,cycle,'calibration',BETA,list(GEOMETRY))
            assert len(r['state']) == 4 and any(r['state']) and all(type(n)==int and 0<=n<2**64 for n in r['state'])
            history.update(hashlib.sha256(source).digest())
        u = np.load(folder / f'links-{last:05}.npy', mmap_mode='r', allow_pickle=False)
        assert u.shape == (*GEOMETRY,4,3,3) and u.dtype==np.dtype('<c16') and u.flags.c_contiguous
        assert digest(u) == r['source_sha256']
        histories[seed] = {'cycle':last,'field_sha256':r['source_sha256'],'journal_sha256':history.hexdigest()}
    return histories


def bootstrap():
    # Deterministic reconstruction of the archived bytes. No replay is a new sample.
    if any(DEST.iterdir()):
        raise ValueError('Bootstrap requires an empty run directory')
    expected = json.loads((HERE / 'archive-hashes.json').read_text())
    for cycle in range(8,73,8):
        for seed in SEEDS:
            one_block(seed,cycle)
            r = json.loads(row_path(DEST/str(seed),cycle).read_text())
            ref = expected[str(seed)][str(cycle)]
            rng_hash = hashlib.sha256(np.asarray(r['state'],dtype='<u8').tobytes()).hexdigest()
            counts_hash = hashlib.sha256(json.dumps(r['counts_by_cut'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
            if [r['source_sha256'], rng_hash, counts_hash] != ref:
                raise RuntimeError(f"ARCHIVE_MISMATCH seed={seed} cycle={cycle} expected_field={ref[0]} actual_field={r['source_sha256']} rng_match={ref[1]==rng_hash} counts_match={ref[2]==counts_hash}")
            print('replay_verified',seed,cycle,flush=True)
    check()
    # Restore the same layout as the backed-up cycle-72 checkpoint. Replay rows
    # have fresh timings; the original archived journals remain the source of timings.
    for seed in SEEDS:
        (DEST/str(seed)/'links-00008.npy').unlink()


def final_report():
    from diagnostics import summary
    from strata import classify
    payload = dict(primary=summary(DEST,TARGET),strata=classify(DEST,TARGET),heldout_fields=0,provenance=check())
    atomic_json(HERE/'primary2048.json',payload)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bootstrap',action='store_true')
    parser.add_argument('--deadline',type=int,required=True)
    args=parser.parse_args()
    for f,sha in json.loads((BASE/'pilot164/primary_registration.json').read_text())['files'].items():
        if filehash(BASE/'pilot164'/f)!=sha:
            raise ValueError(f'Registered file mismatch: {f}')
    DEST.mkdir(exist_ok=True)
    if args.bootstrap:
        bootstrap()
    else:
        snapshot=json.loads(STATE.read_text())
        if snapshot != {str(k):v for k,v in check().items()}:
            raise ValueError('Restored journal or field differs from preceding segment')
    start=progress()
    print('verified_input',start,flush=True)
    stop=min(min(start)+256,TARGET)
    expired=False
    for cycle in range(min(start)+8,stop+1,8):
        for seed in SEEDS:
            if time.time() + 600 >= args.deadline:
                expired=True
                break
            one_block(seed,cycle)
            if seed==13501 and cycle==80:
                witness=json.loads((BASE/'pilot164/replay72to80.json').read_text())
                assert json.loads(row_path(DEST/str(seed),80).read_text())['source_sha256']==witness['raw_field_sha256']
        if expired:
            break
    positions=progress()
    if positions==start and min(positions)!=TARGET and not args.bootstrap:
        raise RuntimeError('No committed progress in this segment')
    atomic_json(STATE,check())
    complete=min(positions)==TARGET
    if complete:
        final_report()
    print('verified_output',positions,flush=True)
    (HERE/'status.txt').write_text('complete' if complete else 'continue')


if __name__=='__main__':
    main()
