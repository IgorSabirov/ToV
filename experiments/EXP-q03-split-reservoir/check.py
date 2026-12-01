"""Exact contact statistics on the continuing named R130 ring, including failed shots."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[2]
PULSE = runpy.run_path(str(ROOT / 'experiments/EXP-q03-split-pulse/check.py'))
DRIVE = json.loads(Path(__file__).with_name('drive.json').read_text())
REF = PULSE['REF']
LEFT, RIGHT = 4, 8  # a2 travels left, b2 travels right
SHOTS = ('none', 'left', 'right', 'both')
WINDOWS = DRIVE['window_lengths_F']
DELTAS = [Fraction(v) for v in DRIVE['delta']]


def weights(delta, contact):
    p = Fraction(DRIVE['p0'])
    l, r = p + delta/2, p - delta/2
    both = l*r if contact == 'independent' else 0
    values = dict(zip(SHOTS, [1-l-r+both, l-both, r-both, both], strict=True))
    assert min(values.values()) >= 0 and sum(values.values()) == 1
    return values


def reference(placement):
    initial = PULSE['prepare'](placement)
    u, v, w, next_w = (initial[i][0] for i in range(PULSE['SITE'], PULSE['SITE']+4))
    l, r = REF['left'](u), REF['right'](u)
    frame = PULSE['frame']
    split = [frame(l, r), frame(r, v), frame(v, w)]
    intact = [split[-1], frame(w, next_w)]
    states = [PULSE['forward'](initial)]
    for _ in range(max(WINDOWS)):
        states.append(PULSE['forward'](states[-1]))
    return states, {'intact': intact, 'split': split}


def carries_path(state, path):
    order = [v for v, _ in state]
    if path[0] not in order:
        return False
    i = order.index(path[0])
    return all(order[(i+j) % len(order)] == name for j, name in enumerate(path))


def contact_shot(states, path, start, shot):
    state = states[start]
    origin, dest = path[0], path[-1]
    launch_l, launch_r = int(shot in ('left','both')), int(shot in ('right','both'))
    got_l = got_r = 0
    ledger = []

    def failure(tick, reason):
        return dict(stop=tick, reason=reason, sizes=[len(states[tick]),len(state)], counts=ledger)

    if not carries_path(state, path):
        return failure(start, 'reference_path_changed')
    at = dict(state)
    if (launch_l and at[origin] & RIGHT) or (launch_r and at[dest] & LEFT):
        return failure(start, 'source_slot_occupied')
    if launch_l:
        state = PULSE['inject'](state, origin, RIGHT)
    if launch_r:
        state = PULSE['inject'](state, dest, LEFT)
    for tick in range(start+1, start+5):
        base = states[tick]
        state = PULSE['forward'](state)
        if REF['canonical'](base)[1] != REF['canonical'](state)[1]:
            return failure(tick, 'drive_changed_named_edges')
        baseline, driven = dict(base), dict(state)
        extra = {u: driven[u] ^ mask for u, mask in base if driven[u] != mask}
        if any(baseline[u] & bits or bits & ~(LEFT|RIGHT) for u,bits in extra.items()):
            return failure(tick, 'drive_changed_background_bits')
        if (sum(bool(x & RIGHT) for x in extra.values()) != launch_l-got_r
                or sum(bool(x & LEFT) for x in extra.values()) != launch_r-got_l):
            return failure(tick, 'extra_inventory_changed')
        if tick % 2:
            continue
        if not carries_path(base, path):
            return failure(tick, 'reference_path_changed')
        if any(v not in path for v in extra):
            return failure(tick, 'carrier_left_measured_path')
        if baseline[origin] & LEFT or baseline[dest] & RIGHT:
            return failure(tick, 'sink_would_remove_background')
        # Both counters observe actual arriving registers. Only these two slots are reset.
        got_l += int(bool(driven[origin] & LEFT))
        got_r += int(bool(driven[dest] & RIGHT))
        state = tuple((u, mask & ~LEFT if u == origin else mask & ~RIGHT if u == dest else mask)
                      for u, mask in state)
        stock = sum(((mask ^ baseline[u]) & (LEFT|RIGHT)).bit_count() for u, mask in state if u in path)
        q_l, q_r = launch_l-got_l, got_r-launch_r
        if q_l-q_r != stock:
            raise AssertionError('Measured storage and two measured contact counts disagree')
        ledger.append([q_l,q_r,stock])
    if not REF['equal'](state, states[start+4]):
        return failure(start+4, 'stored_carrier_at_period_end')
    return dict(counts=ledger)


def estimate(blocks, stop, delta, contact):
    prob = weights(delta, contact)
    total_l = total_r = Fraction(0)
    for start in range(0, stop, 4):
        for shot in SHOTS:
            result = blocks[start//4][shot]
            if prob[shot]:
                assert 'stop' not in result
                q_l, q_r, _ = result['counts'][-1]
                total_l += prob[shot]*q_l
                total_r += prob[shot]*q_r
    return [str(total_l/stop), str(total_r/stop)]


def summarize(blocks, contact):
    # All chosen biases have the same support. Failure is an outcome of the experiment.
    support = [shot for shot,p in weights(Fraction(0), contact).items() if p]
    prefix = 0
    first = None
    for block in blocks:
        bad = [shot for shot in support if 'stop' in block[shot]]
        if bad:
            earliest = min(block[shot]['stop'] for shot in bad)
            first_shots = [s for s in bad if block[s]['stop'] == earliest]
            first = dict(tick=earliest, outcomes={s:block[s]['reason'] for s in first_shots},
                         mass_at_first_tick={str(d):str(sum(weights(d,contact)[s] for s in first_shots))
                                             for d in DELTAS})
            break
        prefix += 4
    windows = {}
    for end in WINDOWS:
        if end > prefix:
            continue
        currents = {str(d):estimate(blocks,end,d,contact) for d in DELTAS}
        g = {str(d): [str((Fraction(p)-Fraction(m))/(2*d))
                      for p,m in zip(currents[str(d)],currents[str(-d)],strict=True)]
             for d in DELTAS if d > 0}
        windows[str(end)] = dict(J_left_right=currents,G_left_right=g)
    return dict(valid_prefix_F=prefix,first_refusal=first,windows=windows)


def run(placement):
    states, paths = reference(placement)
    details = {}
    for label,path in paths.items():
        blocks = [{shot:contact_shot(states,path,start,shot) for shot in SHOTS}
                  for start in range(0,max(WINDOWS),4)]
        details[label] = dict(blocks_from_free_snapshot=blocks,
                              contact={mode:summarize(blocks,mode) for mode in ('exclusive','independent')})
    ratios = {}
    for mode in ('exclusive','independent'):
        intact = details['intact']['contact'][mode]['windows']
        split = details['split']['contact'][mode]['windows']
        ratios[mode] = {t:{d:[str(Fraction(a)/Fraction(b)) if Fraction(b) else None
                               for a,b in zip(split[t]['G_left_right'][d], vals,strict=True)]
                           for d,vals in intact[t]['G_left_right'].items()} for t in intact if t in split}
    return dict(placement=placement['name'],path=details,ratio_split_over_intact=ratios)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=['fast','deep'], required=True)
    profile = parser.parse_args().profile
    placements = PULSE['PREPS']['placements']
    rows = [run(p) for p in (placements if profile == 'deep' else placements[:1])]
    checks = {}
    for row in rows:
        for label, part in row['path'].items():
            prefix = row['placement']+'/'+label+'/'
            checks[prefix+'all_shots_reported'] = all(tuple(block) == SHOTS for block in part['blocks_from_free_snapshot'])
            for mode, item in part['contact'].items():
                checks[prefix+mode+'/complete_window_accounting'] = (
                    set(item['windows']) == {str(t) for t in WINDOWS if t <= item['valid_prefix_F']}
                    and (item['valid_prefix_F'] == max(WINDOWS) or item['first_refusal'] is not None))
                checks[prefix+mode+'/period_balance'] = all(
                    l == r for window in item['windows'].values() for l,r in window['J_left_right'].values())
        # This one mandatory window is a positive control against a vacuous all-refusal implementation.
        checks[row['placement']+'/calibration'] = (
            row['path']['intact']['contact']['exclusive']['windows'].get('4',{}).get('G_left_right',{}).get('1/8')
            == ['1/4','1/4'])
    print(json.dumps(dict(profile=profile,ledger_columns=['Q_left','Q_right','stored'],
                          rows=rows,assertions=checks),ensure_ascii=False,separators=(',',':')))
    raise SystemExit(0 if all(checks.values()) else 1)
