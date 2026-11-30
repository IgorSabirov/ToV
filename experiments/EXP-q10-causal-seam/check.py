"""Causal decisions of two named seams, with full-state comparison after the votes."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import numpy
import scipy

from causal import D, X, Diagram, State, audit_cuts, decide, past
from contact import SITES, assemble, oracle

PAIR = ((0,0),(0,1))


def name_history(history):
    return [[str(t), name, *data] for t, name, *data in history]


def evaluate(state, js, table):
    inferred, final = assemble(state.collected)
    expected, expected_final, totals = oracle(js,table)
    matches = inferred.same(expected) and final.same(expected_final)
    return matches, 'join' if len(expected.ring)==4 else 'veto', totals


def slice_prefix_test(diagram, momenta, reference, speeds):
    failures = visits = 0
    for beta in speeds:
        for reverse in (False,True):
            state, seen = State(), frozenset()
            for layer in diagram.layers(beta):
                for p in reversed(layer) if reverse else layer:
                    diagram.step(state,p,momenta,'A')
                    seen = seen | {p}
                    visits += 1
                    failures += seen not in reference or state != reference[seen]
    return visits, failures


def main(profile):
    speeds = [F(i,20) for i in range(-18,19)] if profile=='deep' else [F(-1,2),F(0),F(1,2)]
    main_rows = []
    checks = dict(native_named_states=True,original_event=True,local_information=True,
                  all_causal_cuts=True,boosted_prefixes=True,earliest_signal=True)
    histories, totals = {}, []
    for multiplier in [F(0),F(1,2),F(1),F(3,2)]:
        h = multiplier*D
        diagram = Diagram(h)
        for js in PAIR:
            momenta = dict(zip(SITES,js,strict=True))
            counts, states = audit_cuts(diagram,momenta,'A')
            end = states[frozenset(diagram.points)]
            left = end.ports['L']
            histories[multiplier,js] = left.at_original
            visits, errors = slice_prefix_test(diagram,momenta,states,speeds)
            correct, desired, total = evaluate(end,js,'A')
            if h == 0:
                totals.append(total)
            checks['native_named_states'] &= correct and not end.flight
            checks['original_event'] &= desired == ('join' if js[1]==0 else 'veto')
            checks['original_event'] &= left.original == (desired if h>=D else 'wait')
            checks['all_causal_cuts'] &= counts['disagreements']==0
            checks['boosted_prefixes'] &= errors==0
            checks['earliest_signal'] &= past((-h,'R'),(0,'L')) == (h>=D)
            checks['earliest_signal'] &= diagram.commit==max(0,D-h)
            main_rows.append(dict(j=list(js),lead_over_d=str(multiplier),at_L=left.original,
                                  at_R=end.ports['R'].original,reference=desired,
                                  history_at_L=name_history(left.at_original),
                                  delivery_t=str(diagram.delivery),decision_t=str(diagram.commit),
                                  Q_read_t=str(diagram.readout[0]),native_QI=correct,
                                  **counts,slice_prefixes=visits,slice_errors=errors))
        checks['local_information'] &= ((histories[multiplier,PAIR[0]] == histories[multiplier,PAIR[1]])
                                        == (h<D))

    # If only coordinate precedence is enforced, R can be inspected before L at positive β.
    wrong = {str(b):(-b*D < 0) for b in [F(-1,2),F(0),F(1,2)]}
    checks['coordinate_leak'] = list(wrong.values())==[False,False,True] and not past((0,'R'),(0,'L'))
    checks['global_momentum_leak'] = totals==[(10,4),(10,5)]

    stale = Diagram(F(0),stale=True)
    old_rows, old_histories = [], []
    for js in PAIR:
        momenta = dict(zip(SITES,js,strict=True))
        counts, states = audit_cuts(stale,momenta,'A')
        end = states[frozenset(stale.points)]
        port = end.ports['L']
        old_histories.append(port.at_original)
        correct, desired, _ = evaluate(end,js,'A')
        old_rows.append(dict(j=list(js),current=port.original,
                             using_prior=decide(port.proposal.eligible(),port.prior),
                             required=desired,corrected_in_D=correct,
                             history_at_L=name_history(port.at_original),**counts))
    checks['revocation'] = (old_histories[0]==old_histories[1] and
                            [r['using_prior']==r['required'] for r in old_rows]==[True,False]
                            and all(r['current']=='wait' and r['disagreements']==0 and r['corrected_in_D']
                                    for r in old_rows))

    transfer = {}
    for table in ('A','B'):
        rows = []
        for h in (F(0),D):
            diagram = Diagram(h)
            target_counts, left_counts = Counter(), Counter()
            failures = 0
            for js in product(range(-2,3),repeat=2):
                momenta = dict(zip(SITES,js,strict=True))
                end = diagram.slice_run(F(1,2),momenta,table)
                correct, desired, _ = evaluate(end,js,table)
                failures += not correct
                target_counts[desired] += 1
                left_counts[end.ports['L'].original] += 1
                if h==D:
                    failures += any(end.ports[s].original!=desired for s in SITES)
                if table=='A' and js==(1,0) and h==0:
                    checks['mirrored_veto'] = (end.ports['L'].original,end.ports['R'].original,desired
                                               )==('veto','wait','veto')
            rows.append(dict(lead=str(h),native=dict(target_counts),original_L=dict(left_counts),
                             comparisons=25,errors=failures))
        transfer[table] = rows
    checks['transfer'] = all(r['errors']==0 for rows in transfer.values() for r in rows)
    checks['table_control'] = all(r['native']=={'join':25} for r in transfer['B'])
    print(json.dumps(dict(assertions=checks,profile=profile,seam_distance=str(D),speeds=list(map(str,speeds)),
                          primary=main_rows,stale=old_rows,coordinate_past_sees_remote=wrong,
                          global_energy_momentum=totals,transfer=transfer,
                          dependencies={'numpy':numpy.__version__,'scipy':scipy.__version__}),
                     indent=2,ensure_ascii=False))
    return all(checks.values())


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', choices=('fast','deep'), required=True)
    raise SystemExit(0 if main(parser.parse_args().profile) else 1)
