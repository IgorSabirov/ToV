"""Trace each encountered b1 back to preparation and score all three fixed readers."""
import argparse
from collections import Counter
import json
import runpy
from pathlib import Path

from word_reader import Forecast, HERE, LABELS, blind_preparations, observations, query

implementations = runpy.run_path(str(HERE / 'check.py'))
undo = implementations['undo']
outcome = implementations['outcome']


def main(verification):
    predictions = json.loads((HERE / 'predictions.json').read_text())
    assert len(predictions) == len(verification) == 64
    model = Forecast()
    reports = []
    for prep in blind_preparations():
        prep_record = json.loads(json.dumps(prep))
        requested = {(p['h'], p['reader']): (p, v)
                     for p, v in zip(predictions, verification, strict=True) if p['prep'] == prep_record}
        ledger = []
        for h, idx, cells, target, reader, _, _ in observations(prep, 96, marked=False):
            if (h, idx) not in requested:
                continue
            prediction, reference = requested[h, idx]
            key = query(cells, target, reader)
            assert (h, idx) == (reference['h'], reference['reader']) and list(key) == prediction['key']
            encountered = undo(dict(prep=prep, h=h, idx=idx, labels=LABELS, cells=cells,
                                    target=target, reader=reader, truth=reference['truth']))
            truth = encountered == target
            guess, distance_only, previous = model.predict(key)
            assert guess == prediction['prediction'] and outcome(guess, truth) == reference['outcome']
            ledger.append(dict(h=h, reader=reader, target=target, encountered_b1=encountered,
                               prediction=guess, truth=truth, outcome=outcome(guess, truth),
                               distance_only=outcome(distance_only, truth), previous=outcome(previous, truth)))
        assert len(ledger) == 16
        reports.append(dict(prep=prep, totals=Counter(row['outcome'] for row in ledger),
                            controls={k: Counter(row[k] for row in ledger) for k in ('distance_only', 'previous')},
                            rows=ledger))
    return reports


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stdout', type=Path)
    result = json.loads(parser.parse_args().stdout.read_text())
    print(json.dumps(main(result['blind']['verification']), indent=2))
