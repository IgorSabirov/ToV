"""Three marks on a fixed-incidence QD line. Run with Python 3.10+."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path

from model import local_step, written
from replay import Dense, check_local_law


def masks(size):
    return (''.join(bits) for bits in itertools.product('01', repeat=size))


def apparatus(size):
    first = 34 - 3 * size
    return {first + index: int(word) for index, word in enumerate('288' * size + '2222')}


def prepare(mask, sources):
    words = apparatus(len(mask))
    tags = {}
    for label, (enabled, source) in enumerate(zip(mask, sources, strict=True), 1):
        if enabled == '1':
            assert source not in words
            words[source] = 1
            tags[label] = (source, 1)
    return words, tags


def predictions(mask, sources):
    """Observer only. The kth actual source travels left to the kth cell."""
    active = [j for j, present in enumerate(mask, 1) if present == '1']
    return {label: (sources[label - 1], 32 - 3 * rank)
            for rank, label in enumerate(active)}


def discrepancy(words, tags, target, ports, t):
    for label, (source, cell) in target.items():
        expected = (source - t, 1) if t <= source - cell else (cell, 2)
        if tags[label] != expected:
            return dict(kind='source', label=label, actual=tags[label], expected=expected)
    active = {cell for source, cell in target.values() if t > source - cell}
    for cell in ports:
        word = words.get(cell, 0)
        if bool(word & 2) != (cell in active) or (cell in active and not written(words, cell)):
            return dict(kind='readout', cell=cell, word=word, expected_written=cell in active)
    return None


def inspect(mask, sources, ring=False, journal=False, independent=False):
    size = len(mask)
    ports = [32 - 3 * i for i in range(size)]
    target = predictions(mask, sources)
    words, tags = prepare(mask, sources)
    material = sum((w & 3).bit_count() for w in words.values())
    # On the line, the padded reference ring never wraps before the separating cut.
    ref = Dense(words, tags, 96 if ring else 257, 0 if ring else 112) if independent else None
    records, frames = [], []
    last_port = ports[-1]
    outgoing_a2, born_a2 = [], []
    first_error = None
    fixed_cut = min(ports) - 2
    for t in range(400 if ring else max(sources) - fixed_cut + 64):
        if ref:
            ref.check(words, tags)
        new_words, new_tags, after_d = local_step(words, tags, 96 if ring else None)
        if ref:
            ref.advance(after_d)
        assert sum((w & 3).bit_count() for w in new_words.values()) == material
        err = discrepancy(words, tags, target, ports, t)
        contacts = []
        for label, (x, leg) in tags.items():
            if x not in ports or leg != 1:
                continue
            contacts.append(dict(source=label, cell=x, neighbours=[words.get(p, 0) for p in (x-1,x,x+1)],
                                 after_D=after_d[x], after_Q=new_tags[label]))
            if (words[x], after_d[x]) == (9, 6):
                records.append(dict(source=label, cell=x, collision=t, first_read=t+1))
        if after_d.get(last_port, 0) & 4:
            outgoing_a2.append(t)
            if not words.get(last_port, 0) & 4:
                born_a2.append(t)
        if journal:
            frames.append(dict(t=t, words=sorted(words.items()), tags=tags,
                               after_D=sorted(after_d.items()), encounters=contacts))
        if err and first_error is None:
            first_error = dict(t=t, **err)
        if ring and first_error is not None:
            return dict(first_error=first_error)
        if ring and new_words == words and new_tags == tags:
            return dict(first_error=first_error, fixed_state_from=t)
        if not ring and words.get(fixed_cut, 0) == 0 and all(
                x <= fixed_cut or not (word & 5) for x, word in words.items()):
            expected = [dict(source=j, cell=x, collision=s-x, first_read=s-x+1)
                        for j, (s, x) in target.items()]
            return dict(ok=first_error is None and records == expected, records=records,
                        first_error=first_error, cut_t=t, cut_x=fixed_cut,
                        frozen_words=sorted((x,w) for x,w in words.items() if x > fixed_cut),
                        final_tags=tags, last_port_a2_out=outgoing_a2,
                        last_port_a2_born=born_a2), frames
        words, tags = new_words, new_tags
    raise AssertionError(('no terminal certificate', mask, sources, ring))


def save_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('data'))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    check_local_law()
    trace = {}
    main_rows = []
    for mask in masks(3):
        result, trace[mask] = inspect(mask, (39, 43, 47), journal=True, independent=True)
        assert result['ok']
        ring = inspect(mask, (39, 43, 47), ring=True, independent=True)
        main_rows.append(dict(mask=mask, **result, ring96=ring))
    ring_errors = [row['ring96']['first_error'] for row in main_rows]
    assert [e and e['t'] for e in ring_errors] == [None,112,108,110,104,107,106,109]
    assert main_rows[0]['ring96']['fixed_state_from'] == 0
    direct = {mask: [(f['t'], c['cell'], c['neighbours'], c['after_D'], c['after_Q'])
                     for f in trace[mask] for c in f['encounters'] if c['source'] == 3]
              for mask in ('001','101','111')}
    assert direct == {
        '001': [(15,32,[3,9,4],6,(32,2))],
        '101': [(15,32,[3,3,9],3,(31,1)),(18,29,[3,9,0],6,(29,2))],
        '111': [(15,32,[6,3,2],3,(31,1)),(18,29,[3,3,9],3,(28,1)),
                (21,26,[3,9,0],6,(26,2))]}
    save_json(out/'eight_runs.json', main_rows)
    save_json(out/'three_paths.json', direct)
    with (out/'frames.jsonl').open('w') as f:
        for mask, frames in trace.items():
            for frame in frames:
                print(json.dumps(dict(mask=mask, **frame),sort_keys=True),file=f)

    # Keep the receiver fixed; vary only the two initial distances.
    with (out/'input_gaps.csv').open('w', newline='') as f:
        tab = csv.writer(f)
        tab.writerow(['gap12','gap23','mask','pass','first_discrepancy','stable_cut'])
        for g,h in itertools.product(range(1,9), repeat=2):
            for mask in masks(3):
                row, _ = inspect(mask,(39,39+g,39+g+h))
                error = row['first_error']
                tab.writerow([g,h,mask,int(row['ok']),error['t'] if error else '',row['cut_t']])
                if g>=4 and h>=4:
                    assert row['ok']
                if g==h==3 and mask=='111':
                    assert not row['ok']
    crowded, history = inspect('111',(39,42,45),journal=True,independent=True)
    assert crowded['first_error'] == dict(t=13,kind='readout',cell=29,word=3,expected_written=False)
    save_json(out/'gap_three_failure.json', dict(result=crowded, first_bad_frame=history[13]))
    # Exact finite construction through six cells. No unbounded-size extrapolation.
    hierarchy = {}
    for size in range(1,7):
        sources = [39 + 4*j for j in range(size)]
        hierarchy[size] = {}
        for mask in masks(size):
            row, _ = inspect(mask, sources, independent=True)
            assert row['ok']
            hierarchy[size][mask] = row
            # Compare the local appearance of a2 with a material write at the last port.
            last_times = [r['collision'] for r in row['records'] if r['cell'] == 32-3*(size-1)]
            assert row['last_port_a2_born'] == last_times
            if size > 1:
                prev = hierarchy[size-1][mask[:-1]]
                kept = [r for r in row['records'] if r['source'] != size]
                assert kept == prev['records']
                for j, old_port in prev['final_tags'].items():
                    assert row['final_tags'][j] == old_port
    save_json(out/'one_through_six.json', hierarchy)
    with (out/'SHA256SUMS').open('w') as f:
        for name in ('eight_runs.json','three_paths.json','frames.jsonl','input_gaps.csv','gap_three_failure.json','one_through_six.json'):
            print(hashlib.sha256((out/name).read_bytes()).hexdigest(),name,file=f)
    print('PASS 4096 local triples, 8 open cases, 8 ring cases, 512 spacing controls, 126 size/mask cases')


if __name__ == '__main__':
    main()
