"""Identify which current names separate each of the six-atom witness pairs."""
from pathlib import Path
import argparse
import json

from word_reader import readout


def anchored_signature(row, offsets):
    cells = row['cells']
    names = [row['reader'], *(cells[i % len(cells)][0] for i in offsets)]
    return readout.signature(names, row['target'])


def main(records):
    output = []
    for record in records:
        a, b = record['pair']
        assert a['reader'] == b['reader'] and a['target'] == b['target']
        assert a['h'] % 2 == b['h'] % 2 and a['truth'] != b['truth']
        assert len(a['cells']) == len(b['cells']) == 7
        material_equal = all(c[1:] == d[1:] for c, d in zip(a['cells'], b['cells'], strict=True))
        assert material_equal
        offsets = range(-2, 3)
        assert all(a['cells'][i] == b['cells'][i] for i in offsets)
        distinct = {str(i): anchored_signature(a, (*offsets, i)) != anchored_signature(b, (*offsets, i))
                    for i in (-3, 3)}
        literal = [i for i in range(-3, 4) if a['cells'][i][0] != b['cells'][i][0]]
        output.append(dict(distances=record['distances'], empty_plus2_with_b2=record['empty_second_b1_with_b2'],
                           same_words_and_registers_on_whole_ring=material_equal, differing_literal_names=literal,
                           extra_name_distinguishes_up_to_renaming=distinct))
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stdout', type=Path)
    result = json.loads(parser.parse_args().stdout.read_text())
    print(json.dumps(main(result['witnesses']), indent=2))
