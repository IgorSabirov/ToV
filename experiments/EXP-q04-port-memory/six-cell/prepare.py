"""Generate the native QI arrivals from the declared source positions."""
import json
from itertools import product
from pathlib import Path
from survey import trace


def main():
    rows = []
    for gap in (2, 3, 4):
        for flags in product((0, 1), repeat=6):
            for omit in (None, *range(6)):
                if omit is not None and flags[omit]:
                    continue
                hits = []
                for t, ring, indices, ports, tags in trace(gap, flags, omit, 39+5*gap):
                    site = ports['station']
                    if site in tags:
                        hits.append([t, tags[site], ring[indices[site]][1]])
                assert sorted(h[1] for h in hits) == [j for j in range(6) if j != omit]
                rows.append(dict(gap=gap, mask=''.join(map(str, flags)),
                                 omitted=[] if omit is None else [omit], hits=hits))
    assert len(rows) == 768
    Path(__file__).with_name('reference.json').write_text(json.dumps(rows)+'\n')


if __name__=='__main__':
    main()
