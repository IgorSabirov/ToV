"""Extract the support of two distinct information losses from a saved JSON/XZ trace."""
import argparse
import json
import lzma
from pathlib import Path


def audit(path):
    with lzma.open(path, 'rt', encoding='utf-8') as f:
        archive = json.load(f)
    cases = {tuple(r['case']): r for r in archive['trajectories']
             if r['mode']=='free_reset' and r['order']=='RL'}
    source = archive['names'].index(['atom', 5])
    reject_case = (5,5,2,1)
    refused = cases[reject_case]
    examples = []
    for allow_case, coordinate in [((5,5,2,0),'j'), ((5,1,2,1),'a2')]:
        allowed = cases[allow_case]
        for row, target in [(allowed,1), (refused,0)]:
            right, = [g for g in row['gates'] if g['side']=='R']
            assert right['eligible']==target==row['target'] and not row['joined']
        for stage in ('initial', 'pre_reset'):
            cut, other = allowed[stage], refused[stage]
            assert cut[1:]==other[1:]
            (ring,regs),(ring2,regs2) = [archive['states'][x[0]] for x in (cut,other)]
            assert [n for n,w in ring]==[n for n,w in ring2]
            assert [n for n,e,j in regs]==[n for n,e,j in regs2]
            words = [(n,w,v) for (n,w),(_,v) in zip(ring,ring2,strict=True) if w!=v]
            registers = [(n,e,j,E,J) for (n,e,j),(_,E,J) in zip(regs,regs2,strict=True) if (e,j)!=(E,J)]
            if coordinate=='j':
                assert not words and registers==[(source,3,0,3,1)]
            else:
                assert words==[(source,2,6)] and not registers
        assert allowed['cuts']==refused['cuts']
        examples.append(dict(allow=allow_case,refuse=reject_case,only_difference=coordinate,
                             at=archive['names'][source],identical_from='I0_after_reset'))
    return examples


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('trace',type=Path)
    print(json.dumps(audit(parser.parse_args().trace),indent=2))
