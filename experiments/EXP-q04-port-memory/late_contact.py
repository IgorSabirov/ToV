"""Test the published D substitution on native probe snapshots, never propagating D in the baseline."""
import argparse
from collections import Counter
from pathlib import Path
import json
import runpy
import sys
from zipfile import ZipFile
from tempfile import TemporaryDirectory

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('archive',type=Path)
    cli.add_argument('tov',type=Path)
    args=cli.parse_args()
    contact=runpy.run_path(str(args.tov/'experiments/EXP-add-contact-law/check.py'))
    D=contact['collision']
    R=contact['R']
    with TemporaryDirectory() as folder, ZipFile(args.archive) as z:
        for member in ['r130_reference.py','survey.py','carriers.py']:
            (Path(folder)/member).write_bytes(z.read(member))
        sys.path.insert(0,folder)
        from survey import trace
        rows=json.loads(z.read('probe.json'))
        states=Counter()
        reasons=Counter()
        for row in rows:
            flags=list(map(int,row['mask']))
            omit=next(iter(row['omitted']),None)
            # Primary probe 72, original reference 3. Compare actual stamps from archive.
            a=row['trials'][0]
            assert (a['probe_site'],a['mark_site'])==(72,3)
            for t,ring,idx,ports,tags in trace(row['gap'],flags,omit,a['mark_merge_I_after_Q'],3,a2_sites=(72,)):
                if t not in (a['writer_Q'],a['mark_merge_I_after_Q']):continue
                word=tuple(w for _,w in ring)
                transform=D(word)
                if t==a['writer_Q']:
                    i=idx[ports['writer']]
                    assert word[i]==6
                    name='writer'
                else:
                    i=idx[ports['mark']]
                    assert word[i]==8 and word[(i+1)%len(word)]==4
                    name='receiver'
                reasons[name,any(w&3==3 for w in word)]+=1
                states[name,word[i],transform[i],word==transform]+=1
        from itertools import product
        neighbours=Counter()
        for left,right in product(range(16),repeat=2):
            no,hit=[D((0,left,c,right,0)) for c in (2,6)]
            assert no[:2]+no[3:]==hit[:2]+hit[3:]
            neighbours[left&3==3,right&3==3,no[2],hit[2]]+=1
        assert sorted(neighbours.values())==[16,48,48,144]
        print(dict(neighbours))
        examples=[]
        for right in (0,3):
            for c in (2,6):
                w=(0,0,c,right,0)
                out=D(w)
                assert D(out,inverse=True)==w
                q=R['transport'](R['named'](out),2)
                examples.append(dict(right=right,input=c,D_output=out,Q_words=R['word'](q)))
        print(json.dumps(dict(preparations=len(rows),counts={str(k):v for k,v in states.items()},
                       any_matter_pair={str(k):v for k,v in reasons.items()},fixed_contexts=examples),indent=2))

if __name__=='__main__':main()

