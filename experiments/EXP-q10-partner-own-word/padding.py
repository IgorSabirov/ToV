"""Supplementary same-distance test with one extra atom on the remote arc."""
import json
import runpy
from word_reader import HERE, observations, query, prepare

undo = runpy.run_path(str(HERE / "check.py"))["undo"]


def capture(length, half, radiation, labels, offset=0):
    words = [1 | radiation for _ in range(length)]
    words[2] = words[5] = 2 | radiation
    energies = tuple(v[0] for v in prepare(words).carriers.values())
    prep = (3,tuple(words),(0,0),energies,'A')
    _,idx,cells,t,r,owner,truth = next(row for row in observations(prep,half,marked=True,labels=labels,offset=offset)
                                       if row[:2]==(half,1))
    row = dict(h=half,prep=prep,idx=idx,labels=labels,cells=cells,target=t,reader=r,owner=owner,
               truth=truth,key=query(cells,t,r))
    row['initial_b1_recovered_backwards']=undo(row)
    return row


def compare(radiation):
    # The five observed atoms of the 17-site case (11..15) are relabelled 9..13
    # at preparation. Both marked atoms retain names 2 and 4.
    labels16=tuple(range(16))
    labels17=(0,1,2,3,4,5,6,7,8,14,15,9,10,11,12,13,16)
    assert sorted(labels17)==list(range(17))
    yes=capture(16,35,radiation,labels16)
    no=capture(17,31,radiation,labels17)
    def local(row):
        return tuple(row['cells'][i%len(row['cells'])] for i in range(-2,3))
    assert local(yes)==local(no) and yes['key']==no['key']
    assert yes['reader']==no['reader']==('atom',4) and yes['target']==no['target']==('atom',2)
    assert yes['truth'] and not no['truth']
    assert yes['initial_b1_recovered_backwards']==('atom',2) and no['initial_b1_recovered_backwards']==('atom',5)
    for length,half,labels,reference in [(16,35,labels16,yes),(17,31,labels17,no)]:
        for offset in range(1,length):
            other=capture(length,half,radiation,labels,offset)
            assert local(other)==local(reference) and other['initial_b1_recovered_backwards']==reference['initial_b1_recovered_backwards']
    return dict(radiation=radiation,window=local(yes),rows=[yes,no])


if __name__=='__main__':
    print(json.dumps([compare(8),compare(0)],indent=2))
