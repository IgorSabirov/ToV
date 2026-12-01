"""Independent circular-word dynamics and register tomography against the raw CSVs."""
import argparse
import csv
import itertools
from pathlib import Path

MERGE = {(1,2):3, (8,4):12}
SPLIT = {v:k for k,v in MERGE.items()}


def forward(word):
    n = len(word)
    mid = []
    for i, v in enumerate(word):
        if n>1 and (word[i-1],v) in MERGE:
            continue
        neighbours = (v, word[(i+1)%n])
        if n>1 and neighbours in MERGE:
            mid.append(MERGE[neighbours])
        else:
            mid.extend(SPLIT.get(v, (v,)))
    return [(v&10)|(mid[(i+1)%len(mid)]&5) for i,v in enumerate(mid)]


def tally(n, x, y, steps):
    word = [0]*n
    word[0],word[1],word[n//2] = 8+x,4,y
    count = level = 0
    seen = False
    for _ in range(steps):
        count += sum(v==9 and word[(i+1)%len(word)]==4 for i,v in enumerate(word))
        word=forward(word)
        together = any((v&12)==12 for v in word)
        seen |= together
        level += together
    return (count,int(seen),level)


def verify(folder):
    phases = (1,1j,-1,-1j)
    cases = {f"q{i:02}":triple for i,triple in enumerate(itertools.product(phases,repeat=3))}
    cases["off_grid"] = ((3+4j)/5,(5+12j)/13,(-8+15j)/17)
    peak, total = 0.,0
    for path in sorted(folder.glob("C*-F*.csv")):
        label,mark=path.stem.split("-")
        n,steps=int(label[1:]),int(mark[1:])
        histories = {(x,y):tally(n,x,y,steps) for x,y in itertools.product(range(2),repeat=2)}
        with path.open() as fh:
            for row in csv.DictReader(fh):
                x,y=map(int,row["prep"])
                g,p,q=cases[row["case"]]
                kick={"plus":1j, "minus":-1j, "off":1}[row["angle"]]
                for rule, count in zip(("edge","first","occupied"),histories[x,y]):
                    coherence=g*p**x*q**y*kick**count
                    for axis,value in (("_P0",coherence.real),("_Ppi2",coherence.imag)):
                        peak=max(peak,abs(float(row[rule+axis])-(1+value)/2))
                        total+=1
    assert total==11256 and peak < 1e-11, (total,peak)
    return total,peak


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    rows,error=verify(parser.parse_args().folder)
    print(f"{rows} probabilities, maximum absolute discrepancy {error:.3g}")
