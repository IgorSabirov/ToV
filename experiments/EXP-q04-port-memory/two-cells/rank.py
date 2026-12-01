"""Rank the 192 symmetric, initially B2-armed preparations of search family 0."""
import csv
from model import trace, written

def lifetime(seed,A,B,mask):
    target=({} if mask==0 else {1:A} if mask==1 else {2:A} if mask==2 else {1:A,2:B})
    captured=set()
    for t,w,tags,out in trace(seed,3,mask,1800,96):
        for j,p in target.items():
            if tags[j]==(p,2) and written(w,p):
                captured.add(j)
            elif j in captured:
                return t
        for p in (A,B):
            if w.get(p,0)&2 and not any(tags[j]==(p,2) and dest==p for j,dest in target.items()):
                return t
        if t==25 and len(captured)!=len(target):
            return 0
    return 1801

def main():
    ranked=[]
    for r in csv.DictReader(open('candidates.tsv'),delimiter='\t'):
        if (r['family'],r['symmetric'],r['readyB'])!=('0','1','1'):
            continue
        seed=r['state'];a,b=int(r['A']),int(r['B'])
        life=[lifetime(seed,a,b,q) for q in range(4)]
        ranked.append((min(life),life[3],seed,b,life))
    ranked.sort(reverse=True)
    with open('ranking.tsv','w') as f:
        f.write('seed\tB\tblank\tfirst\tsecond\tboth\n')
        for _,_,seed,b,life in ranked:
            f.write('\t'.join(map(str,[seed,b,*life]))+'\n')
    print(ranked[:10])
if __name__=='__main__': main()
