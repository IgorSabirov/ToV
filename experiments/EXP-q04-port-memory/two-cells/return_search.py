"""Check actual return of a capture witness before the first wrong double readout."""
import csv
import json
from witness import witnesses

def main():
    eligible=0;passed=[]
    for row in csv.DictReader(open('guards.tsv'),delimiter='\t'):
        stop=int(row['both'])
        if stop<=96:
            continue
        guard={int(row['start'])+i:int(v,16) for i,v in enumerate(row['words']) if v!='0'}
        w=witnesses('000228838222',guard,stop)
        eligible+=1
        returned=[(key,h[0]) for key in 'AB' for h in w[key] if h[2]=='return' and h[0]<stop]
        if returned:
            passed.append((row,returned))
    summary=dict(configurations=eligible,with_witness_return=len(passed))
    with open('return_summary.json','w') as f: json.dump(summary,f,sort_keys=True)
    assert summary=={'configurations':9480,'with_witness_return':0}
    print('eligible',eligible,'positive',len(passed),'examples',passed[:3])
    return passed
if __name__=='__main__':main()
