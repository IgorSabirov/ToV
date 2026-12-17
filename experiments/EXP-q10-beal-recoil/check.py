"""Finite tests with the original ToV named dynamics. Run with Python 3.12 and NumPy/SciPy."""
import csv, sys, json, runpy, hashlib, random
from itertools import product
from pathlib import Path
from collections import Counter
import scipy, numpy
from fractions import Fraction
if not __debug__: raise RuntimeError("Run without -O")
ROOT=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'new_run'
out.mkdir(parents=True,exist_ok=True)
def write(name,data):
    (out/name).write_text(json.dumps(data,sort_keys=True,indent=2,ensure_ascii=False)+'\n')
def sha(b):return hashlib.sha256(b).hexdigest()
for row in json.loads((ROOT/'sources.json').read_text())['files']:
    snapshot = ROOT / 'upstream' / row['path']
    if snapshot.suffix == '.md':
        snapshot = snapshot.with_suffix('.md.txt')
    buf = snapshot.read_bytes()
    assert sha(buf)==row['sha256']
    assert hashlib.sha1(b'blob '+str(len(buf)).encode()+b'\0'+buf).hexdigest()==row['git_blob']
M=runpy.run_path(str(ROOT/'upstream/experiments/EXP-contact-recoil/model.py'))
R=M['R']; A=M['ARCHIVE']
assert A['LIMIT']==12
def prep(w):
    x=R['named']((0,1,2)*len(w))
    return M['State'](x,{x[3*i+2][0]:(3,0 if j=='A' else -2) for i,j in enumerate(w)})
def snapshot(s):
    v=R['word'](s.ring)
    a=sum(bool(i&4) for i in v)
    b=sum(bool(i&8) for i in v)
    return dict(L=len(v),M=R['nf']([j&3 for j in v]),N4=A['ledger']['n4'](v),
        N_a2=a,N_b2=b,E_gamma=a+b,P_gamma=a-b,stress=str(s.stress()),totals=s.totals())
def correlations(w):
    return [sum(all(w[(i+j)%len(w)]=='A' for j in range(q)) for i in range(len(w))) for q in (3,6,7)]
def prediction(w):
    n=len(w);m=w.count('A');d=n-m
    assert min(m,d)>0
    c3,c6,c7=correlations(w)
    blocked=6*c6-5*c7
    H=c3-4*c6+3*c7
    P=c3+2*(c6-c7)
    return [(3*n,n,0,0,0),(3*n-m,m,0,m,0),(3*n-2*m+blocked,0,H,m,m-P)]
def evolve(w,reverse=False):
    pred=prediction(w)
    s=prep(w);hist=[s]
    for _ in range(2):
        i=M['contact'](s)
        v=M['transport'](i)
        if reverse:assert M['backward'](v).same(s)
        hist.extend((i,v));s=v
    data=[snapshot(s) for s in hist[::2]]
    for y,forecast in zip(data,pred):
        assert tuple(y[k] for k in ('L','M','N4','N_a2','N_b2'))==forecast,(w,y,forecast)
    assert all(x.totals()==(3*len(w),-2*w.count('V')) for x in hist)
    assert hist[-1].stress()==2*w.count("A")+Fraction(4*w.count("V"),3)-Fraction(data[-1]["P_gamma"],2)
    return hist,data
def hom(c):
    X=(0,2,8)
    Y=(0,c,9,24,44,64,-15,-35,-55)
    S={(x+y)%243 for x in X for y in Y}
    assert len(S)==27
    return ''.join('A' if i in S else 'V' for i in range(243))
def trace(hist,i):
    name=('atom',3*i+2);rows=[]
    for t,s in enumerate(hist):
        if t in (1,3):
            if name not in s.carriers:
                name,=[k for k in s.carriers if k[0]=='v' and k[2]==name]
        elif t in (2,4):
            j=next(j for j,(k,x) in enumerate(hist[t-1].ring) if k==name)
            name=s.ring[j][0]
        rows.append((('initial','I1','Q1','I2','Q2')[t],name,dict(s.ring)[name],*s.carriers[name]))
    return rows
pairs=[]
with (out/'pairs.csv').open('w',newline='') as f:
    add=csv.writer(f,lineterminator='\n').writerow
    add(['case','shift','AA','AV','VA','VV'])
    for c in (4,5):
        w=hom(c)
        cc=[]
        for i in range(len(w)):
            b=Counter(x+y for x,y in zip(w,w[i:]+w[:i]))
            a=[b[k] for k in ('AA','AV','VA','VV')]
            add([c,i,*a]);cc.append(a)
        pairs.append(cc)
assert pairs[0]==pairs[1]
# Confirm equality for all separations on the full initial ring, including carrier labels.
def full_pairs(w):
    a=''.join('01'+c for c in w)
    return [Counter(zip(a,a[i:]+a[:i])) for i in range(len(a))]
assert full_pairs(hom(4))==full_pairs(hom(5))
cases={'X4':hom(4),'X5':hom(5),
       'low_min':'AV'*27+'V'*189,'low_max':'A'*27+'V'*216,
       'high_min':'AAAAAV'*26+'A'*86+'V','high_max':'A'*216+'V'*27,
       'outside_power_filter':'A'*100+'V'*143}
details={}
for key,w in cases.items():
    hist,summary=evolve(w,True)
    details[key]={'w':w,'A_indices':[i for i,x in enumerate(w) if x=='A'],
                  'C3_C6_C7':correlations(w),'snapshots':summary,
                  'read8':trace(hist,8),
                  'words':[list(R['word'](x.ring)) for x in hist]}
    if key.startswith('X'):
        for i in (0,1,2):
            assert details[key]['read8'][i][2:]==[(2,3,0),(7,2,-1),(2,2,-1)][i]
assert details['X4']['read8'][:3]==details['X5']['read8'][:3]
assert all(a[1]==b[1] for a,b in zip(details['X4']['read8'],details['X5']['read8']))
assert [details[k]['read8'][4][2:] for k in ('X4','X5')]==[(15,1,0),(7,2,-1)]
assert [v['snapshots'][2]['P_gamma'] for v in details.values()]==[0,1,0,27,164,216,100]
write('examples.json',details)
P={i**r for i in range(1,7) for r in range(3,8) if i**r<=243}
splits=sorted(m for m in P if 243-m in P)
assert splits==[27,216]
cnt=0
with (out/'scan.csv').open('w',newline='') as f:
    add=csv.writer(f,lineterminator='\n').writerow
    add(['w','m','d','C3','C6','C7','L2','N4','N_a2','N_b2','P_gamma'])
    def test(w):
        hist,yy=evolve(w,True)
        y=yy[2]
        add([w,w.count('A'),w.count('V'),*correlations(w),*[y[k] for k in ('L','N4','N_a2','N_b2','P_gamma')]])
    for n in range(2,11):
        for letters in product('AV',repeat=n):
            if len(set(letters))==1:continue
            test(''.join(letters));cnt+=1
    rng=random.Random(243)
    for i in range(160):
        w=list('A'*(27 if i%2 else 216)+'V'*(216 if i%2 else 27))
        rng.shuffle(w); test(''.join(w))
write('summary.json',dict(exhaustive=cnt,permutations=160,targeted=len(cases),positive_power_parts_243=splits,
    full_ring_pair_shifts=729,carrier_pair_shifts=243,violations=0,reverse_steps=2*(cnt+160+len(cases))))
print((out/'summary.json').read_text())
