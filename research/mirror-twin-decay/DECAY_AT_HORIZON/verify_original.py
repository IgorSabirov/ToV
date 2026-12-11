"""Compare complete result tables after rerunning the attached original package."""
import argparse, gzip,hashlib
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
args=argparse.ArgumentParser()
args.add_argument('regenerated',type=Path,help='regenerated original package directory')
p=args.parse_args()
original=root.parent/'METRONOME_COSMOLOGICAL_BRIDGE'
def digest(path):
    data=gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()
    return hashlib.sha256(data).hexdigest()
rows=[]
for f in sorted((original/'results').rglob('*')):
    if f.is_file() and 'class_inputs_logs' not in f.parts:
        rel=f.relative_to(original)
        rows.append([str(rel),digest(f),digest(p.regenerated/rel)])
frame=pd.DataFrame(rows,columns=['file','archived_sha256_plain','rerun_sha256_plain'])
frame['equal']=frame.archived_sha256_plain==frame.rerun_sha256_plain
frame.to_csv(root/'results'/'original_rerun.csv',index=False)
print(frame.equal.value_counts())
assert frame.equal.all()
