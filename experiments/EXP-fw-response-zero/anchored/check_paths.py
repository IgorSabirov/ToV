"""Independent forward integration at the two sides of each primary root."""
import argparse
import ctypes as ct
import json
import tempfile
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import t
from scipy.interpolate import CubicSpline
from scan import HERE, Path, RS, tables
from analyze_scan import branch, crossings, get_profiles


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('cache',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--reps',type=int,default=4)
    parser.add_argument('--seed',type=int,default=2411307)
    args=parser.parse_args()
    with np.load(args.data/'block2D_B22_legA_control_raw.npz') as a:
        starts=np.ascontiguousarray(a['WIN'][:,:,0,1].ravel(),dtype='float64')
    with tempfile.TemporaryDirectory() as tmp:
        so=Path(tmp)/'direct.so'
        subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC',str(HERE/'direct.cpp'),'-o',str(so)],check=True)
        lib=ct.CDLL(str(so))
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        lib.paths.argtypes=[ptr,ct.c_int,ptr,ct.c_int,ptr,ct.c_double,ptr,ct.c_int,ct.c_int,ct.c_uint,ptr]
        lib.paths.restype=None
        grid, profiles = get_profiles(args.cache, 'L', .005, .01)
        means = [profile.mean(1) for profile in profiles]
        tracked = branch([crossings(grid, mean) for mean in means])
        def check(ri):
            lut=tables(args.data,'L',ri)
            s=CubicSpline(grid,means[ri])
            root=tracked[ri]
            if not np.isfinite(root):
                raise ValueError('unresolved branch at this geometry')
            rows=[]
            for y in (root-.10,root+.10):
                v=np.zeros_like(starts)
                q,h=lut.axes
                lib.paths(q,len(q),h,len(h),np.ascontiguousarray(lut.fields),y/6,
                          starts,len(starts),args.reps,args.seed,v)
                parents=v.reshape(300,8).mean(1)
                m=parents.mean()
                err=t.ppf(1-.05/12,299)*parents.std(ddof=1)/np.sqrt(300)
                rows.append(dict(r=RS[ri],y=y,backward=float(s(y)),direct=m,
                                 simultaneous_lo=m-err,simultaneous_hi=m+err))
            return rows
        with ThreadPoolExecutor(3) as pool:
            rows=[row for pair in pool.map(check,(0,2,4)) for row in pair]
    args.output.write_text(json.dumps(rows,indent=2)+'\n')


if __name__=='__main__':
    main()
