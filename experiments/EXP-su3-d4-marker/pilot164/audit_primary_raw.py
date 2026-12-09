"""Recompute the plaquette, Polyakov mean, and all 486 measurement cells from each raw array."""
import argparse
import json
from pathlib import Path
import numpy as np
from driver import digest, row_path


def check_fields(cycle, root, seeds):
    out={}
    for seed in seeds:
        folder=root/str(seed)
        meta=json.loads(row_path(folder,cycle).read_text())
        u=np.load(folder/f"links-{cycle:05}.npy",allow_pickle=False)
        assert digest(u)==meta["source_sha256"]
        # Plaquette as inner product between the two forward paths to the opposite corner.
        ps=[]
        for i in range(4):
            for j in range(i+1,4):
                a=u[...,i,:,:] @ np.roll(u[...,j,:,:],-1,i)
                b=u[...,j,:,:] @ np.roll(u[...,i,:,:],-1,j)
                ps.append(np.vdot(b.ravel(),a.ravel()).real/(3*np.prod(u.shape[:4])))
        errp=float(abs(np.mean(ps)-meta["plaquette"]))
        # Explicit index contractions compute Tr of the four-link product.
        t=u[...,0,:,:]
        if len(t)==4:
            ell=np.einsum("...ab,...bc,...cd,...da->...",*t,optimize=True)/3
        else:
            assert len(t)==8
            half=[np.einsum("...ab,...bc,...cd,...de->...ae",*t[j:j+4],optimize=True) for j in (0,4)]
            ell=np.einsum("...ab,...ba->...",*half)/3
        errl=float(abs(ell.mean()-complex(meta["polyakov_mean_real"],meta["polyakov_mean_imag"])))
        assert max(errp,errl)<1e-12
        phases=np.angle(ell)%(2*np.pi)
        sectors=np.floor(phases/(2*np.pi/3)+.5).astype(int)%3
        offsets=abs((phases-sectors*(2*np.pi/3)+np.pi)%(2*np.pi)-np.pi)
        for cut in meta["counts_by_cut"]:
            valid=(ell!=0)&(offsets < np.pi/3-cut["cut_rad"]-1e-12)
            for axis,name in enumerate("xyz"):
                arr=np.moveaxis(np.where(valid,sectors,-1),axis,-1)
                stride=cut["stride"]
                arr=np.concatenate((arr,arr[...,:3*stride]),axis=-1)
                windows=np.lib.stride_tricks.sliding_window_view(arr,1+3*stride,axis=-1)[...,::stride].reshape(-1,4)
                w=windows[(windows>=0).all(axis=1)]
                table=np.zeros((3,3,3,3),int)
                np.add.at(table,tuple(w.T),1)
                assert np.array_equal(table.ravel(),cut["axes"][name]["counts"])
        out[seed]={"field_sha256":digest(u),"plaquette_independent_error":errp,"complex_polyakov_mean_error":errl,"matches_count_cells":486}
    return out

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('cycle',type=int)
    args = parser.parse_args()
    print(json.dumps(check_fields(args.cycle,args.root,range(13501,13505)),indent=2))
