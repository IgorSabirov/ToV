"""Archived Catmull-Rom lookup plus the documented detuning shift and spring.

One table represents one geometry. The caller supplies the actual memory or
intervened value; this module does not infer a residual law from on/off actions.
"""
import numpy as np


def _weights(t):
    t2 = t*t
    t3 = t2*t
    return np.stack([-.5*t+t2-.5*t3, 1-2.5*t2+1.5*t3,
                     .5*t+2*t2-1.5*t3, -.5*t2+.5*t3], axis=-1)


class ArchivedLookup:
    def __init__(self, path):
        with np.load(path, allow_pickle=False) as table:
            self.axes = tuple(np.array(table[k], dtype=float) for k in ("QP","QH"))
            self.fields = np.stack([table["Fp"],table["Fh"]], axis=-1).astype(float)
        if any(a.ndim != 1 or len(a) < 4 or not np.isfinite(a).all() or
               np.any(np.diff(a) <= 0) for a in self.axes):
            raise ValueError("invalid interpolation axes")
        if self.fields.shape != tuple(map(len,self.axes)) + (2,) or not np.isfinite(self.fields).all():
            raise ValueError("invalid force table")

    def electronic(self, qp, qh):
        x, y = np.broadcast_arrays(np.asarray(qp, float), np.asarray(qh, float))
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError("non-finite lookup coordinate")
        def stencil(a, v):
            i = np.clip(np.searchsorted(a,v)-1, 1, len(a)-3)
            t = np.clip((v-a[i])/(a[i+1]-a[i]), 0, 1)
            return i[...,None]+np.arange(-1,3), _weights(t)
        i, wx = stencil(self.axes[0], x)
        j, wy = stencil(self.axes[1], y)
        tile = self.fields[i[..., :,None], j[...,None,:]]
        return np.einsum("...i,...j,...ijf->...f", wx,wy,tile)

    def detuning_force(self, qp, qh, memory, *, mean, gain, spring=.2):
        if not np.isfinite([mean,gain,spring]).all():
            raise ValueError("invalid force parameters")
        qarg = np.asarray(qp) - gain*(np.asarray(memory)-mean)
        f = self.electronic(qarg,qh)
        return f[...,0]-spring*np.asarray(qp), f[...,1]-spring*np.asarray(qh)
