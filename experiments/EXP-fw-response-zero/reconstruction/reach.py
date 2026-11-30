"""Separate reachability control for the new force model."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.spatial.distance import cdist
from model import SIG, fields, interpolate


def paths(p0, h0, noise, table, mode):
    p, h = p0.copy(), h0.copy()
    history = []
    for t in range(250):
        if mode == 'passive':
            fp, fh = -.2*p, -.2*h
        else:
            field = interpolate(table, p, h)
            amp = int(mode == 'joint')
            fp, fh = field[:,0]+amp*field[:,2], field[:,1]+amp*field[:,3]
        p = p + fp*2/535 + SIG*noise[:,t,0]
        h = h + fh*2/535 + SIG*noise[:,t,1]
        p = np.where(p>1.6,3.2-p,p)
        p = np.where(p< -1.6,-3.2-p,p)
        h = np.where(h>.75,1.5-h,h)
        h = np.where(h< -.6,-1.2-h,h)
        if t % 10 == 9:
            history.append(np.stack([p,h],axis=-1))
    return np.stack(history,axis=1)


def features(path, occ):
    p, h = path[:,:,0], path[:,:,1]
    n = interpolate(occ,p,h)
    return np.column_stack([p[:,-1],h[:,-1],p.mean(1),h.mean(1),p.std(1),
                            h.std(1),n[:,:,0].mean(1),n[:,:,1].mean(1),
                            abs(np.diff(p,axis=1)).sum(1),abs(p).max(1)])


def run(seed):
    table, occ = fields(0.)
    rng = np.random.default_rng(seed)
    n, replicas = 400, 8
    p0, h0 = rng.uniform(-1.2,1.2,n), rng.uniform(-.2,.2,n)
    p, h = np.repeat(p0,replicas), np.repeat(h0,replicas)
    noise = rng.standard_normal((len(p),250,2))

    def mean_path(mode, eps):
        return paths(p,h,eps,table,mode).reshape(n,replicas,25,2).mean(1)

    passive = mean_path('passive', noise)
    low = mean_path('low',noise)
    joint = mean_path('joint',noise)
    fresh = mean_path('passive',rng.standard_normal(noise.shape))
    order = np.random.default_rng(24).permutation(n)
    cal, test = order[:200], order[200:]
    assert not np.intersect1d(cal,test).size
    pfeat, lfeat = features(passive,occ), features(low,occ)
    mu, sd = pfeat[cal].mean(0), pfeat[cal].std(0)+1e-9
    reference = (np.vstack([pfeat[cal],lfeat[cal]])-mu)/sd
    chol = np.linalg.cholesky(np.cov(reference.T)+1e-3*np.eye(10))
    whitened = solve_triangular(chol,reference.T,lower=True).T

    def distance(feat):
        white = solve_triangular(chol,((feat-mu)/sd).T,lower=True).T
        return cdist(white,whitened).min(1)

    dpass, dlow = distance(pfeat[test]), distance(lfeat[test])
    djoint = distance(features(joint[test],occ))
    dnew = distance(features(fresh[test],occ))
    # Conditional coordinate shuffle only within held-out initial-state strata.
    strata = (np.clip(((p0[test]+1.2)/.6).astype(int),0,3)*2 + (h0[test]>=0))
    partner = np.arange(len(test))
    for label in np.unique(strata):
        group = np.flatnonzero(strata==label)
        perm = rng.permutation(group)
        partner[perm] = np.roll(perm,1)
    assert (partner != np.arange(len(test))).all() and (strata[partner]==strata).all()
    shuffled = joint[test].copy()
    shuffled[:,:,1] = joint[test[partner],:,1]
    dcond = distance(features(shuffled,occ))
    dnull = np.r_[dpass,dlow]
    q = lambda x: float(np.quantile(x,.95))
    obs = q(djoint)-q(dnull)
    triplets = np.stack([djoint,dpass,dlow],axis=1)
    s0 = []
    for _ in range(999):
        draws = rng.integers(0,3,len(test))
        keep = np.arange(3) == draws[:,None]
        s0.append(q(triplets[keep])-q(triplets[~keep]))
    bounds = np.percentile(s0,[2.5,97.5])
    stats = dict(q_joint=q(djoint),q_reference=q(dnull),contrast=obs,
                 s0_interval=bounds.tolist(),above_s0=bool(obs>bounds[1]),
                 excess_over_s2=q(djoint)-q(dcond), excess_over_s3=q(djoint)-q(dpass),
                 independent_passive_control=q(dnew)-q(dpass),
                 identical_passive_control=q(dpass)-q(dpass), heldout=200,
                 overlap=0, conditional_fixed_points=0,seed=seed)
    return stats, np.column_stack([test,djoint,dlow,dpass,dcond,dnew]), np.array(s0)
