"""Simultaneous bands for the finite grid response; branch selection is frozen."""
import numpy as np
from scipy.stats import t
from model import X, SETTINGS, spectral


def zero_components(x, low, high):
    """Possible zeros of a piecewise-linear curve inside its two polygonal bounds."""
    pieces=[]
    for i in range(len(x)-1):
        a,b=0.,1.
        for v,w in ((low[i],low[i+1]),(-high[i],-high[i+1])):
            # A zero is possible where both quantities are <= 0.
            if min(v,w)>0:
                a,b=1.,0.
                break
            if max(v,w)>0:
                cut=-v/(w-v)
                if v>0:
                    a=max(a,cut)
                else:
                    b=min(b,cut)
        if a>b:
            continue
        left=float(x[i]+a*(x[i+1]-x[i]))
        right=float(x[i]+b*(x[i+1]-x[i]))
        if pieces and left<=pieces[-1][1]+1e-12:
            pieces[-1][1]=right
        else:
            pieces.append([left,right])
    results=[]
    for a,b in pieces:
        left=np.flatnonzero(x<a-1e-12)
        right=np.flatnonzero(x>b+1e-12)
        orient=0
        if left.size and right.size:
            l,r=left[-1],right[0]
            orient=int(high[l]<0 and low[r]>0)-int(low[l]>0 and high[r]<0)
        results.append(dict(interval=[a,b],orientation=orient))
    return results


def analyze(actions):
    # axes: independent block, spectral setting, initial x, actuator amplitude.
    deriv=np.stack([(actions[:,:,:,4]-actions[:,:,:,2])/.02,
                    (actions[:,:,:,5]-actions[:,:,:,1])/.04,
                    (actions[:,:,:,6]-actions[:,:,:,0])/.08],axis=-1)
    n=len(actions)
    crit=t.ppf(1-.05/(2*3*len(X)*3),n-1)
    mean=deriv.mean(0)
    half=crit*deriv.std(0,ddof=1)/np.sqrt(n)
    low=(mean-half).min(-1)
    high=(mean+half).max(-1)
    roots=[]
    for i in range(3):
        fine=zero_components(X,low[i],high[i])
        coarse=zero_components(X[::2],low[i,::2],high[i,::2])
        # Also check roots of each step-specific mean, to isolate step convergence.
        steps=[zero_components(X,mean[i,:,j],mean[i,:,j]) for j in range(3)]
        valid=bool(fine and coarse and all(steps))
        if valid:
            fine0,coarse0=fine[0],coarse[0]
            orientation=fine0['orientation']
            step0=[r[0] for r in steps]
            valid=bool(orientation and coarse0['orientation']==orientation and
                       all(r['orientation']==orientation for r in step0))
            rstep=[r['interval'][0] for r in step0]
            converged=max(rstep)-min(rstep)<=.025
            grid_change=max(abs(np.array(fine0['interval'])-coarse0['interval']))
            valid=valid and converged and grid_change<=.05
        interval=([min(fine[0]['interval'][0],coarse[0]['interval'][0]),
                   max(fine[0]['interval'][1],coarse[0]['interval'][1])] if valid else None)
        roots.append(dict(setting=SETTINGS[i],fw=spectral(SETTINGS[i]),fine=fine,coarse=coarse,
                          step_roots=[r[0]['interval'][0] if r else None for r in steps],
                          orientation=fine[0]['orientation'] if fine else 0,
                          resolved=bool(valid),interval=interval))

    contrasts=[]
    for i in (0,2):
        ref,here=roots[1],roots[i]
        d=here['fw']['x']-ref['fw']['x']
        row=dict(setting=SETTINGS[i],fw_shift=d,verdict='INCONCLUSIVE')
        if here['resolved'] and ref['resolved'] and here['orientation']==ref['orientation']:
            a,b=here['interval']; c,e=ref['interval']
            shift=[a-e,b-c]
            gap=[shift[0]-d-2e-10,shift[1]-d+2e-10]
            if gap[0]>.10 or gap[1]<-.10:
                row['verdict']='INCOMPATIBLE'
            elif gap[0]>=-.10 and gap[1]<=.10 and (shift[1]<0 or shift[0]>0):
                row['verdict']='TRACKING'
            row.update(root_shift=shift, mismatch=gap)
        contrasts.append(row)
    verdicts=[c['verdict'] for c in contrasts]
    verdict=('INCOMPATIBLE' if 'INCOMPATIBLE' in verdicts else
             'TRACKING' if all(v=='TRACKING' for v in verdicts) else 'INCONCLUSIVE')
    span=actions[:,1,:,7]-actions[:,1,:,3]
    win={}
    for k,mask in [('fw',np.abs(np.round(X,3))<.15),('off',np.abs(np.round(X,3))>.6)]:
        v=span[:,mask].mean(1)
        halfwidth=t.ppf(.9875,n-1)*v.std(ddof=1)/np.sqrt(n)
        win[k]=[float(v.mean()),float(v.mean()-halfwidth),float(v.mean()+halfwidth)]
    return dict(verdict=verdict,roots=roots,contrasts=contrasts,window_controls=win,
                archive_signs_resolved=bool(win['fw'][1]>0 and win['off'][2]<0),
                coverage='Bonferroni t bands from independent block means, approximate familywise 95%')
