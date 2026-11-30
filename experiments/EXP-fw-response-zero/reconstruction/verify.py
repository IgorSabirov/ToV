"""Verify an already published run from its archived block means and reach distances."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.stats import t
from analyze import analyze
from model import X, U, SETTINGS, J


def verify(folder):
    report=json.loads((folder/'result.json').read_text())
    data=folder/'blocks.npz'
    assert hashlib.sha256(data.read_bytes()).hexdigest()==report['raw_sha256']
    with np.load(data,allow_pickle=False) as raw:
        acts=raw['actions']
        expected_n={'main':32,'precision':256}[report['phase']]
        assert acts.shape==(expected_n,3,49,8) and np.isfinite(acts).all()
        for name,axis in [('setting',SETTINGS),('x',X),('u',U)]:
            np.testing.assert_array_equal(raw[name],axis)
        np.testing.assert_allclose([r['x'] for r in report['spectral']],2*J*np.sinh(SETTINGS),
                                   rtol=0,atol=1e-12)
        replay=analyze(acts)
        assert replay['verdict']==report['verdict']
        for a,b in zip(replay['roots'],report['roots']):
            assert a['resolved']==b['resolved']
            assert len(a['fine'])==len(b['fine'])
            for x,y in zip(a['fine'],b['fine']):
                np.testing.assert_allclose(x['interval'],y['interval'],atol=1e-11,rtol=0)
        for a,b in zip(replay['contrasts'],report['contrasts']):
            assert a['verdict']==b['verdict']
            if 'mismatch' in a:
                np.testing.assert_allclose(a['mismatch'],b['mismatch'],atol=1e-11,rtol=0)
        if report['phase']=='precision':
            assert 'reach' not in report and 'reach_s0' not in raw.files
            return acts
        row=raw['reach_distances']
        assert row.shape==(200,6) and np.unique(row[:,0]).size==200
        np.testing.assert_array_equal(row[:,0],np.random.default_rng(24).permutation(400)[200:])
        quant=lambda x: np.quantile(x,.95)
        d=quant(row[:,1])-quant(np.r_[row[:,2],row[:,3]])
        reach=report['reach']
        np.testing.assert_allclose([d,quant(row[:,1])-quant(row[:,4]),quant(row[:,1])-quant(row[:,3]),
                                    quant(row[:,5])-quant(row[:,3])],
                                   [reach['contrast'],reach['excess_over_s2'],reach['excess_over_s3'],
                                    reach['independent_passive_control']],atol=1e-12)
        assert raw['reach_s0'].shape==(999,)
        np.testing.assert_allclose(np.percentile(raw['reach_s0'],[2.5,97.5]), reach['s0_interval'])
        return acts


def figure(folder,dest,acts):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator
    report=json.loads((folder/'result.json').read_text())
    z=np.stack([(acts[:,:,:,4]-acts[:,:,:,2])/.02,(acts[:,:,:,5]-acts[:,:,:,1])/.04,
                (acts[:,:,:,6]-acts[:,:,:,0])/.08],axis=-1)
    m=z.mean(0)
    hw=t.ppf(1-.05/(2*3*len(X)*3),len(acts)-1)*z.std(0,ddof=1)/np.sqrt(len(acts))
    low, high=(m-hw).min(-1),(m+hw).max(-1)
    fig,axes=plt.subplots(3,1,figsize=(8.1,7.6),sharex=True,sharey=True)
    fig.patch.set_facecolor('white')
    for j,ax in enumerate(axes):
        ax.fill_between(X,low[j],high[j],color='#5ea39d',alpha=.28,linewidth=0)
        ax.plot(X,m[j,:,0],color='#125d57',linewidth=1.9)
        ax.axhline(0,color='#525864',linewidth=.8)
        ax.axvline(report['roots'][j]['fw']['x'],color='#a44222',linestyle='--',linewidth=1.7)
        ax.set_title(f'λ = {SETTINGS[j]:+.2f}',loc='left',fontsize=10)
        ax.spines[['top','right']].set_visible(False)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis='y',alpha=.15)
    axes[-1].set_xlabel('Начальная координата x')
    fig.text(.024,.49,'Отклик среднего действия ∂⟨A⟩/∂u',rotation=90,va='center')
    fig.suptitle('Block 24R · отклик и спектральная точка FW',x=.12,y=.985,ha='left',fontsize=16)
    fig.legend(handles=[Line2D([],[],color='#125d57',lw=2,label='Центральная разность, шаг 0,01'),
                        Line2D([],[],color='#5ea39d',lw=8,alpha=.35,label='Полоса трёх шагов'),
                        Line2D([],[],color='#a44222',ls='--',label='Точка FW')],
               loc='upper left',bbox_to_anchor=(.108,.948),frameon=False,ncol=3,fontsize=9)
    fig.subplots_adjust(top=.86,bottom=.075,left=.12,right=.97,hspace=.35)
    fig.savefig(dest,bbox_inches='tight',dpi=150)
    plt.close(fig)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('folder',type=Path)
    ap.add_argument('--figure',type=Path)
    args=ap.parse_args()
    actions=verify(args.folder)
    if args.figure:
        figure(args.folder,args.figure,actions)
    print('Verified archive hash, grid, decision, simultaneous bands and all applicable controls.')
