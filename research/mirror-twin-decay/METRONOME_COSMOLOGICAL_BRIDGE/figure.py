from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator

root=Path(__file__).resolve().parent
out=root/'results'
T=pd.read_csv(out/'transfer.csv.gz')
S=pd.read_csv(out/'class_spectra.csv.gz')
fig,axes=plt.subplots(1,2,figsize=(11.1,4.4),layout='constrained')
a,b=axes
labels={'early':'Ранняя','near':'Около отщепления','broad':'С задержкой','late':'Поздняя'}
colors=['#56809d','#c15a36','#817095','#247664']
for (h,title),col in zip(labels.items(),colors):
    d=T[T.history==h]
    a.plot(d.u,d.u*d.direct_gamma/.2,lw=2,c=col,label=title)
a.set(xscale='log',xlim=(3e-4,1800),xlabel='Время  u = t / t_d',ylabel='Доля переданной энергии на d ln u',title='Когда поступает энергия')
a.axvline(1,color='#555',lw=.8,ls=':')
a.legend(fontsize=9,frameon=False)
for (r,label),col in zip([('r01','1%'),('r05','5%'),('r10','10%')],['#56809d','#c15a36','#247664']):
    curves={}
    for h in ['native','late']:
        d=S[(S.r==r)&(S.grid=='refined')&(S.history==h)&(S.helium=='table')]
        curves[h]=PchipInterpolator(np.log(d.k_h_Mpc),np.log(d.P_Mpc_h3))
    k=np.geomspace(.04,1.,320)
    b.plot(k,100*np.expm1(curves['late'](np.log(k))-curves['native'](np.log(k))),color=col,lw=1.8,label=label)
b.axhline(0,color='#555',lw=.8)
b.axvline(.2,color='#555',lw=.8,ls=':')
b.set(xscale='log',xlabel='k, h/Мпк',ylabel='Изменение линейного P(k), %',title='Поздний нагрев относительно исходной модели')
b.legend(title='Зеркальные барионы',frameon=False,fontsize=9)
for ax in axes:
    ax.grid(alpha=.17)
    ax.spines[['top','right']].set_visible(False)
fig.savefig(root/'bridge.png',dpi=165,bbox_inches='tight')
