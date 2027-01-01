from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from horizon import ROOT,OUT
import json
p=ROOT/'results'
c=json.loads((OUT/'mix.json').read_text())['c_comparison']
x=np.linspace(.05,2.65,1200)
def bump(center,half):
    v=(x-center+half)/(2*half)
    return np.where((v>=0)&(v<=1),30*v**2*(1-v)**2/(2*half),0.)
fig,axes=plt.subplots(1,3,figsize=(13,4.3),layout='constrained')
ax=axes[0]
A=bump(1,.23)
B=(bump(.36,.16)+bump(1.64,.16))/2
C=.8*bump(.68,.18)+.2*bump(2.28,.22)
ax.plot(x,x**2*B,label='B',c='#bf4f20')
ax.plot(x,x**2*((1-c)*A+c*C),label='(1−c)A + cC',c='#007181')
ax.axvline(1.01,c='grey',ls=':',label='вход опорной моды')
ax.set(xlabel='a / (1,65 × 10⁻⁵)',ylabel='Доля энергии на d ln a',title='Передача энергии')
ax.legend(fontsize=8)
ax=axes[1]
d=pd.read_csv(p/'curvature_check.csv')
for tag,label,mark in [('pivot','Общий первичный спектр','o'),('field','Одинаковое конечное поле','s')]:
    s=d[(d.experiment==tag)&(d.grid==2)]
    ax.plot(s.k_h_Mpc,1e4*s.P_contrast_percent,marker=mark,label=label)
ax.axhline(0,color='grey',lw=.7)
ax.set(xlabel='k, h/Мпк',ylabel='∆P / P, миллионные доли',title='Материя при z = 0')
ax.legend(fontsize=8)
ax=axes[2]
b=pd.read_csv(p/'cmb_bands.csv').query('experiment=="field" and grid==2')
X=np.arange(len(b))
for i,key in enumerate(['TT','EE']):
    ax.bar(X+(i-.5)*.34,b[key+'_percent']*1e4,width=.34,label=key)
ax.axhline(0,color='grey',lw=.7)
ax.set_xticks(X,[f'{lo}–{hi}' for lo,hi in zip(b.ell_lo,b.ell_hi)],rotation=24)
ax.set(xlabel='Мультиполи ℓ',ylabel='∆D / D, миллионные доли',title='CMB при одинаковом поле')
ax.legend(fontsize=8)
for ax in axes:ax.spines[['right','top']].set_visible(False)
fig.savefig(ROOT/'spectra.png',dpi=170)
