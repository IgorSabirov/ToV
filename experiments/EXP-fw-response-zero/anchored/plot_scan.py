"""Render the signed primary profiles and tracked shifts from aggregate outputs."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
d=json.loads((root/'scan-result.json').read_text())
data=np.loadtxt(root/'profile-L.csv',skiprows=1,delimiter=',')
r=np.array([s['r'] for s in d['spectrum']])
fw=np.array([s['y'] for s in d['spectrum']])
matplotlib.rcParams.update({'svg.fonttype':'none','font.family':'DejaVu Sans','font.size':10,
                            'axes.spines.right':False,'axes.spines.top':False,'svg.hashsalt':'fw-v3'})
fig,(left,right)=plt.subplots(1,2,figsize=(10,4.1),layout='constrained')
left.axhline(0,color='#808080',lw=.7)
for i,color in ((0,'#c26a17'),(2,'#256786'),(4,'#643c83')):
    left.plot(data[:,0],data[:,i+1],color=color,label=f'r = {r[i]:g}')
    roots=d['results']['L']['0.005/0.01']['roots'][i]
    left.scatter(roots,np.zeros(len(roots)),color=color,s=22,zorder=4)
left.set(xlim=(-1.7,1.7),ylim=(-.15,.085),xlabel='Подписанная координата y',ylabel='Отклик действия χ',title='Пересечения нуля в основном варианте')
left.legend(frameon=False)
right.fill_between(r,fw-.045,fw+.045,color='#777777',alpha=.16,label='Допуск ±0,045')
right.plot(r,fw,'k--',label='Спектральная FW')
for v,col,mark in [('L','#256786','o'),('B','#c26a17','s'),('C','#777777','x')]:
    arr=np.array(d['results'][v]['0.005/0.01']['tracked'])
    right.plot(r,arr-arr[2],color=col,marker=mark,ls=':' if v=='C' else '-',label=v if v!='C' else 'C (ветвь неустойчива)')
right.axhline(0,color='#888888',lw=.5)
right.set(xlabel='Отношение связей r',ylabel='Сдвиг от базовой геометрии, y',title='Перенос одной ветви при изменении r')
right.legend(frameon=False,fontsize=8)
for ax in (left,right):
    ax.grid(alpha=.16)
fig.savefig(root/'movement.svg',metadata={'Date':None})
