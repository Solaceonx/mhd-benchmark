"""Show KH growth and magnetic field agreement on a common sampling grid."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

out=Path(__file__).resolve().parents[1]/'docs'
with (out/'mhdale-kh-refinement.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if int(r['boost'])==0]
grids=(64,128,256,512)
ink='#162e42'
colors=['#ae4e24','#955b92','#27818b','#15528a']
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,
                     'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#aabbc6','axes.titleweight':'bold','axes.titlecolor':ink})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.8,4.85),gridspec_kw={'width_ratios':[1.13,1]})
fig.subplots_adjust(left=.09,right=.97,top=.78,bottom=.24,wspace=.33)
fig.text(.025,.915,'MHD-ALE   /   Uniform-field Kelvin–Helmholtz instability',fontsize=16,weight='bold')
fig.text(.025,.85,'Original ten-step remap interval, viscosity on. All fields averaged to 64² for comparison.',fontsize=10.5)
for panel in (ax,bx):
    panel.grid(axis='y',color='#dfe7ed',linewidth=.7)
    panel.set_axisbelow(True)
    panel.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    panel.set_ylim(0,1.22)
ax.axhline(1,ls='--',lw=1,color=ink)
for n,c in zip(grids,colors):
    series=[r for r in rows if int(r['N'])==n]
    t,y=np.array([[r['time'],r['growth_ratio']] for r in series],float).T
    assert t[-1]==3
    ax.plot(t,y,marker='o',ms=3 if n<256 else 6,color=c,label=f'{n}²',
            lw=1.8,ls='-' if n<256 else 'none')
ax.legend(ncol=4,frameon=False,fontsize=9,loc='lower left',columnspacing=1,handlelength=1.5)
ax.set(xlim=(-.05,3.05),xlabel='Simulation time',ylabel='Seeded growth / AthenaK growth')
ax.set_title('a   Growth of the seeded velocity mode',loc='left',fontsize=11,pad=10)
bx.set_title('b   Magnetic field at t = 3',loc='left',fontsize=11,pad=10)
last=[next(r for r in rows if int(r['N'])==n and float(r['time'])==3) for n in grids]
for idx,(key,label,c) in enumerate([('magnetic_power_ratio','Energy / reference','#217e7b'),('magnetic_L1','Vector L1 error','#b15328')]):
    ys=[float(r[key]) for r in last]
    bars=bx.bar(np.arange(4)+(idx-.5)*.37,ys,width=.34,color=c,label=label)
    bx.bar_label(bars,labels=[f'{y:.0%}' for y in ys],fontsize=9,padding=3)
bx.set_xticks(np.arange(4),[f'{n}²' for n in grids])
bx.set_xlabel('Simulation grid')
bx.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=2,frameon=False,fontsize=9)
fig.text(.025,.078,'Points show saved frames. The 256² and 512² runs have sparse outputs.',fontsize=9)
fig.text(.025,.025,'AthenaK 4096² supplies the reference. Energy agreement approaches 100%. Smaller vector errors indicate closer spatial agreement.',fontsize=9)
fig.savefig(out/'mhdale-kh-refinement.png',dpi=170)
