"""Show the ten-step viscosity test independently of initial-state and cadence changes."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

docs=Path(__file__).resolve().parents[1]/'docs'
with (docs/'mhdale-kh-grid-pressure.csv').open() as f:
    rows=list(csv.DictReader(f))
fig,axes=plt.subplots(1,3,figsize=(11.2,3.8),sharex=True,sharey=True)
for ax,n in zip(axes,(64,128,256)):
    for case,color,label in [('control-original','#ad4b22','Viscosity on'),('control-off','#006c82','Viscosity off')]:
        for code,style in [('athenak','-'),('ramses','--')]:
            part=sorted((r for r in rows if (r['N'],r['case'],r['reference'])==(str(n),case,code)),key=lambda r:float(r['time']))
            t=np.array([float(r['time']) for r in part])
            np.testing.assert_allclose(t,np.arange(1,31)/10)
            e=np.array([float(r['magnetic_L1']) for r in part])
            ax.semilogy(t,e,color=color,ls=style,lw=1.9 if style=='-' else 1.25)
            if code=='athenak':
                y=.94 if case=='control-original' else .858
                ax.text(.03,y,f'{label}   {e.mean():.2%}',transform=ax.transAxes,color=color,fontsize=9)
    ax.set_title(f'{n}²',loc='left',fontweight='bold')
    ax.set(xlim=(0,3),ylim=(1e-7,10),xticks=np.arange(0,3.1,.5),xlabel='Time')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
axes[0].set_ylabel('Relative magnetic field L1 error')
fig.subplots_adjust(left=.08,right=.98,top=.88,bottom=.24,wspace=.15)
fig.text(.08,.04,'Uniform KH   /   Remap every ten steps   •   Solid = AthenaK 4096², dashed = RAMSES 4096²   •   Labels give means over 30 times against AthenaK.',fontsize=9)
fig.savefig(docs/'mhdale-kh-fine.png',dpi=165)
