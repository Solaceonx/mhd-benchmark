"""Show when localized KH field errors change and how output cadence affects them."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

docs=Path(__file__).resolve().parents[1]/'docs'
with (docs/'mhdale-localized-history.csv').open() as f:rows=list(csv.DictReader(f))
fig,axes=plt.subplots(2,3,figsize=(11.4,6.0),sharey='row',sharex=True,gridspec_kw={'height_ratios':[1.6,1]})
for ax,n in zip(axes[0],(64,128,256)):
    for mode,title,color in [('control','Ten steps','#4d5a87'),('distortion','Distortion trigger','#067868'),
                             ('interval20','Twenty steps','#c4702e')]:
        r=[x for x in rows if int(x['N'])==n and x['case']==mode][1:]
        if not r:continue
        x=np.array([float(y['time']) for y in r])
        y=np.array([float(y['magnetic_L1']) for y in r])
        assert len(x)==30
        ax.plot(x,y,label=title,color=color,lw=1.8)
        lower=axes[1,[64,128,256].index(n)]
        if mode=='control':
            control=y
            lower.axhline(0,color=color,lw=1)
        else:
            lower.plot(x,100*(y/control-1),color=color,lw=1.6)
        ax.plot(x[5::6],y[5::6],'o',ms=5,mfc='white',mec=color)
    ax.set_title(f'{n}²')
    lower.set_xlabel('Time')
    lower.spines[['top','right']].set_visible(False)
    lower.grid(axis='y',alpha=.25)
    ax.set_yscale('log')
    ax.grid(axis='y',alpha=.25)
    ax.spines[['top','right']].set_visible(False)
axes[1,0].set_ylabel('Change from ten steps (%)')
axes[0,0].set_ylabel('Magnetic vector relative L1')
axes[0,0].plot([],[],'o',ms=5,mfc='white',mec='0.3',label='Sparse outputs')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
fig.suptitle('Localized Kelvin–Helmholtz   /   MHD-ALE with full viscosity vs. AthenaK 4096²')
fig.tight_layout(rect=(0,.09,1,.99))
fig.savefig(docs/'mhdale-localized-resolution.png',dpi=165)
