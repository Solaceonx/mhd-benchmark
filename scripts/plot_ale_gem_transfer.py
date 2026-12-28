"""Display the fixed-coordinate GEM flux diagnostic and equal-time transfer budget."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

docs=Path(__file__).resolve().parents[1]/'docs'
with (docs/'mhdale-gem-transfer.csv').open() as f:
    history=list(csv.DictReader(f))
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.6))
fig.subplots_adjust(left=.09,right=.975,wspace=.34,top=.81,bottom=.22)
ink='#18364b'
fig.suptitle('GEM magnetic flux at 128²',x=.055,ha='left',color=ink,fontsize=16,weight='bold')
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.22)
    ax.set_xlabel('Time  Ωᵢ t')
    ax.set_xlim(0,40)
    ax.tick_params(colors=ink)
a.set_title('Measurement at fixed points and on the grid',loc='left',fontsize=11,color=ink,pad=12)
b.set_title('Cumulative change during remapping',loc='left',fontsize=11,color=ink,pad=12)
a.set_ylabel('Flux  (B₀ dᵢ)')
b.set_ylabel('Change relative to initial flux (%)')
for case,label,col in [('control','10 steps',ink),('interval20','20 steps','#c95827'),('distortion','Distortion','#008174'),
                       ('A4','Degree 4, 10 steps','#874dac'),('A6','Degree 6, 10 steps','#a56b09')]:
    rows=[r for r in history if r['case']==case]
    if not rows:continue
    def arr(k):return np.array([float(r[k]) for r in rows])
    t=arr('time')
    if case=='control':
        for k,name,c in [('flux','Two-row estimate','#c95827'),('face_flux','Face extrapolation','#008174'),('native','Potential difference',ink)]:
            a.plot(t,arr(k),label=name,color=c,lw=2)
    b.plot(t,100*arr('transfer')/arr('native')[0],label=label,color=col,lw=1.8,ls='--' if case.startswith('A') else '-')
a.legend(frameon=False,fontsize=9,loc='upper left')
b.legend(frameon=True,edgecolor='none',fontsize=8,loc='lower left')
fig.text(.045,.036,'Left uses degree 3 and ten steps. Right shows the summed change at fixed X and O points. Solid lines use degree 3.',fontsize=9,color=ink)
fig.savefig(docs/'mhdale-gem-transfer.png',dpi=135)
