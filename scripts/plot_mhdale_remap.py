"""Plot the native energy audit separately from manuscript figures."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
with (ROOT/'docs/mhdale-remap-budget.csv').open() as stream:
    rows = list(csv.DictReader(stream))

fig, axs = plt.subplots(1,3,figsize=(13.1,4.65))
fig.subplots_adjust(left=.064,right=.98,bottom=.23,top=.74,wspace=.35)
fig.text(.025,.915,'Where does MHD-ALE change the energy?',fontsize=18,weight='bold')
fig.text(.026,.845,'Native solver diagnostics  /  projected initial conditions  /  seed 42',fontsize=11,color='#46566a')
colors=['#13678a','#bd520c','#797895']
for ax, test, title in zip(axs[:2],['current_sheet','blast_2d_b50'],['Current sheet  ·  256²','Magnetized blast  ·  256²']):
    row, = [r for r in rows if r['test']==test and r['N']=='256']
    with (ROOT/row['audit']).open() as stream:
        data=list(csv.DictReader(stream))
    t=np.array([float(d['time']) for d in data])
    e=np.array([float(d['total_energy']) for d in data])
    jump=np.diff(e,prepend=e[0])*100/e[0]
    remap=np.cumsum(np.where([d['phase']=='post_remap' for d in data],jump,0))
    total=np.cumsum(jump)
    ax.plot(t,total,color=colors[0],lw=3,label='Total drift')
    ax.plot(t,remap,color=colors[1],ls='--',lw=1.6,label='Remaps only')
    ax.plot(t,total-remap,color=colors[2],lw=1.4,label='Between remaps')
    ax.set(title=title,xlabel='Simulation time',ylabel='Change (% of initial total energy)')
    ax.set_xlim(0,t[-1])
axs[0].legend(frameon=False,fontsize=9)
ax=axs[2]
for test,c,label in [('kh_uniform',colors[0],'Uniform field'),('kh_localized',colors[1],'Confined field')]:
    subset=[r for r in rows if r['test']==test]
    ax.plot([int(r['N']) for r in subset],[100*float(r['B_remap'])/float(r['B_end']) for r in subset],'-o',color=c,label=label)
ax.axhline(0,color='#888888',lw=.8)
ax.set(title='Kelvin–Helmholtz  ·  unboosted',xlabel='Cells per side',ylabel='Remap sum (% of final magnetic energy)',xscale='log')
ax.set_xticks([64,128,256,512],labels=['64','128','256','512'])
ax.minorticks_off()
ax.legend(frameon=False,loc='lower right',fontsize=9)
for ax in axs:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.18)
    ax.title.set_fontsize(12)
fig.text(.025,.045,'Left and center curves overlap where remapping accounts for nearly all the drift. Right panel sums signed jumps along the simulated trajectory.',fontsize=9.4,color='#46566a')
fig.savefig(ROOT/'docs/mhdale-remap-budget.png',dpi=175)
