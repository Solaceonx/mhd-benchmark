"""Field-loop accuracy from archived outputs and initial projections."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from ale_loop_projection import root
docs=root/'docs'
with (docs/'mhdale-loop-projection.csv').open() as f:
    rows=list(csv.DictReader(f))
with (docs/'mhdale-loop-translation.csv').open() as f:
    history=[r for r in csv.DictReader(f) if r['case']=='mhd-results-mhdale-l2full']
cubic=[r for r in rows if r['potential_degree']=='3']
assert all(float(r['prediction_error'])<1e-6 for r in cubic)
n=[int(r['N']) for r in cubic]
pred=[r for r in rows if r['N']=='128' and int(r['potential_degree'])>=2]
p=[int(r['potential_degree']) for r in pred]
colors=['#26538a','#c05c20','#147665']
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.4,4.25),layout='constrained')
def values(data,key):return [100*float(r[key]) for r in data]
ax.set_title('Two periods of advection  ·  degree 3',loc='left',fontsize=12,pad=12)
ax.loglog(n,values(cubic,'final_CT'),'o-',color=colors[0],label='Final vs. suite target')
ax.loglog(n,values(cubic,'final_continuum'),'s-',color=colors[1],label='Final vs. analytic loop')
ax.loglog(n,values(cubic,'return_L1'),'^-',color=colors[2],label='Final vs. own initial field')
ax.set_xticks(n,labels=n)
ax.set_xlabel('Cells per side')
ax.set_ylabel('Relative magnetic L1 error (%)')
ax.set_ylim(.0001,7)
ax.set_yticks([.0001,.001,.01,.1,1],labels=['0.0001','0.001','0.01','0.1','1'])
bx.set_title('Initial field only  ·  128² prediction',loc='left',fontsize=12,pad=12)
bx.plot(p,values(pred,'initial_CT'),'o-',color=colors[0],label='vs. suite target')
bx.plot(p,values(pred,'initial_continuum'),'s-',color=colors[1],label='vs. analytic loop')
bx.set_xlabel('Degree of magnetic vector potential')
bx.set_ylabel('Relative magnetic L1 error (%)')
bx.set_xticks(p)
bx.set_ylim(0,.85)
for a in (ax,bx):
    a.legend(frameon=False,fontsize=9,loc='center left' if a==ax else 'upper right')
    a.spines[['top','right']].set_visible(False)
    a.grid(axis='y',alpha=.22)
    a.minorticks_off()
fig.savefig(docs/'mhdale-loop.png',dpi=155)
