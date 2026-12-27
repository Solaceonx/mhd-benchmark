"""Separate the choice of loop benchmark from the cost of accurate translation."""
import csv
import matplotlib.pyplot as plt
import numpy as np
from ale_loop_projection import root

with (root/'docs/mhdale-loop-degree.csv').open() as f:
    rows=list(csv.DictReader(f))
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.5))
fig.subplots_adjust(left=.085,right=.97,top=.8,bottom=.22,wspace=.32)
ink='#18364b'
teal='#007d7a'
red='#b94c1e'
fig.suptitle('Magnetic field loop  ·  MHD-ALE',x=.055,ha='left',fontsize=16,weight='bold',color=ink)
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)
    ax.tick_params(colors=ink)
a.set_title('Two targets at t = 2 on the 128² grid',loc='left',color=ink,pad=12,fontsize=12)
b.set_title('Mean over 20 post-start outputs',loc='left',color=ink,pad=12,fontsize=12)
p=[2,3,4,6]
for n in (64,128):
    groups=[[r for r in rows if int(r['N'])==n and int(r['degree'])==k] for k in p]
    assert all(len(g)==21 for g in groups)
    if n==128:
        for label,key,marker,color in [('Suite CT target','CT_L1','s',red),('Continuous loop','analytic_L1','o',teal)]:
            y=[100*float(g[-1][key]) for g in groups]
            a.plot(p,y,marker=marker,color=color,label=label,lw=1.8)
    x=np.array([float(g[-1]['seconds']) for g in groups])
    y=np.array([100*np.mean([float(r['analytic_L1']) for r in g[1:]]) for g in groups])
    b.loglog(x,y,marker='o' if n==128 else 's',color=teal if n==128 else ink,label=f'{n}²')
    for xi,yi,k in zip(x,y,p):
        b.annotate(f'{k}',(xi,yi),xytext=(6,4),textcoords='offset points',fontsize=9,color=ink)
a.set_xticks(p)
a.set_ylim(0,1.12)
a.set_ylabel('Relative magnetic L1 error (%)')
a.set_xlabel('Degree of vector potential')
b.set_xlabel('Elapsed seconds on eight CPU ranks')
b.set_ylabel('Error against continuous loop (%)')
b.set_xticks([40,100,200,400,800],labels=['40','100','200','400','800'])
b.set_yticks([.1,.2,.5,1,2],labels=['0.1','0.2','0.5','1','2'])
b.set_xlim(34,1050)
b.set_ylim(.085,3.5)
b.minorticks_off()
for ax in (a,b):ax.legend(frameon=False,fontsize=9,loc='upper right')
fig.text(.055,.036,'Numbers mark the degree of the vector potential. All eight runs used the distortion trigger and completed without remapping.',fontsize=9,color=ink)
fig.savefig(root/'docs/mhdale-loop-degree.png',dpi=145)
