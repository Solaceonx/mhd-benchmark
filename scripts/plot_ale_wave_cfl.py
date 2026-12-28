"""Separate the slow wave's time-step sensitivity from artificial damping."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

docs=Path(__file__).resolve().parents[1]/'docs'
with (docs/'mhdale-wave-viscosity.csv').open() as f:
    rows={r['case']:r for r in csv.DictReader(f) if r['experiment']=='mass'}
fig,axes=plt.subplots(1,2,figsize=(10.2,4.3),gridspec_kw={'width_ratios':[1.65,1]})
fig.subplots_adjust(top=.78,bottom=.29,wspace=.28,left=.075,right=.975)
a,b=axes
for ax in axes:
    ax.spines[['right','top']].set_visible(False)
    ax.set_yscale('log')
    ax.grid(axis='y',alpha=.2)
    ax.set_axisbelow(True)
    ax.tick_params(axis='x',length=0)
for i,(case,label,color) in enumerate([('adaptive2_on','On, CFL 0.5','#2f506f'),('adaptive2_off','Off, CFL 0.5','#b4471d'),('half','Off, CFL 0.25','#007969')]):
    r=rows[case]
    x=np.arange(4)+(i-1)*.24
    y=np.array([float(r[k+'_relative'])*100 for k in ('density','velocity','magnetic','pressure')])
    a.bar(x,y-.01,bottom=.01,width=.213,color=color,label=label)
    for u,v in zip(x,y):
        a.text(u,v*1.23,f'{v:.2g}',ha='center',fontsize=8)
    b.scatter(float(r['seconds']),float(r['magnetic_relative'])*100,s=75,c=color)
    b.annotate(label,(float(r['seconds']),float(r['magnetic_relative'])*100),xytext=(0,10),textcoords='offset points',ha='center',fontsize=9,color=color)
a.set(xticks=np.arange(4),xticklabels=['Density','Velocity','Magnetic','Pressure'],ylabel='Mean error (% of wave signal)',ylim=(.01,160))
b.set(xlabel='Elapsed seconds on eight ranks',ylabel='Mean magnetic error (%)',ylim=(.05,200),xlim=(90,460))
a.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False,fontsize=9)
fig.suptitle('Slow wave at 128² with MHD-ALE',x=.075,y=.965,ha='left',fontsize=15,weight='bold')
fig.text(.075,.84,'Degree 2/1   •   Distortion trigger   •   No remaps   •   Ten post-start outputs',fontsize=10)
fig.text(.075,.04,'On and off refer to artificial viscosity. The instrumented solver records native mass. Timings are single runs.',fontsize=9)
fig.savefig(docs/'mhdale-wave-cfl.png',dpi=140)
