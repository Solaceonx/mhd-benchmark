"""Show early KH growth and field error over the full run for the shear sensor."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parents[1]/'docs'
with (out/'mhdale-sensor.csv').open() as f:results=list(csv.DictReader(f))
with (out/'mhdale-kh-references.csv').open() as f:history=list(csv.DictReader(f))
ink='#18334a'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
                     'axes.titleweight':'bold','axes.titlecolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#aabfc8','xtick.color':ink,'ytick.color':ink})
fig,axes=plt.subplots(1,2,figsize=(11,4.9))
fig.subplots_adjust(left=.08,right=.97,bottom=.26,top=.745,wspace=.23)
fig.text(.023,.912,'Does reducing viscosity help the Kelvin–Helmholtz instability?',fontsize=16,weight='bold')
fig.text(.023,.84,'MHD-ALE 64²   /   Uniform magnetic field   /   Ten-step remap interval   /   Linear viscosity retained',fontsize=10.5)
axes[0].axhline(1,ls='--',c='#667983',lw=1)
for r in results:
    floor=r['floor']
    label,color,marker={'1':('Original viscosity','#994122','o'),'0.1':('10% floor','#2169a4','s'),
                        '0':('No floor','#00826b','^')}[floor]
    items=[x for x in history if x['case']=='floor-'+floor]
    assert len(items)==31 and r['physical']=='True'
    t,y,z=np.array([[x['time'],x['growth_athenak'],x['magnetic_L1_athenak']] for x in items],float).T
    np.testing.assert_allclose(y[10],float(r['growth_at_one']))
    np.testing.assert_allclose(z[1:].mean(),float(r['mean_B_L1']))
    for ax,x,a in [(axes[0],t[:16],y[:16]),(axes[1],t,z)]:
        ax.plot(x,a,c=color,lw=1.9,marker=marker,ms=4,markevery=2,label=label)
for ax,title in zip(axes,('Seeded velocity growth / reference','Magnetic field error (relative L1)')):
    ax.grid(axis='y',color='#e1e8ec',linewidth=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel('Simulation time')
    ax.set_title(title,fontsize=11,loc='left',pad=9)
    ax.set_ylim(bottom=0)
axes[0].set_xlim(0,1.51)
axes[1].set_xlim(0,3.02)
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.062),ncol=3,frameon=False)
fig.text(.5,.032,'The dashed line marks agreement with AthenaK 4096². Lower error is better on the right. The floor sets the minimum fraction of quadratic viscosity.',ha='center',fontsize=9)
fig.savefig(out/'mhdale-sensor.png',dpi=155)
