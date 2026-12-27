"""Plot matched KH growth, magnetic disagreement and spatial structure."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
from ale_screen_accuracy import kh,v

with (kh.ROOT/'docs/mhdale-screen-history.csv').open() as f:
    rows=list(csv.DictReader(f))
fig=plt.figure(figsize=(12.8,7.3),facecolor='white')
gs=fig.add_gridspec(2,1,height_ratios=[1,1],left=.062,right=.976,top=.83,bottom=.085,hspace=.42)
axes=gs[0].subgridspec(1,3,wspace=.30).subplots()
palette=[('#384553','10 steps'),('#c66300','20 steps'),('#99498e','Local density'),
         ('#007b72','Distortion'),('#537ac0','Transfer CFL 0.2')]
for (case,(color,label)) in zip(kh.CHANGES,palette):
    samples=[r for r in rows if r['case']==case]
    assert len(samples)==30
    def series(key):return np.array([float(r[key]) for r in samples])
    t=series('time')
    for ax,key in zip(axes,('vy_std','magnetic_L1','abs_jump_pct')):
        if key=='vy_std' and case=='control':
            ax.plot(t,series('vy_ref_std'),'k--',lw=1.8,label='AthenaK 4096²')
        ax.plot(t,series(key),color=color,lw=1.7,label=label)
for ax,title in zip(axes,('Transverse velocity standard deviation','Magnetic vector relative L1 error','Remap jumps / magnetic energy (%)')):
    ax.set_title(title,fontsize=10.5,loc='left',pad=9,weight='bold')
    ax.set_xlim(0,3)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Simulation time',fontsize=9)
    ax.spines[['right','top']].set_visible(False)
    ax.grid(axis='y',alpha=.22)
    ax.tick_params(labelsize=9)
fig.suptitle('Kelvin–Helmholtz growth and remapping at 128²',x=.06,y=.978,ha='left',fontsize=17,weight='bold')
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.054,.93),ncol=6,fontsize=10,frameon=False)
ref=kh.ROOT/'sweep_results/kh_uniform-athenak-reference-reference-N4096-s42/data/athenak_reference_r1/ref_N128_030.bin'
fields=[('AthenaK 4096² → 128²',ref)]
for label,d in [('10 steps',kh.BASE),('Distortion',kh.SCREEN/'distortion'),('20 steps',kh.SCREEN),('Local density',kh.SCREEN/'local_density'),('Transfer CFL 0.2',kh.SCREEN/'transfer_cfl')]:
    fields.append((label,d/'mhdale_ale_l2_r1/state_030.bin'))
maps=gs[1].subgridspec(1,6,wspace=.08).subplots()
for ax,(label,path) in zip(maps,fields):
    im=ax.imshow(v.state(path,128)[...,6].T,origin='lower',cmap='RdBu_r',interpolation='nearest',
                 norm=SymLogNorm(linthresh=.01,vmin=-.55,vmax=.55))
    ax.set_title(label,fontsize=10.5)
    ax.axis('off')
bar=fig.colorbar(im,ax=maps.tolist(),orientation='horizontal',fraction=.048,pad=.06,aspect=65,
                 ticks=[-.5,-.1,-.01,0,.01,.1,.5],extend='both')
bar.ax.set_xticklabels(['−0.5','−0.1','−0.01','0','0.01','0.1','0.5'],fontsize=8)
bar.set_label(r'Transverse magnetic field $B_y$ at $t=3$   •   common symmetric log scale',fontsize=9)
fig.savefig(kh.ROOT/'docs/mhdale-screen.png',dpi=160)
