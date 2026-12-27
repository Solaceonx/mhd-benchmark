"""Stock KH with and without viscosity, compared at common physical times."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ale_kh_viscosity import kh,stock,v,ref,restrict

out=kh.ROOT/'docs'
with (out/'mhdale-kh-viscosity-history.csv').open() as f:
    history=list(csv.DictReader(f))
ink='#19384c'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,
                     'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#b1c2cc','axes.titleweight':'bold','axes.titlecolor':ink})
def render(n,mode):
    def state(off,i):
        return v.state(stock(n,mode,off)/f'mhdale_ale_l2_r1/state_{i:03d}.bin',n)
    def target(i):return restrict(v.state(ref/f'ref_N128_{i:03d}.bin',128),n)
    fig=plt.figure(figsize=(11.8,6.95))
    grid=fig.add_gridspec(2,3,left=.069,right=.973,bottom=.145,top=.79,width_ratios=[1,1,1.52],wspace=.25,hspace=.34)
    cadence='ten-step interval' if mode=='control' else 'distortion trigger'
    fig.text(.036,.923,'Artificial viscosity and Kelvin–Helmholtz growth',size=18,weight='bold')
    fig.text(.036,.862,f'Stock MHD-ALE {n}², {cadence}. Vertical magnetic field at two times, shown on the same grid as the reference.',size=11)
    for row,i in enumerate([20,30]):
        # Nest three square maps in the first two columns.
        images=grid[row,:2].subgridspec(1,3,wspace=.09)
        for j,(title,u) in enumerate(zip(('Viscosity on','Viscosity off','AthenaK 4096²'),(state(False,i),state(True,i),target(i)))):
            ax=fig.add_subplot(images[0,j])
            ax.imshow(u[...,6].T,cmap='RdBu_r',vmin=-.1,vmax=.1,origin='lower',interpolation='nearest')
            ax.set_xticks([])
            ax.set_yticks([])
            for side in ax.spines.values():side.set_visible(False)
            if row==0:ax.set_title(title,fontsize=11,pad=9)
            if j==0:ax.set_ylabel(f't = {i/10:g}',weight='bold',labelpad=9)
    axes=[fig.add_subplot(grid[j,2]) for j in range(2)]
    axes[0].axhline(1,ls='--',lw=1,c=ink)
    for label,color in [('original','#bd5425'),('off','#007b82')]:
        rows=[r for r in history if int(r['N'])==n and r['mode']==mode and r['viscosity']==label]
        assert len(rows)==30
        t,y,e=np.array([[x['time'],x['growth_athenak'],x['magnetic_L1_athenak']] for x in rows],float).T
        for ax,a in zip(axes,(y,e)):
            ax.plot(t,a,c=color,lw=2,label='Viscosity on' if label=='original' else 'Viscosity off')
            ax.scatter(t[-1],a[-1],color=color,s=23)
    for ax,title in zip(axes,('Seeded growth / reference','Magnetic field error (relative L1)')):
        ax.grid(axis='y',lw=.6,c='#dae2e7')
        ax.set_axisbelow(True)
        ax.set_xlim(0,3.055)
        ax.set_ylim(bottom=0)
        ax.set_title(title,fontsize=11,pad=8,loc='left')
    axes[0].legend(frameon=False,loc='lower left',fontsize=9)
    axes[1].set_xlabel('Simulation time')
    fig.text(.07,.085,'Blue  −0.10     /     white  0     /     red  +0.10     (clipped)',fontsize=9)
    fig.text(.07,.028,'The dashed line marks agreement with AthenaK growth. The error compares the full magnetic vectors at the same time.',fontsize=9)
    fig.savefig(out/f'mhdale-kh-viscosity-{mode}-{n}.png',dpi=135)
    plt.close(fig)
for n in (64,128):
    for mode in ('control','distortion'):
        if all(any(int(r['N'])==n and r['mode']==mode and r['viscosity']==label for r in history) for label in ('original','off')):
            render(n,mode)
