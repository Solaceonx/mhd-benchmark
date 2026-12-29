"""Replot the cached diagnostics from the project root. Use --measure to refresh joint histograms from raw snapshots."""
import csv,sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import paper_common as pc
import manuscript_figures as mf
out=Path('progress/media/analysis/scale_study')

mf.style()
plt.rcParams.update({'axes.spines.top':False, 'axes.spines.right':False})
blue, orange = '#006c83', '#cc4a1e'


def table(name):
    with (out / (name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def save(fig, name):
    mf.fit_text(fig, mf.FULL)
    fig.savefig('paper_figures/'+name+'.pdf', bbox_inches='tight')
    plt.close(fig)


def gradients():
    pairs = {}
    for r in table('gradient-scales'):
        if r['family']=='smooth' and r['N']=='256' and r['method']!='athenak_best_fofc':
            pairs.setdefault(pc.label(r['method'],True),{})[r['field'],int(r['seed'])]=int(r['k50'])
    pairs = {m:p for m,p in pairs.items() if len(p)==4}
    for r in table('factorial-scales'):
        m='AthenaK '+r['setup'].replace(' / ','/')+' + FOFC'
        for f in ('b','sqrtrho_v'):
            pairs.setdefault(m,{})[f,int(r['seed'])]=int(r[f])
    assert len(pairs)==19
    fig,axes=plt.subplots(1,2,figsize=(7.1,4.7),sharey=True,layout='constrained')
    for i,(ax,f,title) in enumerate(zip(axes,['b','sqrtrho_v'],['Magnetic field',r'Density-weighted velocity $\sqrt{\rho}\,v$'])):
        ax.axhspan(len(pairs)-4.5,len(pairs)-.5,color='#f7ede3')
        for j,(m,p) in enumerate(pairs.items()):
            x,y=[p[f,s] for s in (42,43)]
            ax.plot([x,y],[j,j],color='0.6',lw=1,zorder=1)
            ax.scatter(x,j,c=blue,s=17,label=None if j else 'Seed 42')
            ax.scatter(y,j,facecolors='none',edgecolors=orange,s=45,label=None if j else 'Seed 43')
        ax.set_yticks(range(len(pairs)),pairs.keys(),fontsize=8)
        ax.set(xlim=(20,50),ylim=(len(pairs)-.5,-.5),xlabel=r'Median shell $k_{50}$')
        ax.set_title(title,fontsize=9)
        ax.grid(axis='x',alpha=.25)
    axes[0].legend(frameon=False,loc='upper right',fontsize=8)
    save(fig,'decay_scales')


def measure_joint(methods):
    rows=[]
    counts={}
    for m in methods:
        points=[]
        for r in table('inventory'):
            if (r['family'],r['method'],r['N'])!=('smooth',m,'128'): continue
            assert r['status']=='complete'
            d=Path(r['path'])
            u=np.fromfile(Path('newcodes_results/budget128',*d.parts[-3:])/'state_005.bin','<f4').reshape(9,128,128,128).astype(float)
            rho=u[0]
            b=np.linalg.norm(u[5:8],axis=0)
            assert np.isfinite(u).all() and min(rho.min(),b.min())>0
            diag=np.genfromtxt(d/'diagnostics.csv',delimiter=',',names=True)
            np.testing.assert_allclose([diag['time'][5],diag['rho_min'][5]],[.1,rho.min()],rtol=1e-5)
            points.append(np.log10([rho.ravel(),b.ravel()]))
            rows.append(dict(method=m,seed=r['seed'],rho99=np.quantile(rho,.99),B99=np.quantile(b,.99)))
        assert len(points)==2
        h,_,_=np.histogram2d(*np.hstack(points),bins=80,range=[[-2,2],[-3,1]])
        counts[m]=h.astype(np.int32)
    with (out/'joint-decay.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    np.savez_compressed(out/'joint-histograms.npz',**counts)


def joint():
    methods=['glm','athenak_matched','athenapp_matched','ramses_best']
    fig,axs=plt.subplots(1,4,figsize=(7.1,2.35),sharex=True,sharey=True,layout='constrained')
    if '--measure' in sys.argv:
        measure_joint(methods)
    counts=np.load(out/'joint-histograms.npz',allow_pickle=False)
    x,y=np.linspace(-2,2,81),np.linspace(-3,1,81)
    for ax,m in zip(axs,methods):
        h=counts[m]
        assert h.sum()>.999*2*128**3
        im=ax.pcolormesh(x,y,h.T/(2*128**3*.05**2),norm=LogNorm(1e-4,4),cmap='viridis',rasterized=True)
        ax.set_title(pc.label(m,True),fontsize=8)
        ax.set_xlabel(r'$\log_{10}\rho$')
        ax.set_xticks([-2,-1,0,1,2])
    axs[0].set_ylabel(r'$\log_{10}|B|$')
    fig.colorbar(im,ax=axs,label='Volume fraction per dex²',pad=.015)
    save(fig,'decay_joint')


def boost():
    data=table('kh-shells')
    names=list(dict.fromkeys(r['setup'] for r in data if r['status']=='suite'))
    assert len(names)==9
    fig,axs=plt.subplots(9,3,figsize=(7.1,8.1),sharey=True,sharex='col')
    fig.subplots_adjust(hspace=.17,wspace=.11,left=.24,right=.99,top=.935,bottom=.06)
    for i,m in enumerate(names):
        for j,n in enumerate((64,128,256)):
            ax=axs[i,j]
            d=[r for r in data if r['setup']==m and int(r['N'])==n and 0<int(r['k'])<n//2]
            assert [int(r['k']) for r in d]==list(range(1,n//2))
            for field,c,ls,label in [('rest',blue,'-','Unboosted'),('boost',orange,'--','Boosted')]:
                ax.loglog(range(1,n//2),[float(r[field]) for r in d],ls,color=c,lw=1.2,label=label)
            ax.set_xlim(1,n//2)
            ax.grid(alpha=.18)
            if not j:ax.text(-.33,.5,m.replace(' · ','\n'),ha='right',va='center',transform=ax.transAxes,fontsize=8)
            if not i:ax.set_title(f'{n}²',fontsize=9)
    fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=2)
    fig.supxlabel('Shell wavenumber k (cycles per box)',x=.61,y=0,fontsize=9)
    fig.supylabel('Magnetic energy per shell',x=-.04,fontsize=9)
    save(fig,'kh_frame_spectra')


if __name__=='__main__':
    gradients()
    joint()
    boost()
