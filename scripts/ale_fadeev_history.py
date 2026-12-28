"""Compare motion and flux change separately at every saved time."""
from ale_fadeev import archive,kh,v,np,csv,restricted,chains

def measure(u):
    n=len(u)
    assert (u[...,0]>0).all()
    kinetic=.5*(np.sum(u[...,1:4]**2,axis=2)/u[...,0]).mean()
    values=[]
    for a in chains(u):
        # Track each half separately. This is a peak coordinate, not a field-line label.
        left=a[:n//2+1].argmax()
        right=n//2+a[n//2:].argmax()
        values.extend([(right-left)/n,a.max()-a[n//2]])
    return dict(kinetic=kinetic,lower_width=values[0],upper_width=values[2],
                width=(values[0]+values[2])/2,deficit=(values[1]+values[3])/2)

def series(n):
    for code in ('athenak','athenapp'):
        yield code+'_reference',restricted(code,n,1)
    with (kh.ROOT/'progress/media/analysis/fadeev/campaign.csv').open() as f:
        verified={r['method'] for r in csv.DictReader(f) if int(r['N'])==n and r['status']=='verified'}
    for d in sorted(archive.glob(f'fadeev-*-run-N{n}-s42/data/*_r1')):
        m=v.load(d/'run.toml')
        method=m['method']
        if method not in verified and method!='mhdale_ale_l2':continue
        assert m['N']==n and m['test']=='fadeev' and m['seed']==42 and m['status']=='complete'
        assert len(m['frames'])==41 and all(abs(f['time']-i/4)<1e-6 for i,f in enumerate(m['frames']))
        yield method,[v.state(d/f['file'],n) for f in m['frames']]

def rows():
    for n in (64,128):
        for method,fields in series(n):
            for i,u in enumerate(fields):
                yield dict(N=n,method=method,time=i/4,**measure(u))

if __name__=='__main__':
    data=list(rows())
    with (kh.ROOT/'docs/mhdale-fadeev-history.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(data)
    for n in (64,128):
        for method in ('mhdale_ale_l2','athenak_reference','athenapp_reference','athenak_best','ramses_best'):
            a=[r for r in data if r['N']==n and r['method']==method and r['time']<=6]
            print(n,method,[(r['time'],round(r['width'],3),round(r['deficit'],4),round(r['kinetic'],5)) for r in a[::4]])

def plot(data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(9,3.8))
    styles=[('mhdale_ale_l2','MHD-ALE','#ad4817','-'),('ramses_best','RAMSES HLLD','#673f93','--'),
            ('athenak_best','AthenaK','#008577','-'),('athenak_reference','AthenaK 4096²','#233952',':'),
            ('athenapp_reference','Athena++ 2048²','#5275a5','-.')]
    for method,label,color,ls in styles:
        a=[r for r in data if r['N']==128 and r['method']==method and r['time']<=6]
        assert len(a)==25
        for ax,key in zip(axes,('width','deficit')):
            ax.plot([r['time'] for r in a],[r[key] for r in a],label=label,color=color,ls=ls,lw=2)
    for ax,title in zip(axes,('Peak separation / box length','Peak minus central magnetic flux')):
        ax.set(xlim=(0,6),xlabel='Time',ylim=(0,None))
        ax.set_title(title,loc='left',fontsize=11)
        ax.grid(alpha=.15)
        ax.spines[['right','top']].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=5,frameon=False,fontsize=9)
    fig.suptitle('Fadeev island motion at 128²',fontweight='bold')
    fig.tight_layout(rect=(0,.09,1,1))
    fig.savefig(kh.ROOT/'docs/mhdale-fadeev-history.png',dpi=175)
    plt.close(fig)

if __name__=='__main__':plot(data)
