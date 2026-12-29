"""Paper KH figure. Use all ALE outputs for histories and common times for peer ranks."""
from collections import defaultdict
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import manuscript_figures as mf

ROOT=Path(__file__).resolve().parents[1]
DOC=ROOT/'docs'
def read(name):
    with (DOC/f'mhdale-{name}.csv').open() as f:return list(csv.DictReader(f))

models={'mhdale/control-off':'MHD-ALE, off','mhdale/control-original':'MHD-ALE, on',
        'athenak/matched':'AthenaK PLM','athenak/best':'AthenaK PPM',
        'athenapp/matched':'Athena++ PLM','athenapp/best':'Athena++ PPM',
        'ramses/matched':'RAMSES HLL','ramses/best':'RAMSES HLLD'}
colors={'mhdale/control-off':'#00756b','mhdale/control-original':'#b14420'}
def measure():
    sparse=defaultdict(dict)
    for r in read('kh-sparse'):
        model=r['code']+'/'+r['preset']
        if model not in models or float(r['time'])==0:continue
        key=(int(r['N']),r['reference'],model)
        t=float(r['time'])
        assert t not in sparse[key]
        sparse[key][t]=r
    full=defaultdict(dict)
    for r in read('kh-grid-pressure'):
        model='mhdale/'+r['case']
        if model not in colors:continue
        key=(int(r['N']),r['reference'],model)
        t=float(r['time'])
        assert t not in full[key]
        full[key][t]=r
    rows=[]
    for n in (64,128,256):
        for ref in ('athenak','ramses'):
            for model in models:
                key=(n,ref,model)
                s=sparse[key]
                assert sorted(s)==[.6,1.2,1.8,2.4,3.]
                row=dict(N=n,reference=ref,model=model)
                for field in ('density_L1','magnetic_L1','velocity_L1'):
                    x=np.array([s[t][field] for t in sorted(s)],float)
                    assert np.all(np.isfinite(x)) and min(x)>0
                    row[field]=x.mean()
                    if model in colors:
                        assert sorted(full[key])==[i/10 for i in range(1,31)]
                        a=np.array([full[key][i/10][field] for i in range(1,31)],float)
                        np.testing.assert_allclose(a[5::6],x,rtol=1e-7,atol=1e-12)
                        row['full_'+field]=a.mean()
                        row['final_'+field]=a[-1]
                if model in colors:
                    row['seconds_8_ranks']=float(full[key][3]['seconds'])
                    row['drift_pct']=float(full[key][3]['drift_pct'])
                rows.append(row)
            for field in ('density_L1','magnetic_L1','velocity_L1'):
                for rank,r in enumerate(sorted(rows[-8:],key=lambda x:x[field]),1):r['rank_'+field]=rank
    return rows,full

def main():
    rows,full=measure()
    with (DOC/'mhdale-kh-publication.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    mf.style()
    plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.05,2.68),layout='constrained')
    for model,c in colors.items():
        series=full[256,'athenak',model]
        t=sorted(series)
        a.plot(t,[float(series[x]['magnetic_L1']) for x in t],color=c,lw=1.65,
               label=models[model].split(', ')[1],ls='-' if model.endswith('off') else '--')
    a.set(xlabel='Time',ylabel='Magnetic field error',ylim=(0,1),xlim=(0,3))
    a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    a.legend(title='Artificial viscosity',frameon=False,loc='upper left',title_fontsize=8)
    a.set_title('(a)  Uniform KH at $256^2$',loc='left',fontsize=9)
    order=sorted([r for r in rows if r['N']==256 and r['reference']=='athenak'],key=lambda x:x['magnetic_L1'])
    for i,r in enumerate(order):
        m=r['model']
        c=colors.get(m,'#405779')
        x=r['magnetic_L1']
        y=next(q['magnetic_L1'] for q in rows if q['model']==m and q['N']==256 and q['reference']=='ramses')
        b.plot([x,y],[i,i],color=c,lw=1)
        b.plot(x,i,'o',color=c,ms=4,label='AthenaK' if i==0 else None)
        b.plot(y,i,'s',mfc='none',mec=c,ms=6,label='RAMSES' if i==0 else None)
    b.set_yticks(range(8),[models[r['model']] for r in order])
    b.set(ylim=(7.6,-.6),xlim=(0,.55),xlabel='Mean magnetic field error')
    b.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    b.set_title('(b)  Five matched times',loc='left',fontsize=9)
    b.legend(frameon=False,loc='upper right',title='Reference',title_fontsize=8)
    for ax in (a,b):ax.grid(alpha=.16)
    mf.fit_text(fig, mf.FULL)
    fig.savefig(ROOT/'paper_figures/ale_kh.pdf')
    fig.savefig(DOC/'mhdale-kh-publication.png',dpi=220)
    plt.close(fig)
if __name__=='__main__':main()
