"""Display flux cancellation and the two adjacent rows defining the GEM diagnostic."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
docs=root/'docs'
with (docs/'mhdale-gem-history.csv').open() as f:rows=list(csv.DictReader(f))
cases=[
    ('ale_l2','MHD-ALE','#08796b','newcodes_results/mhd-results-mhdale-l2full/gem-mhdale-ale_l2-run-N512-s42/data/mhdale_ale_l2_r1/state_040.bin'),
    ('ramses_best','RAMSES','#b14c31','sweep_results/gem-ramses-best-run-N512-s42/data/ramses_best_r1/state_040.bin'),
    ('athenak_best','AthenaK','#344592','sweep_results/gem-athenak-best-run-N512-s42/data/athenak_best_r1/state_040.bin'),
    ('athenapp_best','Athena++','#9e629e','sweep_results/gem-athenapp-best-run-N512-s42/data/athenapp_best_r1/state_040.bin'),
    ('athenak_restricted','AthenaK 4096² → 512²','#555555','sweep_results/gem-athenak-reference-reference-N4096-s42/data/athenak_reference_r1/ref_N512_040.bin')]
fig=plt.figure(figsize=(11.6,5.2),layout='constrained')
g=fig.add_gridspec(2,2,width_ratios=[1,1.15])
a=fig.add_subplot(g[0,0])
b=fig.add_subplot(g[1,0])
axes=g[:,1].subgridspec(5,1,hspace=0)
for j,(key,label,color,path) in enumerate(cases):
    track=[r for r in rows if r['case']==key and r['N']=='512']
    if len(track)==41:
        a.plot(range(41),[float(r['reported']) for r in track],color=color,lw=2,label=label)
    last=track[-1]
    x,y=float(last['signed']),float(last['reported'])
    b.plot([x,y],[j,j],lw=2,color=color)
    b.scatter(x,j,s=46,facecolors='white',edgecolors=color,marker='s',label='Signed' if not j else None,zorder=3)
    b.scatter(y,j,color=color,s=19,label='Unsigned' if not j else None,zorder=4)
    c=fig.add_subplot(axes[j])
    u=np.fromfile(root/path,dtype='<f4').reshape((512,512,9),order='F')
    c.axhline(0,lw=.6,color='.65')
    c.plot((np.arange(512)+.5)/512,u[:,127:129,6].mean(axis=1),lw=1,color=color)
    c.set_xlim(0,1)
    c.set_ylim(-.5,.5)
    c.set_yticks([-.4,0,.4],labels=['−.4','0','.4'])
    c.set_xticks([0,.25,.5,.75,1])
    c.text(.02,.82,label,transform=c.transAxes,color=color,fontsize=9,va='center',bbox=dict(fc='white',ec='none',alpha=.86,pad=0.4))
    if j!=4:c.tick_params(labelbottom=False)
    else:c.set_xlabel('Position along lower sheet, x / L')
    if j==0:c.set_title('Transverse field at the final time',loc='left',fontsize=11)
    if j==2:c.set_ylabel(r'$B_y/B_0$')
    c.spines[['top','right']].set_visible(False)
a.set_title('Unsigned flux at 512²',loc='left',fontsize=11)
a.set_ylabel(r'Flux / $(B_0 d_i)$')
a.set_xlabel(r'Time, $\Omega_i t$')
a.legend(frameon=False,fontsize=8,ncol=2)
a.set_xlim(0,40)
b.set_yticks(range(5),[x[1] for x in cases],fontsize=8)
b.set_ylim(4.5,-.5)
b.set_xlim(.18,.54)
b.set_xlabel(r'Final flux / $(B_0 d_i)$')
b.legend(frameon=False,fontsize=8,ncol=2,loc='upper right')
for ax in [a,b]:ax.spines[['top','right']].set_visible(False)
for p in (root/x[3] for x in cases):
    assert np.max(abs(np.fromfile(p,'<f4').reshape(512,512,9,order='F')[:,127:129,6].mean(axis=1)))<.5
fig.savefig(docs/'mhdale-gem.png',dpi=125)
