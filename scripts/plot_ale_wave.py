"""Plot damping alongside the error that a one-mode measurement misses."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
hist=read(root/'docs/mhdale-wave-history.csv')
modes=read(root/'docs/mhdale-wave-modes.csv')
audit=read(root/'newcodes_results/mhd-ale-waves/slow_wave-128/adaptive4_off/data/mhdale_ale_l2_q4_r1/output/magnetic_audit.csv')
start=next(float(r['time']) for r in audit if r['phase']=='pre_remap')/float(audit[-1]['time'])
def series(data,case):
    return [r for r in data if r['case']==case and r['test']=='slow_wave' and r['N']=='128' and r.get('field','density')=='density']
fig,axs=plt.subplots(1,3,figsize=(11.6,3.9))
for case,label,c,symbol in [('adaptive2_off','2/1 off','#d0711e','o'),('adaptive4_off','4/3 off','#a82e52','s'),
                            ('adaptive4_on','4/3 on','#239880','s'),('adaptive2_on','2/1 on','#234b7e','o')]:
    a,b=series(hist,case),series(modes,case)
    x=np.array([float(r['fraction']) for r in a])
    np.testing.assert_allclose(x,[int(r['frame'])/10 for r in b])
    amp=np.array([float(r['amplitude_ratio']) for r in a])
    curves=[amp/amp[0],[float(r['rms'])*np.sqrt(float(r['off_axis'])) for r in b],
            [float(r['magnetic_L1']) for r in a]]
    for ax,y in zip(axs,curves):
        ax.plot(x,y,color=c,label=label,marker=symbol,ms=4,mfc='white' if symbol=='s' else c,
                ls='--' if symbol=='s' else '-',lw=1.6)
for i,(ax,title) in enumerate(zip(axs,['Density amplitude / initial','Off-axis density error (rms)','Relative magnetic L1'])):
    ax.set_title(title,fontsize=11)
    ax.set_xlabel('Fraction of a period')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    if i:ax.set_yscale('log')
axs[1].axvline(start,color='.4',ls=':',zorder=0)
axs[1].text(start+.025,0.93,'First remap, 4/3 off',transform=axs[1].get_xaxis_transform(),fontsize=8)
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
fig.suptitle('MHD-ALE   /   Slow wave at 128²   /   Distortion-triggered remapping',fontsize=13)
fig.tight_layout(rect=(0,.09,1,1))
fig.savefig(root/'docs/mhdale-slow-wave.png',dpi=155)
