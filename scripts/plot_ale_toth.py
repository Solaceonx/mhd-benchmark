"""Compare physical admissibility, initial energy bias and magnetic accuracy."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parents[1]/'docs'
labels={'control':'Original','half':'Original, half CFL','constant':'Original, constant e',
        'limited':'Original, limited e','midpoint':'Midpoint','bilinear':'Bilinear',
        'bilinear_half':'Bilinear, half CFL','bilinear_constant':'Bilinear, constant e',
        'bilinear_limited':'Bilinear, limited e'}
with (root/'mhdale-toth-trials.csv').open() as f:allrows=list(csv.DictReader(f))
for n in (64,128):
    data={row['case']:row for row in allrows if int(row['N'])==n}
    if data.keys()!=labels.keys():continue
    rows=[data[k] for k in labels]
    fig,axs=plt.subplots(1,3,figsize=(11.3,4.7),sharey=True,gridspec_kw={'width_ratios':[1,1.35,1]})
    for ax,title in zip(axs,['Min. specific internal energy','Total energy offset (%)','Mean magnetic L1']):
        ax.set_title(title,fontsize=11,pad=12)
        ax.spines[['top','right','left']].set_visible(False)
        ax.grid(axis='x',alpha=.22)
        ax.tick_params(axis='y',length=0)
    axs[0].set_yticks(range(len(rows)),labels.values())
    axs[0].set_ylim(len(rows)-.45,-.6)
    for ax in axs[:2]:ax.axvline(0,color='.55',lw=.9)
    for i,r in enumerate(rows):
        c='#007768' if r['passes']=='True' else '#ae493b'
        e=float(r['closed_e'])
        axs[0].barh(i,e,color=c,height=.48)
        axs[0].plot(e,i,'o',color=c,ms=5)
        a,b=[float(r[f'{key}_energy_offset_pct']) for key in ('initial','final')]
        axs[1].plot([a,b],[i,i],color=c,lw=2)
        axs[1].plot(a,i,'o',mfc='white',mec=c,ms=8)
        axs[1].plot(b,i,'o',color=c,ms=4)
        axs[2].barh(i,float(r['athenak_mean_magnetic_L1']),height=.48,color=c)
    axs[1].set_xlabel('Open at start, filled at end',fontsize=9)
    axs[0].set_xlabel('Element interiors and edges',fontsize=9)
    axs[2].set_xlabel('Against AthenaK 4096²',fontsize=9)
    fig.suptitle(f'Tóth shock at {n}²   /   MHD-ALE',fontsize=14)
    fig.text(.5,.025,'Green passes the positivity and divergence checks. Red fails. Limited cases approach the internal energy floor of 10⁻¹⁰.',ha='center',fontsize=10)
    fig.tight_layout(rect=(0,.06,1,.96))
    fig.savefig(root/f'mhdale-toth-{n}.png',dpi=165)
    plt.close(fig)
