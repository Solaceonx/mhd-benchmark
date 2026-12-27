"""Display KH field patterns and scale-dependent agreement on one grid."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ale_kh_bands import field,ref,kh,reference
from ale_kh_refinement import series
out=kh.ROOT/'docs'
grids=[64,128,256,512]
with (out/'mhdale-kh-bands.csv').open() as f:
    rows={(int(r['N']),r['band']):r for r in csv.DictReader(f)
          if r['case']=='original' and r['reference']=='athenak' and float(r['time'])==3}
fields=[field(dict(series(n,False))[30]) for n in grids]+[field(reference(ref,'athenak')[30])]
ink='#173146'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bbc9d1',
                     'axes.titleweight':'bold','axes.titlecolor':ink,'font.size':10})
fig=plt.figure(figsize=(11,6.7))
fig.subplots_adjust(top=.813,left=.068,right=.975,bottom=.182)
grid=fig.add_gridspec(2,10,wspace=.38,hspace=.44,height_ratios=[1.,1.1])
fig.text(.028,.932,'Where does MHD-ALE recover the magnetic field?',weight='bold',fontsize=17)
fig.text(.028,.878,'Uniform-field Kelvin–Helmholtz at t = 3. All runs averaged to 64² before subtracting the mean field.',fontsize=11)
for i,u in enumerate(fields):
    ax=fig.add_subplot(grid[0,2*i:2*i+2])
    ax.imshow(u[...,1].T,origin='lower',cmap='RdBu_r',interpolation='nearest',vmin=-.08,vmax=.08)
    ax.set_axis_off()
    ax.set_title(f'ALE {grids[i]}²' if i<4 else 'AthenaK 4096²',fontsize=10)
fig.text(.52,.514,'Vertical magnetic fluctuations     •     blue  −0.08     /     white  0     /     red  +0.08     (clipped)',ha='center',fontsize=9)
for j,(key,title) in enumerate([('power_ratio','Magnetic fluctuation energy / reference'),('correlation','Spatial correlation with the reference')]):
    ax=fig.add_subplot(grid[1,j*5:(j+1)*5])
    for band,color,marker in [('large','#006e76','o'),('middle','#B15520','s'),('small','#7B5091','^')]:
        y=[float(rows[n,band][key]) for n in grids]
        ax.plot(range(4),y,color=color,marker=marker,markersize=6,lw=2,label=band)
    ax.set_xticks(range(4),[f'{n}²' for n in grids])
    ax.set_xlim(-.16,3.15)
    ax.set_ylim(0,1.06)
    ax.grid(axis='y',color='#d6e0e7',lw=.65)
    ax.set_title(title,fontsize=11,loc='left',pad=7)
fig.legend(ax.get_legend_handles_labels()[0],['Large scales   0 < k ≤ 8','Intermediate   8 < k ≤ 16','Small scales   k > 16'],loc='lower center',bbox_to_anchor=(.5,.058),ncol=3,frameon=False)
fig.text(.5,.025,'Both panels use the full magnetic vector and AthenaK 4096² as reference. A value of 1 indicates agreement in that measure.',ha='center',fontsize=9)
fig.savefig(out/'mhdale-kh-bands.png',dpi=150)
