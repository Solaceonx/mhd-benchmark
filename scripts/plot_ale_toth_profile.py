"""Show the extent and shape of the compressed magnetic field at the final time."""
import numpy as np
import matplotlib.pyplot as plt
from ale_toth_profile import profile,reference,root,trials,v

def plot(n):
    folder=trials.base/f'N{n}'
    cases=[('limited','Original velocity','#b75535'),('bilinear_limited','Bilinear velocity','#147673')]
    if not all((folder/k/'data/mhdale_ale_l2_r1/state_010.bin').exists() for k,_,_ in cases):return
    fig,axs=plt.subplots(1,2,figsize=(10.2,4.3),gridspec_kw={'width_ratios':[1.3,1]})
    x=(np.arange(n)+.5)/n
    refs=list(reference('athenak',4096,n))
    b=profile(refs[-1])[:,1]
    alt=profile(list(reference('athenapp',2048,n))[-1])[:,1]
    ambient=profile(refs[0])[:,1].mean()
    for ax in axs:
        ax.plot(x,b,color='#28394e',lw=2.4,label='AthenaK 4096²')
        ax.plot(x,alt,color='#aab6c6',ls='--',lw=1.4,label='Athena++ 2048²')
        for case,label,c in cases:
            p=profile(v.state(folder/case/'data/mhdale_ale_l2_r1/state_010.bin',n))[:,1]
            ax.plot(x,p,color=c,lw=1.7,marker='o',ms=3.7,label=label)
        ax.set_xlabel('Phase  (x + 2y) mod 1')
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.16)
    axs[0].set_xlim(.26,.74)
    axs[0].set_ylabel('Tangential magnetic field')
    axs[0].set_title('Compressed field')
    axs[1].set_xlim(.53,.655)
    axs[1].set_title('Right edge')
    for fraction in (.3,.5,.7):
        h=ambient+fraction*(b.max()-ambient)
        axs[1].axhline(h,color='#85878b',ls=':',lw=.9)
        axs[1].text(.653,h+.055,f'{fraction:.0%}',ha='right',fontsize=9)
    fig.suptitle(f'Tóth shock at {n}²   /   Two MHD-ALE starts with thermal limiting',fontsize=13)
    fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
    fig.tight_layout(rect=(0,.09,1,.98))
    fig.savefig(root/f'docs/mhdale-toth-profile-{n}.png',dpi=170)
    plt.close(fig)

if __name__=='__main__':
    for n in (64,128):plot(n)
