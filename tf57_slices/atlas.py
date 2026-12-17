"""Display every layer's angular contribution on the same scale within a slice."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from figures import *
from matplotlib.ticker import FuncFormatter

def draw(j,obs,a,common,ref,sets):
    sl=slice(j*M,(j+1)*M)
    contributions=np.stack([angular_sum(a[i*len(flat)+sl.start:i*len(flat)+sl.stop]) for i in range(48)])
    assert np.allclose(contributions.sum(1),ref[:,j].sum((1,2)),rtol=1e-6)
    total=contributions.sum(0)
    measured=angular_sum(obs[sl])*common
    assert np.allclose([measured.sum(),total.sum()],[float(score(j,basis='shared')[key]) for key in ('measured','predicted')])
    shares=100*contributions.sum(1)/total.sum()
    assert np.count_nonzero(shares)==int(sets['nonzero_count'])
    group=list(map(int,sets['central_window_on_training'].split()))
    best=int(sets['strongest_on_training'])
    band=band_name(j)
    fig=plt.figure(figsize=(15,16))
    fig.text(.045,.96,f'{band}    /    TF57 8.1 rows {y[j,0]}–{y[j,-1]}    /    Angular signal by layer',size=20,weight='bold')
    fig.text(.045,.934,'Integrated across the slice at each of 1,443 shared settings. The top maps share one scale. The 48 individual maps share a second scale.',size=11,color=mid)
    top=[measured,contributions[best],contributions[group].sum(0),total]
    top_labels=['Measured 8.1',f'Layer {best} alone',f'Layers {group[0]}–{group[-1]}',f'All {np.count_nonzero(shares)} contributors']
    extent=(proj[0].min()-.05,proj[0].max()+.05,proj[1].min()-.05,proj[1].max()+.05)
    def panel(rect,v,limit,lab,color,top=False,central=False):
        ax=fig.add_axes(rect,facecolor=muted)
        im=ax.imshow(np.where(common,v,np.nan).reshape(41,40).T/1000,origin='lower',
            interpolation='nearest',extent=extent,aspect='auto',cmap='inferno',norm=PowerNorm(.5,0,limit/1000))
        ax.set_title(lab,size=11.5 if top else 9.7,color=color,pad=7 if top else 4)
        if top:
            ax.xaxis.set_major_locator(MaxNLocator(5));ax.yaxis.set_major_locator(MaxNLocator(4))
            ax.tick_params(labelsize=8,length=3)
            ax.set_xlabel('φ (°)',size=9,labelpad=1);ax.set_ylabel('μ (°)',size=9,labelpad=1)
        else:ax.set_xticks([]);ax.set_yticks([])
        if central:
            for sp in ax.spines.values():
                sp.set_visible(True);sp.set_linewidth(2.4);sp.set_edgecolor('#19bbac')
        return im
    def legend(im,rect):
        cb=fig.colorbar(im,cax=fig.add_axes(rect),orientation='vertical')
        cb.set_ticks(im.norm.vmax*np.square([0,.25,.50,.75,1]))
        cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.3g}'))
        cb.ax.tick_params(labelsize=8)
        cb.set_label('Thousand counts/s',fontsize=9)
    for k,(v,lab) in enumerate(zip(top,top_labels)):
        im=panel([.076+.205*k,.774,.153,.133],v,max(x.max() for x in top),lab,ink,top=True)
    legend(im,[.887,.781,.013,.119])
    fig.text(.045,.712,'Layer number    /    Share of total prediction',size=13,weight='bold')
    fig.text(.405,.712,'Teal outline marks the training window. Rust labels flag uncertain registration.',size=10.5,color=mid)
    for i,v in enumerate(contributions):
        r,c=divmod(i,8)
        pct='0%' if shares[i]==0 else ('<0.1%' if shares[i]<.1 else f'{shares[i]:.1f}%')
        im=panel([.045+.109*c,.079+.104*r,.095,.082],v,contributions.max(),
                 f'{i:02d}    /    {pct}',orange if i<16 else ink,central=i in group)
    legend(im,[.929,.275,.010,.196])
    fig.text(.045,.044,'All panels use the same φ and μ limits. Gray marks unmeasured common-grid positions. Color brightness follows the square root of intensity.',size=10.2,color=mid)
    fig.text(.045,.022,'Each layer shows its projected contribution with the fixed global gain. The layer grouping uses the training settings only. No row gain is applied here.',size=10.2,color=mid)
    savefig(fig,band+'_angles')

if __name__=='__main__':
    with h5py.File(file('slices.h5'),'r') as h:
        a=unpack(h['layer_angular'])
        m=unpack(h['measured'])
        common=h['train'][:]|h['test'][:]
        reference=h['registered'][:]
    for j,sets in enumerate(read('layer_sets.csv')):
        assert sets['band']==band_name(j)
        draw(j,m,a,common,reference,sets)

