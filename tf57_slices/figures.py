"""C1 layer maps and one full comparison sheet for each observed band."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from slices import *
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from PIL import Image
ink='#132f49';mid='#486478';teal='#007273';orange='#b64c23';cyan='#60fff0';muted='#dce6ec'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':mid,'axes.titlecolor':ink,'xtick.color':mid,
    'ytick.color':mid,'font.size':10,'axes.titleweight':'bold','axes.edgecolor':'#c0d1db','axes.spines.top':False,'axes.spines.right':False})
def read(name):
    with file(name).open() as f:return list(csv.DictReader(f))
bands=read('bands.csv')
scores=read('scores.csv')
def score(i,w='uniform',basis='heldout'):
    return next(a for a in scores if a['band']==band_name(i) and a['model']=='registered' and a['weight']==w and a['angles']==basis)
def title(fig,t,s):
    fig.text(.048,.935,t,fontsize=20,weight='bold')
    fig.text(.048,.887,s,fontsize=11.5,color=mid)
def savefig(fig,name):
    fig.canvas.draw()
    for tx in fig.texts:
        bbox=tx.get_window_extent()
        assert bbox.x0>=0 and bbox.x1<fig.bbox.width and bbox.y0>0 and bbox.y1<fig.bbox.height,tx.get_text()
    dest=file(name+'.png')
    with dest.open('xb') as f:fig.savefig(f,format='png',dpi=155)
    plt.close(fig)
    with Image.open(dest) as im:print(name,im.size);im.verify()

def overview(a):
    with h5py.File(full('comparison.h5'),'r') as h:m=h['measured'][:]
    fig=plt.figure(figsize=(15.5,9.2))
    title(fig,'Which layers contribute to TF57 8.1?',
          'Ten horizontal slices   /   5 rows × 252 columns each   /   All 48 measured layers   /   Registered paths, uniform weighting')
    ax=fig.add_axes([.071,.258,.235,.525])
    ax.imshow(m,cmap='inferno',norm=PowerNorm(.5,0,np.percentile(m[m>0],99.6)),interpolation='nearest',aspect='auto')
    for j,row in enumerate(centers):
        ax.add_patch(Rectangle((40,row-2.5),159,5,edgecolor=cyan,facecolor='none',lw=.8))
        ax.text(45,row,band_name(j),fontsize=8.3,weight='bold',color='white',ha='left',va='center',
                bbox=dict(fc='#103543',ec='none',pad=.85))
    ax.set(xlim=(40,199),ylim=(184,33),ylabel='Detector row',xlabel='Detector column',yticks=centers)
    ax.set_title('Measured Z-sum',pad=13)
    ax=fig.add_axes([.381,.258,.436,.525])
    shares=a.sum((2,3)).T
    shares=shares/shares.sum(1,keepdims=True)*100
    cmap=plt.get_cmap('viridis').copy();cmap.set_bad('#e3eaed')
    art=ax.imshow(np.ma.masked_equal(shares,0),aspect='auto',interpolation='nearest',cmap=cmap,norm=PowerNorm(.5,0,25))
    ax.set(xticks=[0,5,10,15,20,25,30,35,40,45,47],yticks=range(N),yticklabels=[band_name(j) for j in range(N)],xlabel='Layer index in increasing samz order')
    ax.set_title('Share of the predicted intensity in each slice',pad=13)
    ax.axvline(15.5,ls='--',color='white',lw=1.25)
    for j,mass in enumerate(shares):
        lo,median,hi=quantiles(mass)
        ax.add_patch(Rectangle((lo-.48,j-.455),hi-lo+.96,.91,fc='none',ec='white',lw=1.25))
        ax.scatter(median,j,marker='D',s=32,fc='white',ec=ink,lw=.9)
    fig.text(.853,.801,'Layers',ha='center',weight='bold')
    fig.text(.934,.801,'Test cosine',ha='center',weight='bold')
    for j in range(N):
        yp=.258+.525*(1-(j+.5)/N)
        fig.text(.853,yp,bands[j]['nonzero_layers'],va='center',ha='center',fontsize=11)
        fig.text(.934,yp,f"{float(score(j)['local_angular_cosine']):.3f}",va='center',ha='center',fontsize=11,
                 color=teal if j in range(1,7) else orange,weight='bold')
    cb=fig.colorbar(art,cax=fig.add_axes([.389,.163,.42,.017]),orientation='horizontal')
    cb.set_ticks([0,.25,1,4,9,16,25],labels=['0','0.25%','1%','4%','9%','16%','25%+'])
    cb.ax.tick_params(labelsize=9)
    fig.text(.048,.168,'White box    5th to 95th percentiles',weight='bold',color=teal)
    fig.text(.048,.132,'Diamond      Intensity-weighted median layer',color=mid)
    fig.text(.048,.079,'Left image is cropped for display. Gray cells have no modeled signal. The dashed line separates layers 0–15, where the alignment check failed.',size=10.2,color=mid)
    fig.text(.048,.040,'“Layers” counts any nonzero contribution across the full band. Test cosine is the measured-intensity-weighted mean local φ–μ similarity on 352 held-out settings.',size=10.2,color=mid)
    savefig(fig,'overview')

def sheet(j,bylayer,observed_sparse,sparse_layers,common):
    b=bands[j]
    row=y[j]
    win=slice(M*j,M*(j+1))
    src=observed_sparse[win]
    pred=sum([sparse_layers[win.start+i*N*M:win.stop+i*N*M] for i in range(48)])
    rg=gain[win]
    pred_g=pred.multiply(rg[:,None]).tocsr()
    obs=rate(src[:,common]).reshape(5,width).sum(0)
    uniform=bylayer[:,j].sum(1)
    adjusted=(bylayer[:,j]*row_gain[row][None,:,None]).sum(1)
    assert np.allclose(uniform.sum(0),rate(pred).reshape(5,width).sum(0))
    assert np.allclose(adjusted.sum(0),rate(pred_g).reshape(5,width).sum(0))
    lo,med,hi=quantiles(uniform.sum(1))
    frac=float(b['fraction_indices_0_15'])
    fig=plt.figure(figsize=(14.8,11.6))
    title(fig,f'{band_name(j)}    /    TF57 8.1 rows {row[0]}–{row[-1]}',
        f"{b['nonzero_layers']} layers contribute across this band     •     Middle 90% spans layers {lo}–{hi}     •     Median layer {med}     •     {frac:.1%} from layers 0–15")
    ax=fig.add_axes([.069,.692,.646,.135])
    for u,lab,c in [(obs,'Measured',ink),(uniform.sum(0),'Uniform',orange),(adjusted.sum(0),'Row gain',teal)]:
        ax.plot(x,u/1000,lw=1.65,label=lab,c=c)
    ax.set(xlim=(1.5,253.5),ylabel='Thousand counts/s',xticks=[2,50,100,150,200,253],xticklabels=[])
    ax.set_ylim(bottom=0);ax.grid(axis='y',alpha=.22)
    ax.legend(frameon=False,fontsize=9,loc='upper right')
    ax.set_title('Intensity along the slice, summed over five rows',size=11,pad=8)
    base_score=score(j);gain_score=score(j,'row_gain')
    fig.text(.754,.820,'Held-out angles',weight='bold',size=11)
    fig.text(.754,.786,'Local φ–μ cosine',size=10,color=mid)
    fig.text(.93,.786,f"{float(base_score['local_angular_cosine']):.3f}",ha='right',size=11,weight='bold')
    fig.text(.754,.749,'Predicted / measured',size=10,color=mid)
    for col,level,lab,row_score in [(orange,.723,'Uniform',base_score),(teal,.698,'Row gain',gain_score)]:
        fig.text(.754,level,lab,size=10,color=col)
        fig.text(.93,level,f"{float(row_score['ratio']):.2f}×",size=10,color=col,ha='right',weight='bold')
    ax=fig.add_axes([.069,.404,.646,.255])
    limit=np.percentile(uniform[uniform>0],99.75)
    art=ax.imshow(uniform,origin='lower',extent=(1.5,253.5,-.5,47.5),aspect='auto',interpolation='nearest',cmap='magma',
                  norm=PowerNorm(.5,0,limit))
    ax.set(ylabel='Layer index',xlabel='Detector column',yticks=[0,8,16,24,32,40,47],xticks=[2,50,100,150,200,253])
    ax.axhline(15.5,c=cyan,lw=1,ls='--')
    ax=fig.add_axes([.75,.404,.185,.255])
    share=100*uniform.sum(1)/uniform.sum()
    ax.barh(np.arange(48),share,height=.85,color=[orange if i<16 else teal for i in range(48)])
    ax.axhline(15.5,c=mid,lw=1,ls='--')
    ax.set(ylim=(-.5,47.5),xlabel='Share of band (%)',yticks=[0,8,16,24,32,40,47])
    ax.xaxis.set_major_locator(MaxNLocator(4))
    maps=[angular_sum(u).reshape(41,40) for u in [src,pred,pred_g]]
    top=max(a[common.reshape(41,40)].max() for a in maps)/1000
    extent=(proj[0].min()-.05,proj[0].max()+.05,proj[1].min()-.05,proj[1].max()+.05)
    for n,(a,lab) in enumerate(zip(maps,['TF57 measurement','All layers, uniform','All layers, row gain'])):
        ax=fig.add_axes([.070+.293*n,.115,.242,.19])
        ax.set_facecolor(muted)
        im=ax.imshow(np.where(common.reshape(41,40),a/1000,np.nan).T,origin='lower',extent=extent,aspect='auto',
                     cmap='inferno',interpolation='nearest',norm=PowerNorm(.5,0,top))
        ax.set(xlabel='φ (°)',ylabel='μ (°)')
        ax.set_title(lab,pad=7,size=11)
    cb=fig.colorbar(im,cax=fig.add_axes([.915,.115,.012,.19]))
    cb.set_label('Thousand counts/s');cb.ax.tick_params(labelsize=8)
    fig.text(.055,.039,'All 1,443 shared settings enter the plots. Middle heatmap uses uniform weights and a slice-specific square-root scale. Dashed line marks the alignment limit.',size=9.6,color=mid)
    fig.text(.055,.016,'The angular maps share one scale within the slice. Gray indicates unsupported motor settings. Only the scores above use the 352 reserved settings.',size=9.6,color=mid)
    savefig(fig,band_name(j))
if __name__=='__main__':
    with h5py.File(file('slices.h5'),'r') as h:
        a=h['registered'][:]
        ob=unpack(h['measured'])
        spl=unpack(h['layer_angular'])
        common=h['train'][:]|h['test'][:]
    overview(a)
    for j in range(N):sheet(j,a,ob,spl,common)

