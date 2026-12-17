from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
import json,matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Rectangle
from scipy.ndimage import gaussian_filter
out=local('full' if '--full' in sys.argv else 'six_layers')
r=json.loads((out/'metrics.json').read_text())
with h5py.File(out/'comparison.h5','r') as f:
    D={k:v[:] for k,v in f.items()}
ids=D['layer_index'];n=len(ids)
title='Full 48-layer stack' if n==48 else 'Six-layer pilot'
ink='#142f48'; teal='#006d71'; rust='#ad4223'; mid='#516677'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':10,'axes.titleweight':'bold','axes.edgecolor':'#b7c8ce','axes.spines.right':False,'axes.spines.top':False})
names=['column','geometry','registered']
labels=['Fixed column','Inclined path','Registered path']
colors=[mid,rust,teal]
def header(fig,t,s):
    fig.text(.055,.934,t,fontsize=19,weight='bold')
    fig.text(.055,.884,s,fontsize=11,color=mid)
def save(fig,key):
    with (out/(key+'.png')).open('xb') as f:fig.savefig(f,format='png',dpi=160)
    plt.close(fig)
# Registration and observed displacements
fig,axs=plt.subplots(1,2,figsize=(12,6.6))
fig.subplots_adjust(top=.77,bottom=.25,left=.085,right=.96,wspace=.24)
header(fig,'A2    /    Where does each layer land on TF57?',title+'   •   Offsets relative to the center of a layer image   •   4 × 4 bins   •   Positive row points down')
H=D['heldout_offsets'];T=D['training_offsets']
for j,ax in enumerate(axs):
    ax.grid(alpha=.22)
    for i,k in enumerate(names):
        P=r['model_params'][k]
        ax.plot(z[ids],P[j]-127.5+P[4+j]*d[ids],label=labels[i],color=colors[i],lw=2,ls=[':','--','-'][i])
    for pts,c,lab,mark in [(T,mid,'Training maximum','o'),(H,'#b3482b','Held-out maximum','x')]:
        ax.scatter(pts[:,1],pts[:,3+j],s=26,marker=mark,color=c,label=lab,zorder=5)
    ax.set(title=['Column displacement','Row displacement'][j],xlabel='samz (µm)',ylabel='Offset (analysis bins)')
    ax.xaxis.set_major_locator(MaxNLocator(6))
    if j:ax.invert_yaxis()
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.085),ncol=5,frameon=False)
fig.text(.055,.05,'Dots and crosses show independent correlation maxima. Weak or ambiguous matches can land far from the fitted path.',fontsize=10)
save(fig,'registration')
# Full intensity comparison
fig,axs=plt.subplots(1,4,figsize=(14,7.3))
fig.subplots_adjust(top=.80,bottom=.2,left=.055,right=.98,wspace=.13)
header(fig,'A3    /    Measured and forward-projected Z-sums',title+'   •   TF57 redo scan 8.1   •   All 1,443 shared φ–μ samples   •   One common square-root scale')
Z=D['measured']; limit=np.percentile(Z[Z>0],99.5)
for i,(ax,key,heading) in enumerate(zip(axs,['measured']+names,['TF57 8.1']+labels)):
    ax.imshow(D[key],cmap='inferno',norm=PowerNorm(.5,0,limit),interpolation='nearest')
    ax.set_title(heading,pad=9)
    ax.set(xlim=(35,220),ylim=(249,5),xlabel='Column (bins)')
    if i:ax.set_yticks([])
    else:ax.set_ylabel('Row (bins)')
    if i:ax.text(.5,-.22,'Test cosine  %.3f'%r[key]['test']['spatial_cosine'],ha='center',transform=ax.transAxes,weight='bold',color=colors[i-1])
fig.text(.055,.044,'Common crop. Each model uses one gain from training channels. Scores use the 352 held-out channels only. Brighter values clip at %.0f counts/s.'%limit,fontsize=10)
save(fig,'zsums')
# Angular and spatial validation
fig,axs=plt.subplots(2,3,figsize=(12.6,9.7))
fig.subplots_adjust(top=.815,bottom=.12,left=.074,right=.96,hspace=.40,wspace=.28)
header(fig,'A3    /    Does the registered stack predict the signal?',title+'   •   Angular maps integrate over the detector. Spatial maps use the 352 held-out channels.')
sel=D['test']|D['train']
A=D['angular_measured'];B=D['angular_registered']
a=D['test_measured'];b=D['test_registered']
for j,(u,v) in enumerate([(A,B),(a,b)]):
    hi=np.percentile(u[sel] if j==0 else u[u>0],99.5)
    for i,(im,label) in enumerate(zip((u,v,v-u),('TF57 8.1','Registered projection','Prediction − measurement'))):
        ax=axs[j,i]
        ax.set_facecolor('#dde6e9')
        ax.set_title(label)
        if not j:
            im=np.where(sel,im,np.nan).T
            extent=(proj[0].min()-.05,proj[0].max()+.05,proj[1].min()-.05,proj[1].max()+.05)
            ax.set(xlabel='φ (°)',ylabel='μ (°)')
        else:
            extent=(-.5,255.5,255.5,-.5)
            ax.set(xlabel='Column (bins)',ylabel='Row (bins)')
        art=ax.imshow(im,interpolation='nearest',origin='lower' if not j else 'upper',extent=extent,aspect='auto',cmap='RdBu_r' if i==2 else 'inferno',vmin=-hi if i==2 else 0,vmax=hi)
        if j:ax.set(xlim=(35,220),ylim=(234,10))
        cb=fig.colorbar(art,ax=ax,fraction=.045,pad=.03)
        cb.ax.tick_params(labelsize=8)
fig.text(.055,.038,'Units are counts/s after a fitted gain. Gray indicates unsupported angles. Red residuals indicate overprediction. Limits use measured 99.5th percentiles.',size=9.5)
save(fig,'residuals')

