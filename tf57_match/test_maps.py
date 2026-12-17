"""Create one held-out A3 comparison from the stored prediction and row gain."""
from pathlib import Path
import sys
import json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import h5py
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from projection import local, cosine

out=local('full')
r=json.loads((out/'row_response.json').read_text())['registered']
with h5py.File(out/'comparison.h5','r') as h:
    a,b,s=(h[key][:] for key in ['test_measured','test_registered','local_registered'])
gain=np.genfromtxt(out/'row_profile.csv',delimiter=',',names=True)['registered_gain']
c=b*gain[:,None]
assert np.isclose(cosine(a,c),r['test']['spatial_cosine'])
assert np.isclose(c.sum(),r['test']['predicted_sum'])
assert np.isclose(np.sum(a*s)/a.sum(),r['test']['local_angular_cosine'])
ink,mid,teal='#142f48','#506677','#006d71'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':mid,'xtick.color':mid,'ytick.color':mid,
    'axes.titlecolor':ink,'axes.titleweight':'bold','font.size':10,'axes.edgecolor':'#c7d4da'})
fig,axes=plt.subplots(1,4,figsize=(14.4,7.6))
fig.subplots_adjust(left=.060,right=.977,top=.785,bottom=.282,wspace=.145)
fig.text(.050,.923,'A3    /    Does the layer stack predict TF57 8.1?',size=20,weight='bold')
fig.text(.050,.865,'352 held-out φ–μ settings   •   All 48 layers   •   Same registered path in both predictions   •   Gains estimated from training angles',size=11.8,color=mid)
norm=PowerNorm(.5,0,np.percentile(a[a>0],99.5))
titles=['Measured TF57','Uniform weighting','With smooth row gain','Local φ–μ similarity']
for i,(ax,data,title) in enumerate(zip(axes,[a,b,c,s],titles)):
    ax.set_title(title,pad=11,fontsize=12)
    if i==3:
        ax.set_facecolor('#e2e9ed')
        art=ax.imshow(np.ma.masked_where(a<=0,s),cmap='viridis',vmin=0,vmax=1,interpolation='nearest')
    else:
        inten=ax.imshow(data,cmap='inferno',norm=norm,interpolation='nearest')
    ax.set(xlim=(35,220),ylim=(241,5),xlabel='Column (bins)',xticks=[50,100,150,200])
    if i:
        ax.set_yticks([])
    else:
        ax.set_ylabel('Row (bins)')
    if i in [1,2]:
        ax.text(.5,-.195,f'Z-sum cosine  {cosine(a,data):.3f}',color=teal,weight='bold',ha='center',transform=ax.transAxes)
    if i==3:
        ax.text(.5,-.195,f'Signal-weighted mean  {np.sum(a*s)/a.sum():.3f}',color=teal,weight='bold',ha='center',transform=ax.transAxes)
cb=fig.colorbar(inten,cax=fig.add_axes([.085,.126,.615,.018]),orientation='horizontal')
cb.set_ticks([0,100,400,900,1600,2500,norm.vmax], labels=['0','100','400','900','1,600','2,500',f'{norm.vmax:,.0f}+'])
cb.ax.tick_params(labelsize=9)
cb=fig.colorbar(art,cax=fig.add_axes([.777,.126,.195,.018]),orientation='horizontal')
cb.ax.tick_params(labelsize=9)
fig.text(.05,.037,'First three panels show counts/s on a shared square-root scale. Gray marks pixels with no measured test signal. A row gain leaves local angular similarity unchanged.',color=mid,size=10)
with (out/'heldout.png').open('xb') as f:
    fig.savefig(f,format='png',dpi=160)
plt.close(fig)
with Image.open(out/'heldout.png') as im:
    print(im.size)
    im.verify()

