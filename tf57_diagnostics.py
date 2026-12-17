from pathlib import Path
import h5py,numpy as np
from scipy.stats import theilslopes
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent/'tf57'
with h5py.File(root/'TF57_DARLING.h5','r') as f:
    eps=f['interior_microstrain'][:]
    hist=f['histogram_weight'][:]; edges=f['histogram_edges_deg'][:]
    t=f['ccmth_com_deg'][:]; ref=f.attrs['reference_ccmth_deg']
    prof=f['ccmth_profile'][:]; sig=f['integrated'][:]
    mid=f.attrs['median_ccmth_deg']
    valid=f['valid'][:]; width=np.sqrt(f['covariance_deg2'][:,:,2,2])
    print('Profile width std deg',np.nanmedian(width))
    print('Energy and angular edge >10%',((f['energy_edge_fraction'][:]>=.1)&valid).sum(),((f['angular_edge_fraction'][:]>=.1)&valid).sum())
row=np.arange(256)*4+1.5
idx=np.where(np.isfinite(eps).sum(axis=1)>=15)[0]
med=np.nanmedian(eps[idx],axis=1)
m,b,*_=theilslopes(med,row[idx],method='joint')
trend=m*row+b
res=eps-trend[:,None]
print('slope per detector pixel',m,'intercept',b,'residual 2/98',np.nanpercentile(res,[2,98]))
with h5py.File(root/'TF57_row_diagnostic.h5','x') as h:
    h['row_trend_microstrain']=trend
    h['residual_microstrain']=res
    h.attrs['method']='Theil-Sen line through row medians with >=15 interior bins. Diagnostic only.'
fig=plt.figure(figsize=(13,6))
gs=fig.add_gridspec(2,3,width_ratios=[1.6,1,1],hspace=.55,wspace=.29,left=.08,right=.97,top=.82,bottom=.15)
fig.text(.05,.92,'TF57   /   How much of the apparent strain follows detector height?',fontsize=17,weight='bold')
ax=fig.add_subplot(gs[0,0])
ax.fill_between((edges[:-1]+edges[1:])/2,hist/1e6,step='mid',color='#7fbac6')
ax.axvline(ref,color='#b33d31',label=f'Mode  {ref:.5f}°')
ax.axvline(mid,color='#203f63',ls='--',label=f'Median  {mid:.5f}°')
ax.set_xlabel('ccmth centroid (°)');ax.set_ylabel('Million counts');ax.legend(frameon=False,fontsize=8)
ax=fig.add_subplot(gs[1,0])
ax.scatter(row[idx],med,s=6,c='#226676',label='Row median')
ax.plot(row[idx],trend[idx],color='#c24d28',label=f'Fit   {m:.2f} µε / pixel')
ax.set_xlabel('Detector row (raw pixels)');ax.set_ylabel('Relative strain (µε)');ax.legend(frameon=False,fontsize=9)
y,x=np.where(valid)
for j,(z,title) in enumerate([(eps,'Relative strain'),(res,'After row fit')]):
    ax=fig.add_subplot(gs[:,j+1])
    lim=100*np.ceil(np.nanpercentile(abs(z),98)/100)
    im=ax.imshow(z,cmap='RdBu_r',vmin=-lim,vmax=lim,interpolation='nearest')
    ax.set_xlim(x.min()-5,x.max()+5);ax.set_ylim(y.max()+5,y.min()-5)
    ax.set_title(title,weight='bold');ax.axis('off')
    fig.colorbar(im,ax=ax,orientation='horizontal',fraction=.05,pad=.03,label='Microstrain')
fig.text(.05,.025,'Diagnostic only. The fit can remove true sample strain as well as instrumental effects. Each map has its own color scale.',fontsize=10)
fig.savefig(root/'TF57_diagnostics.png',dpi=150)
