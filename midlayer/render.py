"""Run from the project root with the DARLING interpreter."""
from pathlib import Path
import numpy as np
import h5py, darling
from scipy.ndimage import label
from scipy.stats import theilslopes
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.ticker import MaxNLocator
out=Path(__file__).resolve().parent
src=out.parent/'ccm_survey'
name='energy_mosa_quenched_midlayer'
with np.load(src/(name+'_sums.npz')) as a:
    theta=a['ccmth']
    z=a['signal']
assert z.shape==(11,256,256) and np.allclose(np.diff(theta),.0032,atol=1e-6)
for j in range(11):
    with np.load(src/f'{name}_{j+1}.1.npz') as plane:
        assert np.array_equal(plane['signal'],z[j])
S=z.sum(0)
# The first moment along ccmth commutes with summing phi and mu.
data=np.ascontiguousarray(z.transpose(1,2,0))
t=darling.properties.mean(data,theta[None,:]).reshape(256,256)
v=(S>=300)&((z>0).sum(0)>=3)
v[[0,-1]]=False
labels,n=label(v,np.ones((3,3)))
v &= np.bincount(labels.ravel())[labels]>=12
assert np.max(np.abs(t[v]-np.average(theta[None,:].repeat(v.sum(),axis=0),axis=1,weights=data[v])))<1e-9
hist,edges=np.histogram(t[v],bins=100,weights=S[v])
j=hist.argmax()
ref=round(float(edges[j:j+2].mean()),5)
keep=v & ((z[0]+z[-1])<.1*S) & (z.argmax(0)>0) & (z.argmax(0)<10)
eps=np.where(keep,1e6*np.deg2rad(t-ref)/np.tan(np.deg2rad(ref)),np.nan)
row=4*np.arange(256)+1.5
rows=keep.sum(1)>=15
med=np.nanmedian(eps[rows],axis=1)
m,b,*_=theilslopes(med,row[rows],method='joint')
fit=m*row+b
res=eps-fit[:,None]
mx=int(np.ceil(np.nanpercentile(abs(res),98)/50))*50
print('ref, valid, fit rows, slope, intercept, limits',ref,keep.sum(),rows.sum(),m,b,mx)
print('residual',np.nanpercentile(res,[2,50,98]),'residual slope',theilslopes(np.nanmedian(res[rows],axis=1),row[rows])[0])
with h5py.File(out/'midlayer.h5','x') as f:
    for k,a in dict(ccmth_deg=theta,zsums=z,total=S,ccmth_centroid_deg=np.where(v,t,np.nan),relative_microstrain=eps,trend_microstrain=fit,residual_microstrain=res).items():
        f.create_dataset(k,data=a,compression='gzip')
    f.attrs.update(source=name,reference_deg=ref,binning=4,slope_microstrain_per_raw_row=m,intercept_microstrain=b,normalization='none',darling=darling.__version__)
ink='#142e43'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'font.size':11,'axes.edgecolor':'#9aaab5'})
fig=plt.figure(figsize=(14,10),facecolor='white')
fig.text(.042,.944,'CuAlMn   /   Quenched midlayer',fontsize=23,weight='bold')
fig.text(.042,.903,'Background-suppressed Z-sums     •     41 φ × 40 μ exposures per channel     •     4 × 4 binning     •     No flux normalization',fontsize=13)
gs=fig.add_gridspec(3,4,left=.042,right=.963,bottom=.102,top=.842,hspace=.34,wspace=.055)
for i,im in enumerate([*z,S]):
    ax=fig.add_subplot(gs[i//4,i%4])
    top=np.percentile(im[44:216],99.94)
    ax.imshow(im[44:216],cmap='inferno',norm=PowerNorm(.5,vmin=0,vmax=top),interpolation='nearest')
    ax.axis('off')
    ax.set_title(f'{i+1}.1     {theta[i]:.5f}°' if i<11 else 'Sum of all 11 channels',loc='left',fontsize=12.5,weight='bold',pad=7)
fig.text(.042,.055,'Each panel uses its own square-root intensity scale to show weak features. Labels give scan number and ccmth.',fontsize=11)
fig.text(.042,.028,'Same detector region throughout   •   Columns 0–1023, rows 176–863   •   18,040 frames overall',fontsize=10,color='#405d71')
fig.savefig(out/'midlayer_zsums.png',dpi=180)
plt.close(fig)
fig=plt.figure(figsize=(11,7.9),facecolor='white')
fig.text(.075,.935,'CuAlMn   /   Midlayer strain after vertical gradient removal',fontsize=19,weight='bold')
fig.text(.075,.883,f'Quenched   •   ccmth₀ = {ref:.5f}°   •   Removed row slope {m:+.3f} µε per raw pixel   •   4 × 4 binning',fontsize=12)
ax=fig.add_axes([.084,.17,.745,.65])
ax.set_facecolor('#e6ebef')
plot=ax.imshow(res,extent=(-.5,1023.5,1023.5,-.5),cmap='RdBu_r',vmin=-mx,vmax=mx,interpolation='nearest')
ax.set_ylim(863.5,175.5)
ax.set(xlabel='Detector column (raw pixels)',ylabel='Detector row (raw pixels)')
cb=fig.colorbar(plot,cax=fig.add_axes([.858,.208,.022,.57]),extend='both',label='Residual strain (µε)')
cb.locator=MaxNLocator(nbins=7);cb.update_ticks()
fig.text(.075,.066,'Gray indicates masked bins. The fit subtracts a line through row medians and can remove real strain.',fontsize=10.5)
fig.text(.075,.035,'The reference is the intensity-weighted mode of the ccmth centroids. Colors saturate at ±'+str(mx)+' µε.',fontsize=10.5)
fig.savefig(out/'midlayer_strain.png',dpi=200)
