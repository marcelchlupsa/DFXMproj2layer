"""Apply the Darfix 7.1.1 GUI reference convention to DARLING moments."""
from pathlib import Path
import numpy as np,h5py
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from scipy.ndimage import gaussian_filter
root=Path(__file__).resolve().parent/'tf57'
with h5py.File(root/'moments_intermediate.h5','r') as f:
    data={k:v[:] for k,v in f.items()}
    attrs=dict(f.attrs)
valid=data['valid']; use=data['interior']
phi,mu,t=data['mean_deg'].transpose(2,0,1)
I=data['integrated']
a=data['ccmth_deg']
spec=data['ccmth_profile']
hist,bins=np.histogram(t[valid],bins=100,weights=I[valid].astype('d'))
imax=hist.argmax()
ref=round(float(bins[imax:imax+2].mean()),5)
median=np.nanmedian(t)
eps=np.deg2rad(t-ref)/np.tan(np.deg2rad(ref))*1e6
print('reference',ref,'median',median,'shift',np.deg2rad(median-ref)/np.tan(np.deg2rad(ref))*1e6)
print('strain percentiles',np.percentile(eps[use],[2,25,50,75,98]))
print('edge excluded',valid.sum()-use.sum(),'of',valid.sum())
attrs.update(reference_ccmth_deg=ref,reference_type='Darfix GUI weighted mode, 100 bins, 5 decimals',
    median_ccmth_deg=median,formula='1e6 * radians(ccmth_COM - ref) / tan(radians(ref))',
    caveats='Unnormalized. No optical gradient correction, registration or absolute strain reference.')
data.update(relative_microstrain=eps,interior_microstrain=np.where(use,eps,np.nan),
    histogram_weight=hist,histogram_edges_deg=bins,phi_deg=phi,mu_deg=mu,ccmth_com_deg=t)
with h5py.File(root/'TF57_DARLING.h5','x') as h:
    h.attrs.update(attrs)
    for k,z in data.items(): h.create_dataset(k,data=z,compression='gzip')
y,x=np.where(valid)
def extent(d): return (max(0,int(d.min())-6),min(256,int(d.max())+7))
x0,x1=extent(x); y0,y1=extent(y)
print('crop',x0,x1,y0,y1)
print('scan shifts from 5 (binned x,y)')
def corr(a,b):
    hp=lambda z:z-gaussian_filter(z,3)
    r=np.fft.irfft2(np.fft.rfft2(hp(a))*np.fft.rfft2(hp(b)).conjugate())
    q=np.array(np.unravel_index(r.argmax(),r.shape))
    return (q+128)%256-128
for i in range(11): print(i+1,*corr(spec[:,:,i],spec[:,:,4])[::-1])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'text.color':'#162b40','axes.labelcolor':'#162b40','axes.titleweight':'bold','axes.titlepad':10})
fig=plt.figure(figsize=(14,8.6),facecolor='white')
fig.text(.046,.94,'CuAlMn   /   TF57 quenched projection',fontsize=21,weight='bold')
fig.text(.046,.899,f'DARLING   •   11 ccmth settings × 41 φ × 40 μ     |     4 × 4 detector binning     |     intensity unnormalized     |     ccmth₀ = {ref:.5f}°',fontsize=12)
gs=fig.add_gridspec(1,5,left=.045,right=.974,top=.82,bottom=.18,wspace=.2)
def lim(z): return np.nanpercentile(z,[2,98])
L=np.ceil(np.percentile(abs(eps[use]),98)/100)*100
for i,(title,z,pal,limits,label) in enumerate([
    ('Integrated signal',np.where(valid,I,np.nan),'inferno',(0,np.percentile(I[valid],99)),'counts'),
    ('φ centroid',phi,'viridis',lim(phi),'degrees'),
    ('μ centroid',mu,'viridis',lim(mu),'degrees'),
    ('ccmth centroid',t,'coolwarm',ref+np.array([-1,1])*L*1e-6*np.rad2deg(np.tan(np.deg2rad(ref))),'degrees'),
    ('Relative strain',data['interior_microstrain'],'RdBu_r',(-L,L),'microstrain')]):
    ax=fig.add_subplot(gs[i]);ax.set_facecolor('#e9eff3')
    im=ax.imshow(z[y0:y1,x0:x1],cmap=pal,interpolation='nearest',vmin=limits[0],vmax=limits[1],extent=[4*x0,4*x1,4*y1,4*y0])
    ax.set_title(title,fontsize=13)
    if not i: ax.set_ylabel('Detector row (raw pixels)')
    else: ax.set_yticks([])
    ax.set_xticks(np.arange(100*np.ceil(x0/25),4*x1,100))
    cb=fig.colorbar(im,ax=ax,orientation='horizontal',fraction=.044,pad=.062,aspect=22)
    cb.set_label(label);cb.ax.tick_params(labelsize=8);cb.ax.xaxis.get_major_formatter().set_useOffset(False)
fig.text(.046,.089,'Detector column (raw pixels)   •   Original detector orientation. Gray indicates masked bins. Color limits clip the tails for contrast.',fontsize=10)
fig.text(.046,.052,'Strain excludes scan-edge signals. The reference is the intensity-weighted mode. Optical gradients and sample motion have not been corrected.',fontsize=10)
fig.savefig(root/'TF57_maps.png',dpi=180)
plt.close(fig)
fig,axs=plt.subplots(2,6,figsize=(14,8))
fig.suptitle('TF57   /   Integrated φ–μ signal by monochromator setting',weight='bold',fontsize=18)
for i,ax in enumerate(axs.flat[:11]):
    ax.imshow(np.log1p(spec[y0:y1,x0:x1,i]/25),cmap='inferno',vmin=0,vmax=np.log1p(np.percentile(spec[valid],99.8)/25),interpolation='nearest')
    ax.set_title(f'{i+1}.1    {a[i]:.5f}°');ax.axis('off')
ax=axs.flat[-1]
power=spec[valid].astype('d').sum(0)
ax.plot(a,power/1e6,'o-',color='#235a83')
ax.axvline(ref,c='#b43027',ls='--');ax.set_xlabel('ccmth (°)');ax.set_ylabel('Million counts');ax.set_title('Summed profile')
fig.text(.04,.03,'Same detector crop and logarithmic scale for every scan. Dashed line marks the weighted centroid mode.',fontsize=11)
fig.subplots_adjust(top=.87,bottom=.14,wspace=.3,hspace=.25)
fig.savefig(root/'TF57_sweep.png',dpi=150)
np.savetxt(root/'TF57_profile.csv',np.c_[np.arange(1,12),a,power],delimiter=',',header='scan,ccmth_deg,valid_integrated_counts',comments='',fmt=['%d.1','%.9f','%.3f'])
