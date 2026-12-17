"""Outline the sampled part of a registered projection line, using the measured samz values."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from scipy.ndimage import gaussian_filter
out=local('full' if '--full' in sys.argv else 'six_layers')
with h5py.File(out/'comparison.h5','r') as h:
    z0=h['z_um'][:];ids=h['layer_index'][:]
    X=h['path_x'][:];Y=h['path_y'][:]
    m=h['measured'][:];pred=h['registered'][:]
    sel=h['train'][:].ravel()
    support=sel|h['test'][:].ravel()
# Illustrative path chosen from training intensity only.
obs=observed()
tx=zsum(obs[sel])
y0,x0=np.unravel_index(gaussian_filter(tx,3).argmax(),tx.shape)
w,_=matrix_set()
samples=[]
for j,i in enumerate(ids):
    v=zsum(w[i][support]@layer(i))/times[i]
    x=X[j,x0]
    assert 0<x<255
    ix=int(x)
    samples.append((1-(x-ix))*v[:,ix]+(x-ix)*v[:,ix+1])
samples=np.asarray(samples)
center=(Y[:,y0]-127.5)*row_pitch
fig=plt.figure(figsize=(13,7.6))
gs=fig.add_gridspec(1,2,left=.068,right=.96,wspace=.22,width_ratios=[1,1.65],top=.79,bottom=.24)
ink='#173149';teal='#007373';red='#b74126'
fig.text(.045,.926,'A2    /    Which layer pixels contribute to one projection bin?',fontsize=18,weight='bold',color=ink)
fig.text(.045,.864,f'TF57 scan 8.1   •   Example bin (column {x0}, row {y0}) near the smoothed training maximum   •   {len(ids)} layers',size=12,color=ink)
a=fig.add_subplot(gs[0])
a.imshow(m,cmap='inferno',norm=PowerNorm(.5,0,np.percentile(m[m>0],99.7)),interpolation='nearest')
a.set(xlim=(46,200),ylim=(220,24),title='Measured Z-sum',xlabel='Column (4 × 4 bins)',ylabel='Row (4 × 4 bins)')
a.scatter(x0,y0,marker='+',c='cyan',s=310,lw=1.8)
a=fig.add_subplot(gs[1])
for zz in z:
    a.axhline(zz,lw=.4,color='#d0dde1',zorder=0)
xf=(np.arange(256)-127.5)*row_pitch
pos=(samples>0)
a.scatter(np.broadcast_to(xf,samples.shape)[pos],np.broadcast_to(z0[:,None],samples.shape)[pos],marker='s',s=9,c=np.sqrt(samples[pos]),cmap='magma_r',vmin=0,vmax=np.sqrt(np.percentile(samples[pos],99)),lw=0,label='Layer signal')
a.plot(center,z0,'-',lw=1.7,color=teal,label='Fitted path');a.scatter(center,z0,s=19,marker='o',fc='white',ec=teal)
a.axvline((y0-127.5)*row_pitch,color=red,ls=':',label='Same row index')
a.set(xlim=(-555,555),ylim=(z[0]-8,z[-1]+8),title='Layer signal along the sampled columns',xlabel='Layer row relative to image center (µm)',ylabel='samz (µm)')
a.legend(fontsize=9,loc='upper left',framealpha=.93)
fig.text(.05,.118,'The fitted path follows the column and row shifts estimated from training angles. Each circle marks a sampled layer. Gray lines show all layer centers.',size=10,color=ink)
fig.text(.05,.076,'Row distance uses the inclined-plane scale. Stage positions and array directions are shown as recorded. The path is an empirical registration estimate.',size=10,color=ink)
with (out/'ray.png').open('xb') as h:fig.savefig(h,format='png',dpi=160)
print(x0,y0,center)

