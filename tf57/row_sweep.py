"""Descriptive display of the saved TF57 profile. No registration or new fits."""
import csv
from pathlib import Path
import h5py
import numpy as np
from PIL import Image
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle

base=Path(__file__).resolve().parent
def here(name):
    dest=(base/name).resolve()
    if dest.parent!=base:
        raise ValueError(dest)
    return dest

with h5py.File(here('TF57_DARLING.h5'),'r') as f:
    valid=f['valid'][:].astype(bool)
    data=f['ccmth_profile'][:].astype(float)*valid[:,:,None]
    ccmth=f['ccmth_deg'][:]
assert data.shape==(256,256,11) and np.isfinite(data).all()
row=data.sum(axis=1)
assert np.allclose(row.sum(axis=0),np.loadtxt(here('TF57_profile.csv'),delimiter=',',skiprows=1)[:,2],atol=.001,rtol=1e-9)
n=valid.sum(axis=1)
fraction=np.divide(row,row.sum(1)[:,None],where=row.sum(1)[:,None]>0,out=np.zeros_like(row))
assert np.allclose(fraction[n>0].sum(1),1)
total=data.sum(2)
bands=[(80,96),(160,176)]
stats=[]
for lo,hi in bands:
    z=row[lo:hi].sum(axis=0)
    count=int(n[lo:hi].sum())
    stats.append([lo,hi-1,count,z[7]/count,z[4]/count,z.sum()/count,100*z[7]/z.sum(),z.argmax()+1])
print('bands',stats)
print('Lower half fractions',row[128:].sum(axis=0)/row.sum(axis=0),row[128:].sum()/row.sum())
print('8.1 and 5.1',ccmth[7],ccmth[4])
ink='#152e44'
muted='#435e71'
teal='#006e72'
cyan='#67e1ec'
plt.rcParams.update({'text.color':ink,'axes.titlecolor':ink,'axes.titleweight':'bold',
    'axes.edgecolor':'#b7c8ce','axes.labelcolor':muted,'xtick.color':muted,'ytick.color':muted,
    'axes.titlesize':12,'font.size':10,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(15,9.25))
fig.text(.051,.933,'TF57    /    Where does the signal go as ccmth changes?',fontsize=20,weight='bold')
fig.text(.051,.882,'Projection redo    •    Measured data summed over φ and μ    •    Same valid bins at every setting    •    No row gain or flux correction',fontsize=11,color=muted)
grid=fig.add_gridspec(1,4,left=.063,right=.971,top=.796,bottom=.37,wspace=.15,width_ratios=[1,1,1,1.55])
axes=[fig.add_subplot(g) for g in grid]
norm=PowerNorm(.5,vmin=0,vmax=3200)
arts=[]
for j,(ax,m,title) in enumerate(zip(axes[:3],[data[:,:,7],data[:,:,4],total],
    ['8.1   /   5.97324°','5.1   /   5.96364°','Sum of all 11 scans'])):
    art=ax.imshow(m,cmap='inferno',norm=norm if j<2 else PowerNorm(.5,0,24000),
                  interpolation='nearest',aspect='auto')
    ax.set(xlim=(58,194),ylim=(229,28),xticks=[75,100,125,150,175],xlabel='Detector column')
    ax.set_title(title,pad=12)
    arts.append(art)
axes[0].set(ylabel='Detector row (4 × 4 analysis bins)',yticks=[40,80,120,160,200])
ax=axes[-1]
ax.set_facecolor('#e1e9ee')
mask=np.broadcast_to((n<15)[:,None],fraction.shape)
art=ax.imshow(np.ma.array(fraction*100,mask=mask),extent=(.5,11.5,255.5,-.5),interpolation='nearest',
              cmap='viridis',vmin=0,vmax=36,aspect='auto')
ax.set(ylim=(229,28),xticks=range(1,12),xlabel='Scan number within the sweep')
ax.set_title('Share of each row’s intensity',pad=12)
ax.add_patch(Rectangle((7.5,28),1,201,lw=1.45,edgecolor='#ffbf66',facecolor='none'))
for j,ax in enumerate(axes):
    if j: ax.set_yticks([])
    for idx,(lo,hi) in enumerate(bands):
        for y in [lo-.5,hi-.5]:
            ax.axhline(y,lw=.85,ls=(0,(4,3)),color=cyan if j<3 else 'white',alpha=.92)
        if j<3:
            ax.text(61,(lo+hi-1)/2,'AB'[idx],fontsize=10,color=cyan,weight='bold',va='center')
for l,r,artist,steps,labels in [
    (0,1,arts[0],[0,200,800,1800,3200],['0','200','800','1,800','3,200+']),
    (2,2,arts[2],[0,1500,6000,13500,24000],['0','1.5k','6k','13.5k','24k+']),
    (3,3,art,[0,9,18,27,36],['0%','9%','18%','27%','36%+'])]:
    x=axes[l].get_position().x0+.008
    right=axes[r].get_position().x1-.008
    cb=fig.colorbar(artist,cax=fig.add_axes([x,.290,right-x,.013]),orientation='horizontal')
    cb.set_ticks(steps,labels=labels)
    cb.ax.tick_params(labelsize=8.5)
fig.text(.052,.218,'Mean retained counts per valid bin',size=11,weight='bold',color=teal)
for xx,label in [(.365,'8.1'),(.48,'5.1'),(.59,'All 11'),(.72,'Share at 8.1'),(.895,'Strongest scan')]:
    fig.text(xx,.218,label,size=10,weight='bold',ha='center')
for j,(lo,hi,k,a,b,c,p,q) in enumerate(stats):
    y=.177-j*.039
    fig.text(.052,y,f"{'AB'[j]}     Rows {lo}–{hi}    ({k:,} valid bins)",size=10.5)
    for xx,label in [(.365,f'{a:,.0f}'),(.48,f'{b:,.0f}'),(.59,f'{c:,.0f}'),(.72,f'{p:.2f}%'),(.895,f'{q}.1')]:
        fig.text(xx,y,label,ha='center',size=11,weight='bold' if xx in (.365,.59) else 'normal')
fig.text(.052,.079,'The two single scans share a square-root count scale. The sum has a separate scale. Dashed lines mark the two example bands.',size=9.8,color=muted)
fig.text(.052,.046,'At right, each row sums to 100% across the sweep. Orange marks scan 8.1. Gray marks rows with fewer than 15 valid bins.',size=9.8,color=muted)
with here('row_sweep.png').open('xb') as f:
    fig.savefig(f,dpi=160,format='png')
plt.close(fig)
with Image.open(here('row_sweep.png')) as im:
    print(im.size)
    im.verify()
with here('row_sweep.csv').open('x',newline='') as f:
    w=csv.writer(f)
    w.writerow(['detector_row','valid_bins','all_counts']+[f'scan_{i}_counts' for i in range(1,12)])
    for i in range(len(n)):
        w.writerow([i,int(n[i]),row[i].sum(),*row[i]])

