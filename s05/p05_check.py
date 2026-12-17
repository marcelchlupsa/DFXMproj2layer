from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent/'tf57_slices'
sys.path.insert(0,str(base))
from slices import *
out=base.parent/'s05'
maps=[]; peaks=[]
for k in [1,2,4]:
 with h5py.File(out/f'bin{k}.h5') as h:
  ny,w=h.attrs['shape'];f=4//k
  ix=np.arange(ny*w).reshape(ny,w)[2*f:3*f,123*f:124*f].ravel()
  mask=h['train'][:]|h['test'][:]
  arr=np.array([unpack(h[g])[ix].toarray() for g in ['measured','prediction']])
  arr[:,:,~mask]=0
  peaks.append(arr[0].argmax(1).reshape(f,f));maps.append(arr.mean(1))
  print(k,arr.sum(2),arr[0].argmax(1))
maps=np.array(maps)
for a in maps:
 print('totals',a.sum(1),'cos', (a*maps[2]).sum(1)/np.linalg.norm(a,axis=1)/np.linalg.norm(maps[2],axis=1),'max',a.max(1),'diff',abs(a-maps[2]).max(1))
from matplotlib import pyplot as plt
from PIL import Image
fig,axs=plt.subplots(1,3,figsize=(13,5.4))
fig.subplots_adjust(left=.07,right=.98,top=.78,bottom=.22,wspace=.26)
fig.suptitle('P05   /   Which measured angular sample is brightest?',fontsize=18,weight='bold',y=.96)
fig.text(.5,.85,'Each cell shows φ above μ in degrees. Matching colors indicate the same angular sample.',ha='center',fontsize=11)
ix=np.unique(np.concatenate([a.ravel() for a in peaks]))
colors=plt.get_cmap('Pastel2')
for ax,k,a in zip(axs,[1,2,4],peaks):
 f=len(a)
 ax.imshow(colors(np.searchsorted(ix,a)),interpolation='nearest')
 for r,c in np.ndindex(a.shape):
    p,m=proj.reshape(2,-1)[:,a[r,c]]
    ax.text(c,r,f'{p:.2f}°\n{m:.2f}°',ha='center',va='center',fontsize=11 if k==1 else 14,color='#152e42')
 def ticks(start):return [str(x) if k==1 else f'{x}–{x+k-1}' for x in range(start,start+4,k)]
 ax.set_xticks(range(f),ticks(500));ax.set_yticks(range(f),ticks(400))
 ax.set_title(f'{k} × {k}   /   {len(np.unique(a))} distinct maxima',pad=10)
 ax.set_xticks(np.arange(f+1)-.5,minor=True);ax.set_yticks(np.arange(f+1)-.5,minor=True)
 ax.grid(which='minor',color='white',lw=2);ax.tick_params(which='minor',length=0)
fig.text(.5,.088,'Saved detector columns run across and rows run down. All three panels cover the same 16 saved pixels.',ha='center')
fig.text(.5,.038,'Shared angles only. The brightest sample can change when two peaks are close in height or noise changes their ranking.',ha='center')
with (out/'p05_maxima.png').open('xb') as dest:fig.savefig(dest,format='png',dpi=160)
with Image.open(out/'p05_maxima.png') as im:im.verify()
print(ix)
