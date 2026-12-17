from pathlib import Path
import numpy as np,json
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
rows=sorted([r for r in json.load(open(out/'selected.json')) if r['axes']],key=lambda r:r['id'])
fig,axs=plt.subplots(3,3,figsize=(10.5,12.1))
fig.subplots_adjust(top=.895,left=.025,right=.975,bottom=.045,hspace=.34,wspace=.03)
fig.text(.05,.955,'Direct ccmth × μ    /    Background-suppressed sums',fontsize=18,weight='bold',color='#132e49')
fig.text(.05,.923,'Full field   •   Median background across ccmth removed   •   Individual square-root contrast',fontsize=11)
for ax,x in zip(axs.flat,rows):
    a=np.load(out/(x['id']+'.npz'));per=a['per'];theta=a['angles']
    name=x['id'].rsplit('_',1)[0]
    b=per.reshape(11,256,per.shape[1]//256,256,per.shape[2]//256).mean((2,4))
    b-=np.median(b,axis=(1,2))[:,None,None]
    b-=np.median(b,axis=0)
    sigma=1.4826*np.median(np.abs(b))
    z=np.where(b>4*sigma,b,0).sum(0)
    hi=np.percentile(z[10:-10,10:-10],99.93)
    print(name,round(sigma,2),round(hi,2),np.count_nonzero(z))
    ax.imshow(np.sqrt(z),cmap='inferno',vmin=0,vmax=np.sqrt(max(hi,6*sigma)),interpolation='nearest');ax.axis('off')
    ax.set_title(f"{name}   /   {x['scan']}\n{theta[0]:.5f}–{theta[-1]:.5f}°    ·    {x['shape'][0]} frames",fontsize=10.5)
fig.savefig(out/'direct_signal.png',dpi=145)
