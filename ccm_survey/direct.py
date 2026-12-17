from pathlib import Path
import numpy as np,json
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
rows=[r for r in json.load(open(out/'selected.json')) if r['axes']]
rows.sort(key=lambda r:(r['id']))
fig,axs=plt.subplots(3,3,figsize=(10.5,12.1))
fig.subplots_adjust(top=.895,left=.025,right=.975,bottom=.045,hspace=.34,wspace=.03)
fig.text(.05,.955,'Direct ccmth × μ scans    /    Z-sums',fontsize=20,weight='bold',color='#132e49')
fig.text(.05,.923,'All frames per scan   •   Full detector   •   Linear contrast adjusted independently',fontsize=11)
fig2,B=plt.subplots(9,11,figsize=(18,15))
fig2.subplots_adjust(top=.923,left=.13,right=.99,bottom=.042,wspace=.025,hspace=.19)
fig2.text(.035,.96,'Direct ccmth scans    /    μ sums at each setting',fontsize=19,weight='bold')
for i,(ax,x) in enumerate(zip(axs.flat,rows)):
    a=np.load(out/(x['id']+'.npz'));z=a['raw'];per=a['per'];theta=a['angles']
    assert np.array_equal(per.sum(0),z)
    name=x['id'].rsplit('_',1)[0]
    lo,hi=np.percentile(z,[45,99.93])
    ax.imshow(z,cmap='inferno',vmin=lo,vmax=hi,interpolation='antialiased');ax.axis('off')
    ax.set_title(f"{name}   /   {x['scan']}\n{theta[0]:.5f}–{theta[-1]:.5f}°    ·    {x['shape'][0]} frames",fontsize=10.5)
    lim=np.percentile(per,[53,99.96])
    for j,im in enumerate(per):
        a2=B[i,j];a2.imshow(im,cmap='inferno',vmin=lim[0],vmax=lim[1]);a2.axis('off')
        a2.set_title(f'{theta[j]:.5f}°',fontsize=8,pad=1)
        if j==0:a2.text(-.05,.5,name+'\n'+x['scan'],ha='right',va='center',transform=a2.transAxes,fontsize=10)
fig2.text(.03,.014,'Independent contrast per row. Each tile sums all available μ exposures at its measured ccmth.',fontsize=11)
fig.savefig(out/'direct_zsums.png',dpi=155)
fig2.savefig(out/'direct_planes.png',dpi=155)
