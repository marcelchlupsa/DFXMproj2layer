"""Create one sheet per complete series and a comparison after all files are present."""
from pathlib import Path
import json,numpy as np,matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
rows=json.load(open(out/'selected.json'))
titles={'energy_mosa_quenched_midlayer':'Quenched   /   Midlayer candidate','energy_mosa_quenched_tf57_proj_redo':'Quenched   /   TF57 redo','energy_mosa_quenched_tf57_proj':'Quenched   /   TF57 first attempt','energy_mosa_RT_tf57_proj':'Room temperature   /   TF57'}
def plot(ax,z):
    top=np.percentile(z[8:-8,8:-8],99.9)
    ax.imshow(np.sqrt(z),cmap='inferno',vmin=0,vmax=np.sqrt(max(1,top)),interpolation='nearest')
    ax.axis('off')
def read(x):
    with np.load(out/(x['id']+'.npz')) as a:
        if 'raw' in a: raw=a['raw'].reshape(256,4,256,4).mean((1,3))
        else:raw=a['avg'].astype(float)
        return a['signal'].astype(float),raw
agg=[]
for key,title in titles.items():
    items=[x for x in rows if x['id'].rsplit('_',1)[0]==key]
    if not all((out/(x['id']+'.npz')).exists() for x in items):continue
    s,b=map(np.stack,zip(*(read(x) for x in items)))
    n=sum(x['shape'][0] for x in items)
    agg.append((title,key,s.sum(0),n))
    if (out/(key+'.png')).exists():continue
    print(title,n,s.sum())
    np.savez(out/(key+'_sums.npz'),signal=s,raw_block_mean=b,ccmth=[x['cc'] for x in items])
    for clean in [True,False]:
        count=len(items)
        nr,nc=(3,4) if count==11 else (2,4)
        fig,axs=plt.subplots(nr,nc,figsize=(13,3.7*nr+1.1))
        fig.subplots_adjust(top=1-.145*3/nr,left=.024,right=.976,bottom=.07,hspace=.29,wspace=.05)
        fig.text(.034,.95,title+'     |     '+('Background-suppressed Z-sums' if clean else 'Raw Z-sums'),weight='bold',fontsize=18,color='#193852')
        fig.text(.034,.905 if nr==3 else .89,key+f'     •     {n:,} frames     •     full detector, 4 × 4 binning',fontsize=11)
        for ax in axs.flat: ax.axis('off')
        for j,ax in enumerate(axs.flat):
            if j>count:break
            if j==count:
                label='All scans summed'
                z=s.sum(0) if clean else b.sum(0)
            else:
                x=items[j];label=f"{x['scan']}     {x['cc']:.5f}°"
                if x['shape'][0]!=items[0]['shape'][0]:label+='   (partial)'
                z=s[j] if clean else b[j]
            if clean: plot(ax,z)
            else:
                lo,hi=np.percentile(z[8:-8,8:-8],[20,99.94])
                ax.imshow(z,cmap='inferno',vmin=lo,vmax=hi,interpolation='nearest')
            ax.set_title(label,fontsize=12,weight='bold' if j==count else 'normal')
        note='Individual contrast for shape comparison. '+('Square-root scale after median background removal and 12-count cutoff.' if clean else 'Linear scale. Detector offsets remain.')
        if count==6:note+='  φ step = 0°. Scan 6.1 ended early.'
        fig.text(.035,.023,note,fontsize=10)
        fig.savefig(out/(key+('' if clean else '_raw')+'.png'),dpi=150)
        plt.close(fig)
if len(agg)==4 and not (out/'comparison.png').exists():
    fig,axs=plt.subplots(2,2,figsize=(10,11.5))
    fig.subplots_adjust(top=.883,left=.035,right=.965,bottom=.05,wspace=.06,hspace=.22)
    fig.text(.05,.952,'CuAlMn   /   Four stepped ccmth series',fontsize=21,weight='bold',color='#153751')
    fig.text(.05,.916,'All available frames summed per series   •   Full detector   •   Native image orientation',fontsize=11)
    for ax,(title,key,z,n) in zip(axs.flat,agg):
        plot(ax,z);ax.set_title(title+f'\n{n:,} frames'+('   •   φ fixed, final scan partial' if n==9263 else ''),fontsize=12)
    fig.text(.05,.016,'Median background removed. Independent square-root contrast. Image sizes are in detector coordinates.',fontsize=10)
    fig.savefig(out/'comparison.png',dpi=150)
