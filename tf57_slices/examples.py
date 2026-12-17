"""Four B1 anchors at four heights. All nonzero source layers are shown."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from figures import *

def anchors():
    with h5py.File(file('../tf57_peaks/panel.h5'),'r') as h:pid=h['pixel_id'][:]
    with h5py.File(file('slices.h5'),'r') as h:
        obs=unpack(h['measured'])
        stack=unpack(h['layer_angular'])
        signal=h['registered'][:].reshape(48,-1)
        ok=h['test'][:]|h['train'][:]
    with h5py.File(file('peaks.h5'),'r') as h:
        peaks=h['projection_peaks'][:]
    with h5py.File(file('support.h5'),'r') as h:screen=h['screened'][:]
    result=[]
    for n in [4,1,5,6]:
        num=pid[n-1]
        row,col=map(int,divmod(num,256))
        pos=index[num]
        assert pos>=0
        j=pos//M
        keep=peaks['pixel']==num
        block=stack[np.arange(48)*len(flat)+pos]
        b=angular_sum(block)
        a=obs[pos].toarray().ravel()*ok
        q=signal[:,pos]
        assert np.allclose(rate(block),q)
        ids=np.flatnonzero(q>0)
        mat=screen[keep][:,ids]
        residual=q[ids]-mat.sum(0)
        assert residual.min()>-1.e-4
        mat=np.vstack([mat,np.maximum(0,residual)])
        result.append(dict(point=f'P{n:02}',band=band_name(j),column=col,row=row,obs=a,pred=b,mask=ok,peaks=peaks[keep],
                            layers=ids,mat=mat,rate=q[ids],count=keep.sum()))
    return result

def rays(results):
    fig=plt.figure(figsize=(13.7,13))
    title(fig,'Four projection pixels across the stack',
          'TF57 8.1   /   One pixel per row of panels   /   Uniform layer weighting   /   All contributions on the shared φ–μ grid')
    cols=[.105,.367,.653];ww=[.197,.197,.306]
    for x0,w,t in zip(cols,ww,['Measured intensity','Sum of contributing layers','Layer share of prediction']):
        fig.text(x0+w/2,.831,t,ha='center',size=12,weight='bold')
    ex=(np.median(proj[0,0])-.05,np.median(proj[0,-1])+.05,np.median(proj[1,:,0])-.05,np.median(proj[1,:,-1])+.05)
    for i,obj in enumerate(results):
        yg=.659-.179*i
        fig.text(.019,yg+.091,obj['point'],size=12,weight='bold',color=teal)
        fig.text(.019,yg+.063,obj['band'],size=10,color=mid)
        hit=(obj['obs']+obj['pred'])>0
        a,b=proj.reshape(2,-1)[:,hit]
        left,right=a.min()-.17,a.max()+.17
        low,high=b.min()-.17,b.max()+.17
        mx=max(obj['obs'].max(),obj['pred'].max())
        for n,k in enumerate(['obs','pred']):
            ax=fig.add_axes([cols[n],yg,ww[n],.119])
            ang=np.where(obj['mask'],obj[k],np.nan).reshape(41,40)
            ax.set_facecolor(muted)
            ax.imshow(ang.T,extent=ex,origin='lower',aspect='auto',norm=PowerNorm(.5,0,mx),cmap='inferno',interpolation='nearest')
            ax.set(xlim=(left,right),ylim=(low,high))
            ax.yaxis.set_major_locator(MaxNLocator(4))
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.tick_params(labelsize=8.5)
            if n==0:
                ax.set_ylabel('μ (°)',labelpad=2)
                ax.scatter(*obj['peaks']['center_deg'].T,marker='o',s=33,edgecolor=cyan,facecolor='none',lw=.9)
                t=f"({obj['column']}, {obj['row']})   •   {obj['count']} detections"
            else:t=f"{len(obj['layers'])} layers   •   {cosine(obj['obs'],obj['pred']):.3f} cosine"
            ax.set_title(t,pad=6,size=9.6)
            if i==3:ax.set_xlabel('φ (°)')
        ax=fig.add_axes([cols[2],yg,ww[2],.119])
        xloc=np.arange(len(obj['layers']))
        total=obj['rate'].sum()
        selected=obj['mat'][:-1].sum(0)
        ax.bar(xloc,100*obj['rate']/total,width=.8,color='#bacdd7')
        ax.bar(xloc,100*selected/total,width=.8,color=teal)
        ax.set_xticks(xloc,obj['layers'],fontsize=8.6)
        ax.set_ylim(0,45);ax.set_yticks([0,10,20,30,40],['0','10%','20%','30%','40%'])
        ax.set_title(f"Predicted {total:,.0f}  /  measured {obj['obs'].sum():,.0f} counts/s",size=9.6,pad=6)
        ax.grid(axis='y',alpha=.22)
        if i==3:ax.set_xlabel('Layer index, nonzero contributions only')
    fig.text(.048,.047,'Cyan circles mark DARLING centers. Each angular pair shares a square-root scale. Teal bars show screened overlap with measured peaks. Gray adds the remaining signal.',size=9.7,color=mid)
    fig.text(.048,.021,'Layer labels are categorical. The last pixel has a small contribution from layer 40. Cosines here use the full shared grid at a single pixel.',size=9.7,color=mid)
    savefig(fig,'rays')

def matrices(results):
    fig=plt.figure(figsize=(14.7,11))
    title(fig,'Which layers overlap each measured DARLING peak?',
         'Each cell is a percentage of the pixel’s total prediction. The bottom row preserves all predicted intensity outside the matching criteria.')
    cm=plt.get_cmap('GnBu').copy()
    cm.set_bad('#edf1f4')
    for j,obj in enumerate(results):
        ax=fig.add_axes([.086+.478*(j%2),.518-.358*(j//2),.368,.269])
        block=100*obj['mat']/obj['rate'].sum()
        nr,nc=block.shape
        assert np.isclose(block.sum(),100.)
        im=ax.imshow(np.ma.masked_less_equal(block,0),norm=PowerNorm(.5,0,30),cmap=cm,aspect='auto',interpolation='nearest')
        ax.set_xticks(range(nc),obj['layers'],fontsize=9.5)
        ax.set_yticks(range(nr),[str(k) for k in obj['peaks']['local_id']]+['Rest'],fontsize=8.5)
        ax.set(xlabel='Contributing layer index',ylabel='Measured peak ID within pixel')
        ax.axhline(nr-1.5,color=ink,lw=1)
        ax.set_title(f"{obj['point']}   /   ({obj['column']}, {obj['row']})      {block[:-1].sum():.1f}% screened overlap",size=11.5,pad=10)
        for (iy,ix),v in np.ndenumerate(block):
            if v<=0:continue
            txt=f'{v:.1f}' if v>=.1 else '·'
            ax.text(ix,iy,txt,ha='center',va='center',color='white' if v>=12 else ink,fontsize=8.2 if v>=.1 else 11)
    cb=fig.colorbar(im,cax=fig.add_axes([.29,.086,.42,.013]),orientation='horizontal')
    cb.set_ticks([0,.3,2,5,10,20,30],labels=['0','0.3%','2%','5%','10%','20%','30%+'])
    cb.ax.tick_params(labelsize=8.5)
    fig.text(.048,.037,'Matching requires a common positive angular sample, centers within 0.15°, at least three native cells on each side and no angular-edge contact. A dot is below 0.1%.',size=9.7,color=mid)
    savefig(fig,'peak_layers')

if __name__=='__main__':
    examples=anchors()
    rays(examples)
    matrices(examples)
    detail=[]
    for a in examples:
        print(a['point'],cosine(a['obs'],a['pred']),len(a['layers']),a['rate'].sum(),a['obs'].sum())
        for n,layer_id in enumerate(a['layers']):
            detail.append(dict(pixel=a['point'],band=a['band'],column=a['column'],row=a['row'],layer=layer_id,
                samz_um=z[layer_id],uniform_rate=a['rate'][n],with_gain_rate=a['rate'][n]*row_gain[a['row']],
                share=a['rate'][n]/a['rate'].sum(),screened_rate=a['mat'][:-1,n].sum(),remaining_rate=a['mat'][-1,n]))
    table('examples.csv',detail)

