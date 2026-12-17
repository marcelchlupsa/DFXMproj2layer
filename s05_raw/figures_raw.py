from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from run import *
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm
from PIL import Image
teal='#007e80'
def finish(fig,name):
    dest=out/(name+'.png')
    with dest.open('xb') as f:fig.savefig(f,format='png',dpi=170,bbox_inches='tight')
    plt.close(fig)
    with Image.open(dest) as im:print(name,im.size);im.verify()

def main():
    data={};scores=[];checks=[]
    for k in [1,2,4]:
        with h5py.File(out/f'bin{k}.h5') as h:
            assert h.attrs['complete']
            ny,w=h.attrs['shape'];fac=4//k
            aperture=np.arange(ny*w).reshape(ny,w)[2*fac:3*fac,123*fac:124*fac].ravel()
            a=unpack(h['measured']);b=unpack(h['prediction']);rg=h['row_gain'][:]
            by=unpack(h['by_layer'])
            assert abs(sum(by[i*ny*w:(i+1)*ny*w] for i in range(13))-b).sum()<1e-5
            group=[a,b,b.multiply(rg[:,None]).tocsr()]
            am=[angular_sum(v[aperture]).reshape(41,40)/fac**2 for v in group]
            layers=np.array([angular_sum(by[aperture+i*ny*w]).reshape(41,40)/fac**2 for i in range(13)])
            assert np.allclose(layers.sum(0),am[1])
            data[k]=(None,am,layers)
            n=ny*w
            nine=sum(by[i*n:(i+1)*n] for i in range(2,11))
            for count,u in [(9,nine),(13,b)]:
                for mode,v in [('uniform',u),('row_gain',u.multiply(rg[:,None]).tocsr())]:
                    st=all_stats(a[:,test],v[:,test])
                    scores.append(dict(bin=k,layers=count,mode=mode,**st))
                    print(k,count,mode,round(st['local_angular_cosine'],4),round(st['ratio'],4))
            checks.append(dict(bin=k,raw_mean_sum=h.attrs['raw_p05_sum'],retained_mean_sum=am[0].ravel()[common].sum(),uniform=am[1].sum(),with_gain=am[2].sum(),nine_share=layers[2:11].sum()/layers.sum(),peak_count=sum(len(h[f'L{i}/peaks']) for i in ids)))
    print(checks)
    assert len(set(v['raw_mean_sum'] for v in checks))==1
    for name,items in [('scores',scores),('p05',checks)]:
        with (out/(name+'.csv')).open('x',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=items[0]);wr.writeheader();wr.writerows(items)
    fig,axs=plt.subplots(3,4,figsize=(14,10))
    fig.subplots_adjust(top=.88,bottom=.13,hspace=.35,wspace=.25,right=.88)
    fig.suptitle('P05    /    S05    /    Layers 24–36 at three resolutions',fontsize=19,weight='bold',y=.97)
    extent=[1.45,5.55,10.4,14.4];mask=common.reshape(41,40)
    vmax=max(a[mask].max() for _,am,_ in data.values() for a in am)
    for j,k in enumerate(data):
        for l,a in enumerate(data[k][1]):
            ax=axs[j,l]
            im=ax.imshow(np.where(mask,a,np.nan).T,origin='lower',extent=extent,aspect='auto',interpolation='nearest',cmap='inferno',norm=PowerNorm(.5,0,vmax))
            ax.set_facecolor('#dce5ea')
            if j==0:ax.set_title(['Measured 8.1','13 layers','13 layers × row gain'][l])
            if l==0:ax.set_ylabel(f'{k} × {k}      μ (°)')
            if j==2:ax.set_xlabel('φ (°)')
        ax=axs[j,3]
        v=data[k][2].sum((1,2));ax.bar(list(ids),100*v/v.sum(),color=teal)
        ax.set_xticks(list(ids)[::2]);ax.set_ylim(0,1.10*max(100*d[2].sum((1,2)).max()/d[2].sum() for d in data.values()));ax.grid(axis='y',alpha=.18)
        if j==0:ax.set_title('Layer shares (%)')
        if j==2:ax.set_xlabel('Layer')
    fig.colorbar(im,cax=fig.add_axes([.905,.25,.013,.47]),label='Mean counts/s per angular setting')
    fig.text(.04,.035,'Saved rows 400–403, columns 500–503. Bin first, then background correction and DARLING. Square-root color scale. Gray lies outside the shared angular range.',fontsize=9)
    finish(fig,'angular')

def detail():
    fig=plt.figure(figsize=(14,8))
    fig.suptitle('P05    /    Angular structure within one former 4 × 4 bin',fontsize=18,weight='bold',y=.98)
    data={}
    for k in [1,2,4]:
        with h5py.File(out/f'bin{k}.h5') as h:
            ny,w=h.attrs['shape'];fac=4//k
            ix=np.arange(ny*w).reshape(ny,w)[2*fac:3*fac,123*fac:124*fac].ravel()
            data[k]=[unpack(h[g])[ix].toarray().reshape(fac,fac,41,40) for g in ['measured','prediction']]
    mask=common.reshape(41,40)
    for j,lab in enumerate(['Measured 8.1','Sum of layers 24–36']):
        x0=.035+.493*j
        fig.text(x0,.895,lab,size=14,weight='bold',color=ink)
        mx=max(d[j][:,:,mask].max() for d in data.values())
        for k in [1,2,4]:
            fac=4//k
            dx={1:0,2:.30,4:.30}[k]
            top={1:.81,2:.81,4:.48}[k]
            span=.28 if k==1 else .14
            fig.text(x0+dx,top+.02,f'{k} × {k}',weight='bold')
            for r,c in np.ndindex(fac,fac):
                step=span/fac
                ax=fig.add_axes([x0+dx+c*step,top-(r+1)*step*1.75,step-.003,step*1.75-.006])
                im=ax.imshow(np.where(mask,data[k][j][r,c],np.nan).T,origin='lower',aspect='auto',interpolation='nearest',cmap='inferno',norm=PowerNorm(.5,0,mx))
                ax.set_facecolor('#dce5ea');ax.set_axis_off()
        fig.colorbar(im,cax=fig.add_axes([x0,.22,.268,.018]),orientation='horizontal').set_label('Counts/s')
    fig.text(.035,.085,'Detector layout follows saved rows 400–403 downward and columns 500–503 to the right. Within each square φ increases rightward and μ upward.',size=10)
    fig.text(.035,.045,'Each side uses a separate square-root scale, fixed across its three resolutions. All maps use the shared angular mask. Uniform prediction without row gain.',size=10)
    finish(fig,'detail')

if __name__=='__main__':
    main()
    detail()
