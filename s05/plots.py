from compare import *
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm
from darling import properties
from PIL import Image
ink='#153752';teal='#007e80';rust='#bc5426'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.spines.right':False,'axes.spines.top':False})
def finish(fig,name):
    dest=out/(name+'.png')
    with dest.open('xb') as f:fig.savefig(f,format='png',dpi=170,bbox_inches='tight')
    plt.close(fig)
    with Image.open(dest) as im:print(name,im.size);im.verify()
def peaks(s,k,src,w,writer):
    c=s.tocsr()
    nm=0;big=0
    for pos in np.flatnonzero(c.getnnz(1)):
        v=c[pos].toarray().reshape(41,40).astype('d')
        labels,n=properties.local_max_label(v,loop_outer_dims=False)
        li=labels.ravel()[v.ravel()>0].astype(int)
        assert li.min()>0
        mass=np.bincount(labels.ravel().astype(int),weights=v.ravel())[1:]
        hits=np.bincount(li)[1:]
        assert len(mass)==n and np.isclose(mass.sum(),v.sum())
        xy=np.array([np.bincount(li,weights=a[v>0]*v[v>0])[1:]/mass for a in proj])
        nm+=n;big+=int((hits>=3).sum())
        for q in range(n):writer.writerow([k,src,392//k+pos//w,8//k+pos%w,q+1,*xy[:,q],hits[q],mass[q]])
    print(k,src,nm,big)
def readbin(k,writer):
    with h5py.File(out/f'bin{k}.h5') as h:
        a=unpack(h['measured']);b=unpack(h['prediction']);rg=h['row_gain'][:]
        ny,w=h.attrs['shape'];fac=4//k
        by=unpack(h['by_layer'])
        assert abs(sum(by[i*ny*w:(i+1)*ny*w] for i in range(9))-b).sum()<1e-4
        peaks(a,k,'measured',w,writer);peaks(b,k,'sum',w,writer)
        group=[a,b,b.multiply(rg[:,None]).tocsr()]
        prof=[rate(v[:,common]).reshape(ny,w) for v in group]
        aperture=np.arange(ny*w).reshape(ny,w)[2*fac:3*fac,123*fac:124*fac].ravel()
        am=[angular_sum(v[aperture]).reshape(41,40)/fac**2 for v in group]
        layers=np.array([angular_sum(by[aperture+i*ny*w]).reshape(41,40)/fac**2 for i in range(9)])
        assert np.allclose(layers.sum(0),am[1])
        return prof,am,layers
def main():
    with (out/'peaks.csv').open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(['bin','source','detector_row','detector_column','label','phi','mu','cells','rate'])
        data={k:readbin(k,writer) for k in [1,2,4]}
    fig,axs=plt.subplots(3,2,figsize=(14,8),gridspec_kw={'width_ratios':[1.25,1]})
    fig.subplots_adjust(top=.86,wspace=.18,hspace=.45,bottom=.14)
    fig.suptitle('S05    /    TF57 8.1 and nine layers, 26–34',fontsize=19,weight='bold',y=.98)
    for j,k in enumerate(data):
        pro=data[k][0]
        for l,(ax,limits) in enumerate(zip(axs[j],[(8,1016),(400,560)])):
            for v,col,lab in zip(pro,[ink,rust,teal],['Measured','Uniform','Row gain']):
                ax.plot(np.arange(v.shape[1])*k+8+(k-1)/2,v.mean(0),lw=1.25,c=col,label=lab)
            ax.set_xlim(limits);ax.set_ylim(bottom=0);ax.grid(alpha=.2)
            ax.axvspan(499.5,503.5,color='#9364c9',alpha=.16)
            if not l:ax.set_ylabel(f'{k} × {k}     counts/s')
            if not j:ax.set_title(['Full width','Detail around P05'][l])
            if j==2:ax.set_xlabel('Saved detector column')
    fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.94),ncol=3,frameon=False)
    fig.text(.1,.025,'Mean over saved rows 392–411. Shared φ–μ settings only. Shading marks P05 columns. Thresholds for 1×1, 2×2, 4×4 are 42, 23, 12 counts.')
    finish(fig,'profiles')
    fig,axs=plt.subplots(3,4,figsize=(14,10))
    fig.subplots_adjust(top=.88,bottom=.13,hspace=.35,wspace=.25,right=.88)
    fig.suptitle('P05    /    Same detector area at three resolutions',fontsize=19,weight='bold',y=.97)
    extent=[1.45,5.55,10.4,14.4];mask=common.reshape(41,40)
    vmax=max(a[mask].max() for _,am,_ in data.values() for a in am)
    for j,k in enumerate(data):
        for l,a in enumerate(data[k][1]):
            ax=axs[j,l]
            im=ax.imshow(np.where(mask,a,np.nan).T,origin='lower',extent=extent,aspect='auto',interpolation='nearest',cmap='inferno',norm=PowerNorm(.5,0,vmax))
            ax.set_facecolor('#dce5ea')
            if j==0:ax.set_title(['Measured 8.1','Nine layers','Nine layers × row gain'][l])
            if l==0:ax.set_ylabel(f'{k} × {k}      μ (°)')
            if j==2:ax.set_xlabel('φ (°)')
        ax=axs[j,3]
        v=data[k][2].sum((1,2));ax.bar(list(ids),100*v/v.sum(),color=teal)
        ax.set_xticks(list(ids));ax.set_ylim(0,100);ax.grid(axis='y',alpha=.18)
        if j==0:ax.set_title('Layer shares (%)')
        if j==2:ax.set_xlabel('Layer')
    fig.colorbar(im,cax=fig.add_axes([.905,.25,.013,.47]),label='Mean counts/s per angular setting')
    fig.text(.08,.035,'Saved rows 400–403, columns 500–503. Average after thresholding. Square-root color scale. Gray lies outside the shared angular range.')
    finish(fig,'angular')
if __name__=='__main__':main()
