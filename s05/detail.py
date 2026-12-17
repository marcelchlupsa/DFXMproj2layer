from plots import *
def main():
    fig=plt.figure(figsize=(14,8))
    fig.suptitle('P05    /    Angular structure within one former 4 × 4 bin',fontsize=18,weight='bold',y=.98)
    data={}
    for k in [1,2,4]:
        with h5py.File(out/f'bin{k}.h5') as h:
            ny,w=h.attrs['shape'];fac=4//k
            ix=np.arange(ny*w).reshape(ny,w)[2*fac:3*fac,123*fac:124*fac].ravel()
            data[k]=[unpack(h[g])[ix].toarray().reshape(fac,fac,41,40) for g in ['measured','prediction']]
    mask=common.reshape(41,40)
    for j,lab in enumerate(['Measured 8.1','Sum of layers 26–34']):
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
if __name__=='__main__':main()
