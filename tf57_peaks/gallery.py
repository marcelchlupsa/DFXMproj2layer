"""B1–B3 visual guide. Render from the frozen HDF5 and CSV outputs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from panel import path,h5py,np,csv
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.colors import PowerNorm,ListedColormap
from matplotlib.ticker import MaxNLocator
from PIL import Image

ink='#132f46';mid='#4c6476';teal='#007774';orange='#b7481f';purple='#684399';line='#dae3e8'
cyan='#6bf5ff';gold='#ffc857';white='#ffffff'
palette=['#62ccdb','#ffab69','#c199ff','#5bd5a1','#ff7899','#e1d460','#7e9ff4']
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':mid,'axes.titlecolor':ink,'axes.titleweight':'bold',
    'xtick.color':mid,'ytick.color':mid,'axes.edgecolor':'#bdcdd6','axes.spines.right':False,'axes.spines.top':False})
def read(name):
    with path(name).open() as f:return list(csv.DictReader(f))
def head(fig,t,s):
    fig.text(.052,.93,t,fontsize=20,weight='bold')
    fig.text(.052,.879,s,fontsize=11.5,color=mid)
def save(fig,n):
    fig.canvas.draw()
    for artist in fig.texts:
        box=artist.get_window_extent()
        if box.x0<0 or box.x1>fig.bbox.width or box.y0<0 or box.y1>fig.bbox.height:
            raise ValueError(artist.get_text())
    with path(n+'.png').open('xb') as f:fig.savefig(f,format='png',dpi=160)
    plt.close(fig)
    with Image.open(path(n+'.png')) as im:
        print(n,im.size)
        im.verify()

with h5py.File(path('catalog.h5'),'r') as h:
    a={k:v[:] for k,v in h['acquisition'].items()}
    pk={m:h[m+'/peaks'][:] for m in ('single','darling','mixture')}
    lab=h['darling/assigned'][:]
    fitted=h['mixture/model_components'][:]
    shape_error=h['mixture/shape_residual'][:]
    shifts=h['mixture/heldout_predictions'][:]
signal=a['signal']
motor=a['motors_deg']
extent=(np.median(motor[0,0])-.05,np.median(motor[0,-1])+.05,
        np.median(motor[1,:,0])-.05,np.median(motor[1,:,-1])+.05)
def rows(i,m):
    return pk[m][pk[m]['panel_id']==i+1]
def frame(ax,arr,i,cmap='inferno',norm=None,window=None):
    if norm is None:norm=PowerNorm(.5,0,max(12.,signal[i].max()))
    ax.imshow(arr.T,origin='lower',extent=extent,cmap=cmap,norm=norm,interpolation='nearest',aspect='auto')
    if window is None:
        pos=np.where(signal[i]>0)
        if len(pos[0]):
            coords=motor[:,pos[0],pos[1]]
            lo,hi=coords.min(1),coords.max(1)
            size=np.maximum(hi-lo+.50,[1.3,1.2])
            left=np.clip((hi+lo-size)/2,[extent[0],extent[2]],[extent[1],extent[3]]-size)
            window=(left[0],left[0]+size[0],left[1],left[1]+size[1])
        else:window=extent
    ax.set(xlim=window[:2],ylim=window[2:])
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.tick_params(labelsize=8)
def cross(ax,i):
    if signal[i].any():
        ax.scatter(*a['com_deg'][i],marker='x',c=white,s=68,lw=2.1,zorder=8)
def ellipses(ax,v):
    for row in v:
        q,u=np.linalg.eigh(row['cov_deg2'])
        ax.add_patch(Ellipse(row['center_deg'],*2*np.sqrt(q),angle=np.rad2deg(np.arctan2(*u[::-1,0])),
                fc='none',ec=cyan,lw=1.5))
        ax.scatter(*row['center_deg'],marker='+',s=90,lw=1.8,c=cyan)

def example():
    i=0
    fig,axs=plt.subplots(1,3,figsize=(14.6,9.0))
    fig.subplots_adjust(left=.063,right=.97,top=.788,bottom=.455,wspace=.19)
    head(fig,'One projection pixel, two ways to separate the signal',
         'TF57 8.1   /   P01 at column 89, row 85   /   61 retained angular samples   /   4,501.125 counts')
    v=rows(i,'darling')
    g=rows(i,'mixture')
    A=lab[pk['darling']['panel_id']==i+1]
    mask=np.where(signal[i]>0,1+A.argmax(0),0)
    frame(axs[0],signal[i],i)
    cross(axs[0],i)
    frame(axs[1],mask,i,cmap=ListedColormap(['#101e30']+palette),norm=plt.Normalize(0,7))
    for j,row in enumerate(v):
        axs[1].text(*row['center_deg'],str(j+1),ha='center',va='center',fontsize=9,weight='bold',
            bbox=dict(fc='white',ec=ink,boxstyle='circle,pad=.22',lw=.65))
    frame(axs[2],signal[i],i)
    ellipses(axs[2],g)
    for ax,t in zip(axs,['Measurement and whole COM','DARLING   /   7 domains','Gaussian mixture   /   2 components']):
        ax.set_title(t,fontsize=12,pad=10)
        ax.set_xlabel('φ (°)')
    axs[0].set_ylabel('μ (°)')
    fig.text(.056,.362,'DARLING domain',size=10.5,weight='bold')
    for j in range(7):
        x=.266+j*.103
        fig.text(x,.362,str(j+1),size=10,color=ink,ha='center',weight='bold',bbox=dict(fc=palette[j],ec='none',boxstyle='round,pad=.29'))
        for y,k in [(.313,'sample_max'),(.27,'assigned_sum')]:
            val=v[k][j]
            winner=val==v[k].max()
            fig.text(x,y,f'{val:,.1f}',ha='center',color=teal if winner else ink,size=11,weight='bold' if winner else 'normal')
    fig.text(.056,.313,'Highest sample',size=10.5,color=mid)
    fig.text(.056,.27,'Integrated counts',size=10.5,color=mid)
    fig.text(.056,.185,'Domain 2 has the tallest sample. Domain 4 carries the most total signal.',size=14,color=teal,weight='bold')
    fig.text(.056,.12,'White × marks the center of mass. The middle panel colors every retained sample by its uphill destination. Cyan outlines show one fitted standard deviation.',color=mid)
    fig.text(.056,.073,'The outer panels use the same square-root intensity scale. The mixture divides counts fractionally. Neither panel establishes the number of physical domains.',color=mid)
    save(fig,'example')

def overview():
    fig,axs=plt.subplots(3,4,figsize=(15.2,11.9))
    fig.subplots_adjust(left=.060,right=.967,top=.81,bottom=.11,wspace=.26,hspace=.43)
    head(fig,'The 12-pixel TF57 panel','TF57 8.1   /   φ horizontally, μ vertically (degrees)   /   Each crop uses its own square-root intensity scale.')
    for i,ax in enumerate(axs.flat):
        d=rows(i,'darling');g=rows(i,'mixture')
        frame(ax,signal[i],i)
        for v in d:ax.scatter(*v['center_deg'],s=62,fc='none',ec=gold,lw=1.2,marker='o')
        for v in g:ax.scatter(*v['center_deg'],s=70,c=cyan,lw=1.6,marker='+')
        cross(ax,i)
        ax.set_title(f"P{i+1:02}   ({a['column'][i]}, {a['row'][i]})     {len(d)} D   /   {len(g)} G",size=10.8,pad=7)
        if i==11:ax.text(.5,.5,'No retained signal',color=white,transform=ax.transAxes,ha='center')
    fig.text(.06,.053,'Gold circles   DARLING (D)          Cyan +   Gaussian mixture (G)          White ×   Whole COM          Titles give the detector bin and detection counts.',size=11,color=mid)
    save(fig,'panel')

def preprocessing():
    fig=plt.figure(figsize=(14.8,9.4))
    head(fig,'What survives background suppression?', 'B1    /    Panel locations and measured intensity before and after the 12-count cut    /    4 × 4 detector bins')
    ax=fig.add_axes([.062,.192,.308,.593])
    ax.imshow(a['zsum'],cmap='inferno',norm=PowerNorm(.5,0,2800),interpolation='nearest')
    ax.contour(a['full_sweep_valid'],[.5],colors=['#6a849b'],linewidths=.55)
    positions=[(68,72),(104,69),(116,83),(151,59),(144,107),(103,143),(66,116),(180,100),(68,95),(153,157),(91,34),(109,185)]
    for i,(x,y) in enumerate(zip(a['column'],a['row'])):
        ax.scatter(x,y,s=14,facecolor=cyan,edgecolor=ink,linewidth=.6)
        ax.annotate(f'{i+1:02}',(x,y),xytext=positions[i],color=white,weight='bold',size=9,
            ha='center',va='center',arrowprops=dict(arrowstyle='-',color=cyan,lw=.9,shrinkB=2))
    ax.set(xlim=(54,193),ylim=(197,24),xlabel='Column (bins)',ylabel='Row (bins)')
    ax.set_title('Measured 8.1 Z-sum',pad=11)
    for j,i in enumerate([0,10]):
        vmax=signal[i].max()
        for k,data in enumerate([a['corrected'][i],signal[i]]):
            ax=fig.add_axes([.454+k*.266,.54-.345*j,.215,.246])
            frame(ax,np.maximum(data,0),i,window=(2.0,4.1,12.05,14.12) if j==0 else (2.65,4.07,11.2,12.6))
            ax.set_xlabel('φ (°)');ax.set_ylabel('μ (°)')
            ax.set_title(f'P{i+1:02}   /   '+('Before cut' if k==0 else f'{(data>0).sum()} retained samples'),size=11,pad=8)
    fig.text(.055,.092,'Left    Outline from all 11 settings. P12 is inside that mask and has no retained signal at 8.1.',size=10.7,color=teal,weight='bold')
    fig.text(.055,.047,'Right    The background is subtracted in both columns. Negative values are hidden here. Each pair shares one square-root scale. The catalog also stores the original binned counts.',size=9.8,color=mid)
    save(fig,'preprocessing')
if __name__=='__main__':
    example()
    overview()
    preprocessing()

