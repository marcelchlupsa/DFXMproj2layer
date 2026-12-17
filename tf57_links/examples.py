"""B4 angular and spatial illustrations, generated only from the saved tables."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from extract import local,h5py,np
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import FancyArrowPatch,Rectangle
from PIL import Image
from matplotlib.collections import LineCollection

ink='#122f48';mid='#50697a';teal='#006e70';rust='#ad491c';gold='#ffbd5a';cyan='#6dfff0';white='white';cloud='#e3edf0'
plt.rcParams.update({'text.color':ink,'axes.titlecolor':ink,'axes.labelcolor':mid,'xtick.color':mid,
    'ytick.color':mid,'axes.titleweight':'bold','font.size':10,'axes.edgecolor':'#c2d3da'})
with h5py.File(local('native.h5'),'r') as f:
    p=f['peaks'][:];mot=f['motors_deg'][:];mask=f['analyzed'][:]
    offsets=f['assignment_offsets'][:];angle=f['angular_index'][:];wt=f['assigned_counts'][:]
with h5py.File(local('screened.h5'),'r') as f:
    uid=f['group_id'][:];size=f['group_size'][:];all_links=f['candidates'][:]
links=all_links[all_links['retained']]
y,x=map(lambda a:a.astype(int),np.divmod(p['pixel_id'],256))
def obs(col,row):
    return np.flatnonzero((x==col)&(y==row))
def one(col,row,n):
    return obs(col,row)[n-1]
def image(col,row):
    m=np.zeros(1640)
    for k in obs(col,row):
        s=slice(offsets[k],offsets[k+1]);m[angle[s]]=wt[s]
    return m.reshape(41,40).T
def head(fig,t,s):
    fig.text(.052,.931,t,size=20,weight='bold')
    fig.text(.052,.877,s,color=mid,size=11.6)
def save(fig,name):
    fig.canvas.draw()
    for t in fig.texts:
        box=t.get_window_extent()
        assert box.x0>=0 and box.y0>=0 and box.x1<fig.bbox.width and box.y1<fig.bbox.height,t.get_text()
    with local(name+'.png').open('xb') as f:fig.savefig(f,format='png',dpi=160)
    plt.close(fig)
    with Image.open(local(name+'.png')) as im:
        print(name,im.size)
        im.verify()
extent=(np.median(mot[0,0])-.05,np.median(mot[0,-1])+.05,np.median(mot[1,:,0])-.05,np.median(mot[1,:,-1])+.05)
def draw(ax,col,row,window):
    ax.imshow(image(col,row),extent=extent,origin='lower',norm=PowerNorm(.5,0,415),
              cmap='inferno',interpolation='nearest',aspect='auto')
    ax.set(xlim=window[:2],ylim=window[2:],xlabel='φ (°)',ylabel='μ (°)')
    ax.tick_params(labelsize=8.7)
def badge(ax,peak,offset,color):
    a,b=peak['center_deg']
    ax.scatter(a,b,s=38,fc='none',ec=color,lw=1.5)
    ax.annotate(str(peak['local_id']),(a,b),xytext=offset,textcoords='offset points',
                bbox=dict(fc=color,boxstyle='circle,pad=.26',ec=ink,lw=.6),
                va='center',ha='center',weight='bold',size=9.2,
                arrowprops=dict(arrowstyle='-',lw=1,color=color,shrinkB=4))
def pair():
    fig=plt.figure(figsize=(14,8.85))
    head(fig,'Two neighboring pixels, seven detections each',
         'TF57 8.1   /   DARLING centers on measured φ–μ maps   /   Same square-root intensity scale   /   Numbers follow φ within each pixel')
    offsets0=[(-22,10),(-24,-13),(18,12),(0,24),(-25,0),(20,14),(20,11)]
    offsets1=[(-20,13),(-25,-12),(-22,16),(-20,10),(-4,-20),(8,24),(25,-3)]
    for j,(coords,good) in enumerate([(offsets0,[1,2,5]),(offsets1,[1,2,4])]):
        ax=fig.add_axes([.076+.477*j,.424,.407,.365])
        draw(ax,89+j,85,(2.00,4.03,12.19,14.00))
        ax.set_title(f'P0{j+1}    /    Column {89+j}, row 85',pad=10)
        for k,off in zip(obs(89+j,85),coords):
            badge(ax,p[k],off,cyan if p['local_id'][k] in good else white)
    fig.text(.058,.315,'Direct links kept',color=teal,weight='bold',size=13.5)
    fig.text(.54,.315,'Two more proposed links need review',color=rust,weight='bold',size=13.5)
    pairs=[(1,1),(2,2),(5,4)]
    for j,(a,b) in enumerate(pairs):
        first=p[one(89,85,a)];second=p[one(90,85,b)]
        dist=np.linalg.norm(first['center_deg']-second['center_deg'])
        fig.text(.059,.262-.05*j,f'{a}   →   {b}',weight='bold',color=teal,size=12)
        fig.text(.157,.262-.05*j,f'{dist:.3f}° apart',size=11)
        fig.text(.278,.262-.05*j,f"{first['assigned_sum']:,.0f}  →  {second['assigned_sum']:,.0f} counts",size=11)
    fig.text(.54,.262,'4  →  3',weight='bold',color=rust,size=11.8)
    fig.text(.617,.262,'P02 detection 5 is another possible match.',size=10.9)
    fig.text(.54,.212,'6  →  7',weight='bold',color=rust,size=11.8)
    fig.text(.617,.212,'Joining the groups would duplicate a detector pixel.',size=10.9)
    fig.text(.54,.155,'The remaining detections have no direct match in this pair.',size=10.3,color=mid)
    fig.text(.058,.070,'Cyan labels mark retained links across this boundary. White labels remain in the catalog. Counts are integrated over each detection’s assigned angular samples.',size=10.3,color=mid)
    save(fig,'neighbors')

def ambiguity():
    fig=plt.figure(figsize=(13.5,10.1))
    head(fig,'A local ambiguity around P01 detection 4',
         'The immediate match competes with a path through the row below. Detector layout is preserved. Each small map shows angle space.')
    order=[(89,85,4),(90,85,5),(89,86,6),(90,86,5)]
    axis=[]
    for j,(col,row,n) in enumerate(order):
        ax=fig.add_axes([.075+(j%2)*.498,.557-(j//2)*.363,.359,.241])
        axis.append(ax)
        draw(ax,col,row,(2.57,3.37,12.32,13.13))
        ax.set_title(f'Column {col}, row {row}    /    Detection {n}',size=11,pad=9)
        badge(ax,p[one(col,row,n)],(23,-16) if j==1 else (25,15),cyan)
        if j==1:badge(ax,p[one(col,row,3)],(-19,17),gold)
    for a,b in [(0,2),(2,3),(3,1)]:
        i,j=[one(*order[t]) for t in (a,b)]
        assert np.any(((links['a']==i)&(links['b']==j))|((links['a']==j)&(links['b']==i)))
    def arrow(a,b,c,style='-'):
        fig.add_artist(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=15,color=c,
            linewidth=2,linestyle=style,transform=fig.transFigure))
    arrow((.445,.676),(.522,.676),rust,'--')
    fig.text(.484,.70,'Review',size=10.4,color=rust,ha='center',weight='bold')
    arrow((.446,.315),(.522,.315),teal)
    arrow((.403,.504),(.403,.473),teal)
    arrow((.902,.473),(.902,.504),teal)
    fig.text(.055,.099,'At the top, the nearest center is 3 (0.122°). The three solid links instead lead to 5 (0.159° from the starting center).',weight='bold',size=11.4,color=teal)
    fig.text(.055,.050,'Both alternatives are saved. An indirect route through the neighborhood does not settle the direct match. The arrows show how to read the undirected links.',size=10.2,color=mid)
    save(fig,'ambiguity')

def neighborhoods():
    fig,axs=plt.subplots(2,3,figsize=(13.2,10.35))
    head(fig,'Where the P01 detections continue across the image',
        'Detector space   /   Each map follows a different DARLING detection from the same bin at column 89, row 85.')
    fig.subplots_adjust(top=.80,bottom=.155,left=.071,right=.968,hspace=.36,wspace=.155)
    for j,n in enumerate([1,2,4,5,6,7]):
        ax=axs.flat[j];key=uid[one(89,85,n)]
        take=uid==key
        img=np.full((256,256),np.nan)
        img[mask]=0.
        img[y[take],x[take]]=p['assigned_sum'][take]
        ax.set_facecolor(cloud)
        art=ax.imshow(img,interpolation='nearest',norm=PowerNorm(.5,0,1400),cmap='inferno')
        subset=links[uid[links['a']]==key]
        segments=[[(x[e['a']],y[e['a']]),(x[e['b']],y[e['b']])] for e in subset]
        ax.add_collection(LineCollection(segments,colors=cyan,linewidths=.65,alpha=.62))
        ax.scatter([89],[85],marker='s',facecolor='none',edgecolor=white,lw=1.6,s=117)
        ax.set_title(f'Detection {n}    /    {take.sum()} bins',pad=8,size=11)
        ax.set(xlim=(79.5,98.5),ylim=(98.5,77.5),xticks=[81,85,89,93,97],yticks=[79,83,87,91,95])
        if j%3==0:ax.set_ylabel('Row')
        if j>=3:ax.set_xlabel('Column')
    cb=fig.colorbar(art,cax=fig.add_axes([.14,.083,.71,.013]),orientation='horizontal')
    cb.set_ticks([0,50,200,450,800,1250]);cb.ax.tick_params(labelsize=8)
    fig.text(.055,.029,'Intensity in assigned counts. Cyan lines are retained links, white squares mark P01, gray is untested. Detection 3 stays isolated. Groups remain provisional.',size=10,color=mid)
    save(fig,'spatial')
if __name__=='__main__':
    pair()
    ambiguity()
    neighborhoods()

