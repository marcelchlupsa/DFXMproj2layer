"""B2 known-truth scores and measured-panel brightness check."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gallery import *

cases=['symmetric','area_height','skew','shoulder','separation_048','separation_028','separation_014','edge','noise']
labels=['One symmetric peak','Broad + narrow peaks','One skewed peak','Peak with shoulder','Pair  /  0.48° apart','Pair  /  0.28° apart','Pair  /  0.14° apart','Truncated at edge','Noise alone']
methods=['single','darling','mixture']
display=['Single Gaussian','DARLING','Gaussian mixture']
def validation():
    data=read('controls.csv')
    assert len(data)==9*8*3*7
    values=np.array([[sum(int(r['exact']) for r in data if r['threshold']=='12' and r['method']==m and r['case']==c)
                      for m in methods] for c in cases])
    fig=plt.figure(figsize=(14.6,9.15))
    head(fig,'Which patterns did each method recover?','B2    /    Eight realizations per case on the measured motor grid    /    12-count threshold    /    Known synthetic centers')
    ax=fig.add_axes([.192,.223,.343,.54])
    ax.imshow(values,cmap='GnBu',vmin=-1,vmax=9,aspect='auto')
    ax.set_xticks(range(3),['Single','DARLING','Mixture'])
    ax.set_yticks(range(9),labels)
    ax.tick_params(axis='both',length=0,pad=8,labelsize=11)
    ax.xaxis.tick_top()
    for (i,j),k in np.ndenumerate(values):
        ax.text(j,i,f'{k} / 8',ha='center',va='center',weight='bold',size=12,color='white' if k>4 else ink)
    ax.set_xticks(np.arange(-.5,3),minor=True)
    ax.set_yticks(np.arange(-.5,9),minor=True)
    ax.tick_params(which='minor',length=0)
    ax.grid(which='minor',color='white',linewidth=2)
    fig.text(.055,.834,'Correct count and every center within 0.15°',weight='bold',size=12)
    fig.text(.60,.834,'What the two-peak cases look like',weight='bold',size=12)
    with h5py.File(path('controls.h5'),'r') as h:
        for i,c in enumerate(['area_height','shoulder','separation_048','separation_028']):
            x=.603+(i%2)*.19
            y=.544-(i//2)*.32
            ax=fig.add_axes([x,y,.167,.208])
            sample=h[c+'/noisy'][0]
            truth=h[c+'/centers_deg'][0]
            frame(ax,np.where(sample>=12,sample,0),0,norm=PowerNorm(.5,0,310),window=(2.,3.95,11.85,13.1))
            ax.scatter(*truth.T,c=cyan,marker='+',s=90,lw=1.8)
            ax.set_title(labels[cases.index(c)],size=10.5,pad=8)
            if i>1:ax.set_xlabel('φ (°)')
            if not i%2:ax.set_ylabel('μ (°)')
    fig.text(.055,.119,'DARLING separated the 0.28° and 0.48° pairs. The automatic mixture rule merged them. Both methods missed the shoulder.',color=teal,weight='bold',size=11.3)
    fig.text(.055,.067,'Cyan + shows the generating centers. A successful count can still hide intensity or edge bias. The same noise and sub-step shifts were used for all three methods.',color=mid,size=10)
    save(fig,'controls')

def panel_comparison():
    stats=read('comparison.csv')
    gains=[x for x in read('row_gain.csv') if x['subset']=='heldout']
    x=np.arange(12)
    fig=plt.figure(figsize=(14.2,9.7))
    head(fig,'How stable are the peak counts and predicted brightness?', 'TF57 8.1   /   Same 12 panel locations throughout   /   The row gain multiplies the layer prediction only.')
    for j,m in enumerate(['darling','mixture']):
        ax=fig.add_axes([.066+j*.471,.563,.415,.21])
        vals=np.array([[int(a['k'+str(th)]) for a in stats if a['method']==m] for th in [8,12,16]])
        colors=ListedColormap(['#edf4f6','#c9e6e7','#8acbc9','#4caaaa','#007975','#04545b'])
        ax.imshow(vals,aspect='auto',cmap=colors,vmin=0,vmax=14,interpolation='nearest')
        ax.set(yticks=range(3),yticklabels=['8','12','16'],xticks=x,xticklabels=[f'{i+1:02}' for i in x])
        ax.set_title(display[j+1]+'   /   Number of detections',pad=11,size=12)
        if not j:ax.set_ylabel('Cut (counts)')
        for (yy,xx),k in np.ndenumerate(vals):
            ax.text(xx,yy,str(k),ha='center',va='center',color=ink if k<8 else white,weight='bold' if yy==1 else 'normal',fontsize=11)
        ax.set_xlabel('Panel ID')
    ax=fig.add_axes([.079,.196,.866,.225])
    for i,(key,col,label) in enumerate([('measured_rate',ink,'Measured 8.1'),('uniform_rate',orange,'Uniform'),('row_gain_rate',teal,'With row gain')]):
        y=np.array([float(p[key]) for p in gains])
        ax.bar(x+.24*(i-1),y,width=.226,label=label,color=col)
    ax.set_xticks(x,[f'P{i+1:02}' for i in x])
    ax.set_ylabel('Retained counts/s')
    ax.set_xlim(-.6,11.6)
    ax.set_axisbelow(True);ax.grid(axis='y',alpha=.22)
    ax.legend(ncol=3,frameon=False,loc='upper right')
    ax.set_title('Brightness on the original 352 A3 test angles',pad=11,size=12)
    fig.text(.058,.096,'Row gain reduces the absolute error at eight locations, increases it at three and leaves one unchanged. At P08 it increases an existing overprediction.',size=11.1,color=teal,weight='bold')
    fig.text(.058,.049,'P09 lies outside the shared signal range at these angles. P12 has no retained 8.1 signal. The panel was chosen from 8.1 and is exploratory.',size=10,color=mid)
    save(fig,'stability')
if __name__=='__main__':
    validation()
    panel_comparison()

