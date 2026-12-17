from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from below import *
from show import plt,finish,title,teal,gray,ink,Rectangle
from matplotlib.colors import Normalize
def inspect_one(rec,t):
    x=(int(rec['row'])-98)*252+int(rec['column'])-2
    s=byid[int(rec['source_id'])]
    y=np.where(data[x]>=t*sigma,data[x],0.).astype(float)
    labels,_=properties.local_max_label(y.reshape(41,40),loop_outer_dims=False)
    indices=labels.ravel()
    j=indices[speak[s]]
    if j<=0:return 0,np.nan,False
    cell=indices==j
    center=np.average(xy[cell],axis=0,weights=y[cell])
    gap=dist(center,S['center_deg'][s])
    edge=cell.reshape(41,40)
    ok=cell.sum()>=3 and gap<=.15 and not (edge[[0,-1],:].any() or edge[:,[0,-1]].any())
    return int(cell.sum()),float(gap),bool(ok)

def read_location(rec):
    return (int(rec['row'])-98)*252+int(rec['column'])-2,byid[int(rec['source_id'])]
def probe():
    rows=[]
    for rec in results:
        for t in [3,3.5,4,5,6]:
            cells,gap,ok=inspect_one(rec,t)
            rows.append(dict(column=rec['column'],row=rec['row'],layer=rec['layer'],source_id=rec['source_id'],cutoff=t,support=cells,gap=gap,match=ok))
    table('thresholds.csv',rows)
    # Random-location diagnostic using every possible translation, excluding the true footprint.
    controls=[]
    for rec in results:
        x,s=read_location(rec)
        p0=speak[s]
        sub=A[s].indices
        r,c=np.unravel_index(sub,(41,40))
        i,j=np.indices((37-np.ptp(r),39-np.ptp(c)))
        offsets=((i.ravel()+2-r.min())*40+j.ravel()+1-c.min())
        shifted=sub[None,:]+offsets[:,None]
        keep=~np.isin(shifted,sub).any(1)&(obs[x,shifted]==0).all(1)
        dr=(shifted[keep,0]//40-sub[0]//40);dc=(shifted[keep,0]%40-sub[0]%40)
        top=p0+offsets[keep]
        for t in [3,4]:
            y=np.where(data[x]>=t*sigma,data[x],0.).astype(float)
            lab,_=properties.local_max_label(y.reshape(41,40),loop_outer_dims=False)
            z=lab.ravel()
            match=np.zeros(len(top),bool)
            for key in np.unique(z[top]):
                if key==0:continue
                cells=z==key
                if cells.sum()<3 or cells.reshape(41,40)[[0,-1],:].any() or cells.reshape(41,40)[:,[0,-1]].any():continue
                center=np.average(xy[cells],axis=0,weights=y[cells])
                e=z[top]==key
                match[e]=dist(center,S['center_deg'][s]+.1*np.stack([dr[e],dc[e]],1))<=.15
            controls.append(dict(column=rec['column'],row=rec['row'],source_id=rec['source_id'],cutoff=t,placements=len(top),match_fraction=float(match.mean())))
    table('weak_controls.csv',controls)
    for t in [3,3.5,4,5,6]:
        found=[r for r in rows if r['cutoff']==t and r['match']]
        print(t,len(found),len(set(a['source_id'] for a in found)),sum(r['match_fraction'] for r in controls if r['cutoff']==t))
def draw():
    fig=plt.figure(figsize=(14,11))
    title(fig,'What was below the 8.1 cutoff?',
        'Three layer peaks with no retained overlap at 6σ. Each row uses the same angular window across panels. White outlines mark the 3σ DARLING peak.')
    for j,(cx,cy) in enumerate([(156,99),(127,98),(167,100)]):
        rec=next(r for r in results if int(r['column'])==cx and int(r['row'])==cy and inspect_one(r,3)[2])
        x,s=read_location(rec)
        u,v=divmod(speak[s],40)
        high=inspect_one(rec,4)[2]
        y=data[x].astype(float)/sigma
        peakmap=A[s].toarray()[0]
        lab,_=properties.local_max_label(np.where(y>=3,y,0.).reshape(41,40),loop_outer_dims=False)
        border=lab.ravel()==lab.ravel()[speak[s]]
        assert border.sum()==inspect_one(rec,3)[0]
        top=.855-j*.252
        fig.text(.058,top,f'({cx}, {cy})    /    Layer {L[s]}    /    φ {xy[speak[s],0]:.2f}°    μ {xy[speak[s],1]:.2f}°',size=12,weight='bold')
        fig.text(.575,top,'Match at 4σ and 3σ' if high else 'Match at 3σ only',color=teal if high else ink,weight='bold',size=12)
        for l,vals in enumerate([peakmap/peakmap.max(),y,np.where(y>=6,y,0),np.where(y>=3,y,0)]):
            ax=fig.add_axes([.08+l*.22,top-.195,.163,.14])
            im=ax.imshow(vals.reshape(41,40).T,origin='lower',interpolation='nearest',aspect='auto',
                  cmap='magma' if not l else 'viridis',vmin=0 if l!=1 else -3,vmax=1 if not l else 7)
            for cell in np.flatnonzero(border):
                r,c=divmod(cell,40)
                for di,dj in [(-1,0),(1,0),(0,-1),(0,1)]:
                    if not border[cell+di*40+dj]:
                        ax.plot([r+di*.5-dj*.5,r+di*.5+dj*.5],[c+dj*.5-di*.5,c+dj*.5+di*.5],color='white',lw=1.4)
                if l==1:ax.text(r,c,f'{y[cell]:.1f}',ha='center',va='center',color='#071827',weight='bold',size=9)
            ax.axis([u-3.5,u+3.5,v-3.5,v+3.5])
            tx=[u-2,u,u+2];ty=[v-2,v,v+2]
            ax.set_xticks(tx,[f'{xy[t*40,0]:.1f}' for t in tx])
            if l==0:
                ax.set_yticks(ty,[f'{xy[t,1]:.2f}' for t in ty]);ax.set_ylabel('μ (°)')
            else:ax.set_yticks([])
            ax.tick_params(labelsize=8,length=2)
            ax.set_title(['Layer peak, relative','8.1 before cutoff (σ)','8.1 at 6σ','8.1 at 3σ'][l],size=10,pad=5)
            cb=fig.colorbar(im,cax=fig.add_axes([.249+l*.22,top-.192,.007,.134]))
            cb.ax.tick_params(labelsize=7,length=2)
    fig.text(.05,.076,'Horizontal axis  φ (°)     •     The first panel shows a single projected source peak. The other panels show measured 8.1 intensity in background σ units.',color=gray)
    fig.text(.05,.043,'The projection was resegmented over its full angular grid before cropping. Values above 7σ saturate for display. These are selected candidates.',color=gray)
    finish(fig,'weak.png')
if __name__=='__main__':probe();draw()
