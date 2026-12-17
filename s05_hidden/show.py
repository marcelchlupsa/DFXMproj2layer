"""Illustrate the strongest-only and unresolved cases without altering peak labels."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from evidence import *
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm,LinearSegmentedColormap
from matplotlib.patches import Rectangle
from PIL import Image
ink='#102e46';gray='#465e70';teal='#006e69';rust='#b33e1f';ice='#6df2ff';gold='#ffbe51'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':gray,'axes.titlecolor':ink,
    'axes.titleweight':'bold','xtick.color':gray,'ytick.color':gray,'axes.edgecolor':'#bacbd4'})
def finish(fig,name):
    fig.canvas.draw()
    for t in fig.texts:
        b=t.get_window_extent()
        assert b.x0>=0 and b.x1<fig.bbox.width and b.y0>0 and b.y1<fig.bbox.height,t.get_text()
    with (out/name).open('xb') as f:fig.savefig(f,format='png',dpi=175)
    plt.close(fig)
    with Image.open(out/name) as im:print(name,im.size);im.verify()
def title(fig,a,b):
    fig.text(.05,.945,a,size=20,weight='bold')
    fig.text(.05,.907,b,size=11.6,color=gray)
def p05():
    fig=plt.figure(figsize=(14,11))
    title(fig,'P05    /    What disappears if we keep only the tallest peak?',
     'TF57 8.1    •    column 125, row 100    •    4 × 4 detector bins    •    10 of 15 measured peaks pass the support and coverage checks.')
    x=627;which=np.flatnonzero((pos==x)&eligible)
    for j,(a,t) in enumerate([(obs[x],'Measured 8.1'),(model[x]*rg[x],'Layers 24–36 summed with row gain')]):
        ax=fig.add_axes([.078+.421*j,.552,.368,.295])
        im=ax.imshow(a.reshape(41,40).T,extent=[1.45,5.55,10.4,14.4],origin='lower',interpolation='nearest',aspect='auto',cmap='inferno',norm=PowerNorm(.5,0,max(obs[x].max(),model[x].max()*rg[x])))
        ax.set(xlim=(2.75,5.25),ylim=(11.16,13.6),xlabel='φ (°)',ylabel='μ (°)')
        ax.set_title(t,pad=10)
        for i in which:
            q=P['local_id'][i];u,v=xy[peak[i]]
            c=gold if tallest[i] else ice if D['good'][i] else '#fb99df'
            ax.scatter(u,v,s=170,marker='s' if tallest[i] else 'o',facecolor='none',edgecolor=c,lw=1.8)
            dx,dy={7:(-20,9),8:(-18,-16),9:(-23,-2),11:(-22,-9),13:(21,2),5:(2,18),2:(-14,15)}.get(q,(20,-3))
            ax.annotate(str(q),(u,v),xytext=(dx,dy),textcoords='offset points',color=c,size=10,ha='center',va='center',weight='bold',
                   bbox=dict(boxstyle='round,pad=0.13',fc='#151522',alpha=.87,ec='none'))
    fig.colorbar(im,cax=fig.add_axes([.883,.56,.012,.276]),label='Counts/s per angular setting')
    fig.text(.076,.476,'Gold square   Tallest (#8)',color='#8c5304',weight='bold')
    fig.text(.31,.476,'Cyan   Secondary with layer support',color=teal,weight='bold')
    fig.text(.646,.476,'Pink   Below match criteria (#9)',color='#863e75',weight='bold')
    fig.text(.075,.429,'Share of predicted intensity inside each measured peak',size=14,weight='bold')
    ax=fig.add_axes([.268,.138,.618,.254])
    a=D['full_share'][which]
    ax.imshow(a,aspect='auto',interpolation='nearest',vmin=0,vmax=1,cmap=LinearSegmentedColormap.from_list('d',['#f3f6f9','#7bccc4','#005451']))
    ax.set_xticks(range(13),layers);ax.set_yticks(range(len(which)),['']*len(which));ax.tick_params(length=0)
    ax.set_xlabel('Layer index',labelpad=4)
    for j,i in enumerate(which):
        yp=.138+.254*(1-(j+.5)/len(which))
        color='#8c5304' if tallest[i] else ink
        for left,t in zip([.081,.149,.226],[f"#{P['local_id'][i]}",f"{P['sample_max'][i]/float(pr['exposure_s']):.2f}",f'{meas[i]:.0f}']):
            fig.text(left,yp,t,ha='center',va='center',color=color,size=10,weight='bold' if tallest[i] else 'normal')
        for l in range(13):
            if a[j,l]>=.005:ax.text(l,j,f'{a[j,l]:.0%}',va='center',ha='center',size=9,color='white' if a[j,l]>.69 else ink)
            if l+24 in ids_for(i):ax.add_patch(Rectangle((l-.475,j-.445),.95,.89,fill=False,ec='#0087a3',lw=1.5))
    for left,t in zip([.081,.149,.226],['Peak','Max','Sum']):fig.text(left,.4,t,ha='center',size=10,weight='bold')
    fig.text(.05,.055,'Numbers mark measured maxima on both maps. Max and Sum use measured counts/s on shared angles. #7 carries more integrated signal than #8.',color=gray)
    fig.text(.05,.027,'Outlines show screened layer matches. All predicted overlap is retained in the percentages. A large fraction alone does not guarantee angular agreement.',color=gray)
    finish(fig,'secondary.png')
def panel(items,name,heading,sub):
    fig=plt.figure(figsize=(15,3.55*len(items)+2.3))
    title(fig,heading,sub)
    step=.77/len(items)
    for j,i in enumerate(items):
        rec=ablate(i)
        x=pos[i];u,v=choose(i);a,b=D['s'][[u,v]]
        core,halo=window(i)
        g=rg[x];left=layer_signal(x,L[a])*g;right=layer_signal(x,L[b])*g
        y=obs[x];z=model[x]*g
        u0,v0=divmod(peak[i],40)
        u1,v1=divmod(speak[b],40)
        h0=(u0+u1)//2; h1=(v0+v1)//2
        rect=[h0-3.5,h0+3.5,h1-3.5,h1+3.5]
        display=np.s_[h0-3:h0+4,h1-3:h1+4]
        vals=[y,z,left,right,np.maximum(z-right,0)]
        high=max(q.reshape(41,40)[display].max() for q in vals)
        top=.858-step*j
        fig.text(.045,top,f"({col[i]}, {row[i]})    /    peak {P['local_id'][i]}    /    L{L[a]} + L{L[b]}",weight='bold',size=12)
        delta=rec['neighborhood_delta']
        fig.text(.41,top,f"Neighborhood cosine     without L{L[b]}    {rec['neighborhood_without_layer']:.3f}      →      full    {rec['neighborhood_full']:.3f}      ({delta:+.3f})",
               weight='bold',color=teal if delta>0 else rust,size=11)
        for k,q in enumerate(vals):
            ax=fig.add_axes([.057+.177*k,top-.786*step,.145,.58*step])
            im=ax.imshow(q.reshape(41,40).T,origin='lower',cmap='inferno',aspect='auto',interpolation='nearest',norm=PowerNorm(.5,0,high))
            # Trace the exact measured domain using cell boundaries.
            for cell in np.flatnonzero(core):
                r,s=divmod(cell,40)
                for di,dj in [(-1,0),(1,0),(0,-1),(0,1)]:
                    if not core[cell+di*40+dj]:
                        ax.plot([r+di*.5-dj*.5,r+di*.5+dj*.5],[s+dj*.5-di*.5,s+dj*.5+di*.5],lw=1,c='#fbfdff')
            for src,marker,c in [(a,'s',ice),(b,'o',gold)]:
                ax.scatter(*divmod(speak[src],40),s=128,marker=marker,facecolors='none',edgecolors=c,lw=2)
            ax.axis(rect)
            tx=[h0-2,h0,h0+2];ty=[h1-2,h1,h1+2]
            ax.set_xticks(tx,[f'{xy[t*40,0]:.1f}' for t in tx])
            if k==0:
                ax.set_yticks(ty,[f'{xy[t,1]:.2f}' for t in ty]);ax.set_ylabel('μ (°)',size=9,labelpad=1)
            else:ax.set_yticks([])
            ax.tick_params(labelsize=8,pad=2,length=2)
            ax.set_title(['Measured 8.1','All 13 layers',f'L{L[a]} alone   {rec["main_layer_share"]:.0%}',f'L{L[b]} alone   {rec["offset_layer_share"]:.0%}',f'Without L{L[b]}'][k],size=10,pad=6)
        cb=fig.colorbar(im,cax=fig.add_axes([.934,top-.786*step,.009,.58*step]))
        cb.ax.tick_params(labelsize=8)
    fig.text(.045,.081,'Horizontal axis  φ (°)     •     White border   one measured DARLING peak     •     Cyan square and gold circle   maxima of two projected source peaks',size=10)
    fig.text(.045,.047,'Each row shares one square-root scale in counts/s. Layer shares use all predicted signal inside the white boundary. Predictions include the fixed row gain.',size=10,color=gray)
    finish(fig,name)
if __name__=='__main__':
    p05()
    panel([1388,1918],'neighbors.png','One measured peak, two candidate layer peaks',
       'P05 and the next detector row    /    Both show a main maximum near (4.30°, 12.55°) and weaker intensity near (4.40°, 12.35°).')
    panel([665,1229,712],'contrast.png','Does the second layer help explain the measurement?',
       'The first two examples improve with layer 30. The last example fits better when layer 34 is removed, despite a substantial overlap.')

