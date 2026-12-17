from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from graph import *
import show
from show import plt,finish,ink,teal,gray,rust,gold,Rectangle
from matplotlib.colors import ListedColormap,LinearSegmentedColormap
show.out=work
def read(name):
    with (work/name).open() as f:return list(csv.DictReader(f))
pairs=read('pairs.csv')
steps=read('steps.csv')
def summary():
    fig=plt.figure(figsize=(14,14))
    fig.text(.05,.95,'S05    /    Can we follow one angular population between layers?',size=19,weight='bold')
    fig.text(.05,.914,'37 measured blends   •   36 distinct source pairs   •   4 × 4 detector bins   •   Layers 16–47   •   Layer evidence and projection evidence tested separately',color=gray,size=11)
    ax=fig.add_axes([.074,.355,.52,.47])
    controls=read('control.csv')
    keys=['connected','short','strict','shift_passes','shape_checks']
    M=np.array([[int(q[k]) if k!='shift_passes' else int(int(q[k])==4) for k in keys] for q in pairs])
    labs=['Any path\n0.15°','Short\n0.15°','Strict\n0.10°','All shifts\n0.15°','Shape\nchecks']
    ax.imshow(M,aspect='auto',cmap=ListedColormap(['#e8eef3','#087977']),interpolation='nearest')
    ax.set_xticks(range(5),[f'{l}\n{s} / 37' for l,s in zip(labs,M.sum(0))]);ax.xaxis.tick_top()
    ax.set_yticks(range(37),[f"{q['column']}, {q['row']}" for q in pairs],size=8.3)
    ax.set_xticks(np.arange(-.5,5),minor=True);ax.set_yticks(np.arange(-.5,37),minor=True)
    ax.grid(which='minor',color='white',lw=1);ax.tick_params(which='both',length=0,pad=4)
    for j,q in enumerate(pairs):
        if q['strict']==q['shape_checks']=='1' or q['column']=='125':
            col=rust if q['column']=='125' else '#1160a0'
            ax.add_patch(Rectangle((-.49,j-.46),4.98,.92,fill=False,ec=col,lw=1.5))
            ax.get_yticklabels()[j].set_color(col);ax.get_yticklabels()[j].set_weight('bold')
    ax.set_ylabel('8.1 detector bin  (column, row)',labelpad=10)
    fig.text(.64,.847,'What the checks mean',size=14,weight='bold')
    sections=[('Any path','Follow face neighbors through the stack.\nEach link is a reciprocal angular match.'),
              ('Short path','Path length is at most twice the straight\ndistance, without revisiting a voxel.'),
              ('Strict path','Use 0.10° steps and stay close to the\nline between the two angular centers.'),
              ('All shifts','Short paths survive ±1 column and ±1 row\nregistration tests on alternating layers.'),
              ('Shape checks','The second layer improves the 8.1 fit in\nthe measured peak and its neighborhood.')]
    for n,(t,b) in enumerate(sections):
        fig.text(.64,.799-.082*n,t,weight='bold',size=11.5)
        fig.text(.64,.761-.082*n,b,color=gray,size=10.7,linespacing=1.5)
    fig.text(.64,.384,'Blue outlines    Strict + both shape checks',color='#1160a0',weight='bold')
    fig.text(.64,.356,'Rust outlines    P05 and its neighbor',color=rust,weight='bold')
    ax=fig.add_axes([.082,.093,.392,.18])
    vals=read('settings.csv')[:6]
    for key,name,color in [('connected','Any path',gray),('short','Short path',teal)]:
        ax.plot([float(r['limit']) for r in vals],[int(r[key]) for r in vals],marker='o',lw=2,color=color,label=name)
    ax.set_ylim(0,37);ax.grid(alpha=.24);ax.legend(frameon=False,loc='upper left')
    ax.set_title('Sensitivity to the allowed angular step',pad=12)
    ax.set_xlabel('Maximum change per link (°)');ax.set_ylabel('Pairs out of 37')
    ax=fig.add_axes([.573,.093,.371,.18])
    for j,(label0,key) in enumerate([('Short','short'),('Strict','strict')]):
        for h,(val,name,color) in enumerate([(M[:,1+j].sum(),'Observed',teal),*( (np.mean([float(r[key]) for r in controls if int(r['block'])==b]),f'{b} × {b} shuffle',color) for b,color in [(4,'#c58533'),(8,'#7189a2')])]):
            ax.bar(j+(h-1)*.24,val,.22,color=color,label=name if j==0 else None)
            ax.text(j+(h-1)*.24,val+.45,f'{val:g}',ha='center',size=9)
    ax.set_xticks([0,1],['Short at 0.15°','Strict at 0.10°']);ax.set_ylim(0,23)
    ax.set_ylabel('Pairs out of 37');ax.set_title('Local orientation shuffle, 50 repeats',pad=12);ax.legend(frameon=False,loc='upper right',fontsize=9)
    fig.text(.077,.021,'Teal cells pass the indicated check. A connected path supports continuity but cannot uniquely identify a crystallite from one reflection.',color=gray)
    finish(fig,'summary.png')
def examples():
    fig=plt.figure(figsize=(15.6,12.2))
    fig.text(.046,.951,'Following the peaks through consecutive ex situ layers',size=20,weight='bold')
    fig.text(.046,.915,'The first three columns show native voxels. The last traces the same steps through φ and μ. Rings mark the two source peaks behind each 8.1 blend.',size=11.5,color=gray)
    cmap=LinearSegmentedColormap.from_list('path',['#1661a4','#088878','#d35d17'])
    for j,num in enumerate([621,1446,1388]):
        q=next(q for q in pairs if int(q['event'])==num)
        route='strict' if j<2 else 'relaxed'
        p=np.array([int(r['node']) for r in steps if int(r['event'])==num and r['route']==route])
        top=.855-.265*j
        jump=dist(C[p[:-1]],C[p[1:]])
        title=f"8.1 ({q['column']}, {q['row']})     /     L{Z[p[0]]} to L{Z[p[-1]]}     /     largest step {jump.max():.3f}°"
        fig.text(.046,top,title,size=13,weight='bold')
        fig.text(.62,top,'Strict path' if j<2 else 'P05    /    Relaxed to 0.175° only',color=teal if j<2 else rust,size=12,weight='bold')
        x0=int(np.mean(X[p]).round());y0=int(np.mean(Y[p]).round())
        z0=min(Z[p])
        color=cmap(np.linspace(0,1,len(p)))
        for n in range(3):
            ax=fig.add_axes([.06+.218*n,top-.199,.182,.151])
            l=z0+n
            sel=(Z==l)&ok&(abs(X-x0)<=4)&(abs(Y-y0)<=4)
            raw=np.full((9,9),np.inf)
            np.minimum.at(raw,(Y[sel]-y0+4,X[sel]-x0+4),dist(C[sel,None,:],C[p][None,:,:]).min(1))
            ax.imshow(np.where(np.isfinite(raw),.18+.82*np.exp(-raw/.13),0),vmin=0,vmax=1,cmap='Greys',extent=(x0-4.5,x0+4.5,y0+4.5,y0-4.5),interpolation='nearest',aspect='auto')
            for h,s in enumerate(p):
                if Z[s]!=l:continue
                ax.scatter(X[s],Y[s],s=167,facecolor=color[h],ec=ink if h==0 or h==len(p)-1 else 'white',lw=1.8 if h in (0,len(p)-1) else .7)
                ax.text(X[s],Y[s],str(h+1),color='white',size=7,ha='center',va='center',weight='bold')
            ax.set_title(f'L{l}    /    samz {z[l]:.1f} µm',size=10,pad=6)
            ax.set_xticks(x0+np.arange(-4,5,2));ax.set_yticks(y0+np.arange(-4,5,2))
            ax.tick_params(labelsize=8)
            if n==0:ax.set_ylabel('Layer row')
            if j==2:ax.set_xlabel('Layer column')
        ax=fig.add_axes([.762,top-.199,.20,.151])
        for h in range(len(p)-1):
            ax.plot(*C[p[h:h+2]].T,color=rust if jump[h]>.15 else gray,lw=1.8)
        ax.scatter(*C[p].T,c=color,edgecolors='white',s=135,zorder=3)
        ax.scatter(*C[p[[0,-1]]].T,facecolors='none',edgecolors=ink,s=173,zorder=4)
        for h,s in enumerate(p):ax.text(*C[s],str(h+1),color='white',ha='center',va='center',weight='bold',size=7,zorder=5)
        ax.set_title('Angular centers',size=10);ax.set_ylabel('μ (°)');ax.grid(alpha=.2);ax.margins(.15);ax.tick_params(labelsize=8)
        if j==2:ax.set_xlabel('φ (°)')
    fig.text(.047,.052,'The same step numbers appear in real and angular space. Darker voxels have a peak nearer in angle to the path. White voxels have no eligible peak.',size=10.5,color=gray)
    fig.text(.047,.025,'The bottom path requires a larger angular step and leaves layers 30–31. Grid cells are displayed in detector index units, not at physical aspect ratio.',size=10.5,color=gray)
    finish(fig,'paths.png')
if __name__=='__main__':summary();examples()
