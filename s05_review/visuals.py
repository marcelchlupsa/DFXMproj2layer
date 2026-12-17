from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from counts import *
import show
from show import plt,finish,ink,teal,gray,rust,Rectangle
from matplotlib.colors import PowerNorm
from scipy.stats import norm
show.out=root
def explain():
    fig=plt.figure(figsize=(13.8,7.9))
    fig.text(.05,.925,'How DARLING labels P05 peak 13',fontsize=20,weight='bold')
    fig.text(.05,.87,'Start at the red square, the predicted maximum of the layer 31 peak. At each step, move to the brightest higher neighbor.',size=11)
    i=1388;x=pos[i]
    assert (x==627 and peak[i]==1141)
    for j,sig in enumerate([obs[x],model[x]*rg[x]]):
        ax=fig.add_axes([.09+.463*j,.283,.383,.48])
        mat=sig.reshape(41,40)
        ax.imshow(mat.T,origin='lower',interpolation='nearest',aspect='auto',cmap='Blues',norm=PowerNorm(.55,0,220))
        ax.set_xticks(range(26,32),[f'{xy[t*40,0]:.2f}' for t in range(26,32)])
        ax.set_yticks(range(18,24),[f'{xy[t,1]:.2f}' for t in range(18,24)])
        ax.axis([25.5,31.5,17.5,23.5]);ax.set_xlabel('φ (°)');ax.set_ylabel('μ (°)')
        ax.set_title(['Measured 8.1    /    one label','Layer sum    /    two labels'][j],pad=13,fontsize=13)
        for r in range(26,32):
            for c in range(18,24):
                a=mat[r,c]
                if a>0:ax.text(r,c,f'{a:.1f}',ha='center',va='center',size=10.5,color='white' if a>87 else ink)
        for (u,b),color in [((29,19),rust),((28,21),teal)]:
            ax.add_patch(Rectangle((u-.465,b-.465),.93,.93,ec=color,lw=2.5,fill=False))
        if not j:
            for start,end in [((29,19.19),(29,19.80)),((28.82,20.2),(28.18,20.8))]:
                ax.annotate('',xy=end,xytext=start,arrowprops=dict(arrowstyle='-|>',lw=2,mutation_scale=14,color='#d44619'))
        cap=['38.9  →  56.1  →  219.0 counts/s','21.3 and 103.5 counts/s are both local maxima'][j]
        fig.text(.282+.463*j,.169,cap,ha='center',size=12,color=teal,weight='bold')
    fig.text(.05,.086,'Each cell is one φ–μ setting. Blank cells have zero retained signal. The same eight-neighbor rule applies to the measurement and the model.',size=10,color=gray)
    fig.text(.05,.048,'The prediction includes row gain. The highlighted angular positions come from the layer model. Spatially adjacent detector bins play no part in this labeling.',size=10,color=gray)
    finish(fig,'climb.png')
def diagnostics():
    fig=plt.figure(figsize=(14.2,7.5))
    fig.text(.05,.92,'S05    /    What changes at 3σ?',size=20,weight='bold')
    fig.text(.05,.862,'Original σ = 1.926 counts. The central part of the background distribution looks Gaussian, but the positive tail is heavier than the negative tail.',size=11)
    ax=fig.add_axes([.083,.238,.364,.50])
    w=v[side].ravel()
    xx=np.arange(-4.5,5.05,.16)
    hist,b=np.histogram(w,bins=xx)
    centers=(b[1:]+b[:-1])/2
    ax.stairs(hist/len(w)/.16,b,color=teal,lw=1.75,label='Measured side strips')
    ax.plot(centers,norm.pdf(centers,0,1),'--',color=ink,lw=1.6,label='Unit Gaussian')
    ax.axvline(3,ls=':',lw=1.8,c=rust)
    ax.set_yscale('log');ax.set_ylim(5.e-6,.8);ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(.01,.65),fontsize=9)
    ax.set_title('Background on a log scale',pad=14)
    ax.set_xlabel('Background-corrected intensity / original σ')
    ax.set_ylabel('Probability density')
    ax=fig.add_axes([.555,.238,.40,.50])
    r=list(csv.DictReader((root/'thresholds.csv').open()))[1:]
    x0=np.arange(len(r));bottom=np.zeros(len(r))
    for k,c,t in [('new_three',teal,'3+ cells'),('new_pair','#E4AD5F','2 cells'),('new_single','#a9bdd2','1 cell')]:
        y0=np.array([int(a[k]) for a in r])
        ax.bar(x0,y0,bottom=bottom,color=c,width=.58,label=t)
        bottom+=y0
    for x1,y1 in zip(x0,bottom):ax.text(x1,y1+65,f'{int(y1):,}',ha='center',weight='bold')
    ax.set_xticks(x0,[a['sigma']+'σ' for a in r])
    ax.set_ylim(0,2550);ax.legend(frameon=False,loc='upper left')
    ax.set_title('Additional maxima relative to 6σ',pad=14)
    ax.set_xlabel('Cutoff on measured 8.1 signal')
    ax.set_ylabel('New DARLING peaks in 1,260 detector bins')
    fig.text(.05,.105,'One extreme sample at +267σ is outside the left panel. Removing it lowers the side-strip standard deviation to 1.790 counts.',color=gray)
    fig.text(.05,.056,'Of 2,249 extra maxima at 3σ, 78 have at least three cells. Of these, 73 pass angular coverage and edge checks, and 34 pass the D21 layer test.',color=gray)
    finish(fig,'noise.png')
if __name__=='__main__':explain();diagnostics()

