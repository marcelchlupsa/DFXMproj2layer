from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'s05_hidden'))
from show import *
import show
show.out=Path(__file__).resolve().parent
from matplotlib.colors import BoundaryNorm
def main():
    def records(name):
        with (out/name).open() as f:return list(csv.DictReader(f))
    weak=records('thresholds.csv')
    hit=[r for r in weak if r['match']=='True' and r['cutoff']=='3']
    tests=records('blends.csv')
    good=[r for r in tests if float(r['core_delta'])>0 and float(r['neighborhood_delta'])>0]
    fig=plt.figure(figsize=(15,8.6))
    title(fig,'S05    /    Where do the layers support additional peaks?',
          'TF57 8.1    •    4 × 4 binning    •    layers 24–36    •    rows 98–102    •    all positive cases lie inside the displayed columns')
    axs=[fig.add_axes([.074,.675-.26*i,.85,.135]) for i in range(3)]
    data=np.bincount(pos[secondary&D['good']],minlength=1260).reshape(5,252)
    bg=obs[:,mask].sum(1).reshape(5,252)
    def coord(r):return (int(r['column']),int(r['row']))
    for j,ax in enumerate(axs):
        q=data if not j else bg
        im=ax.imshow(q,aspect='auto',extent=(1.5,253.5,102.5,97.5),cmap='viridis' if j==0 else 'Greys',interpolation='nearest',vmin=0,vmax=q.max()*(1 if j==0 else 1.45))
        if j:
            cb=fig.colorbar(im,cax=fig.add_axes([.94,.675-.26*j,.011,.135]))
            cb.set_ticks([0,3000,6000,bg.max()*1.45],labels=['0','3k','6k','9.27k'])
            cb.ax.tick_params(labelsize=8)
        if not j:
            cb=fig.colorbar(im,cax=fig.add_axes([.94,.675,.011,.135]))
            cb.set_ticks([0,round(data.max()/2),data.max()])
        ax.set_xlim(79.5,172.5);ax.set_yticks(range(98,103));ax.set_ylabel('Row')
        ax.set_xticks(np.arange(80,171,5))
        if j==2:ax.set_xlabel('Detector column')
        ax.set_title([f'{int(data.sum()):,} secondary peaks with layer support     /     color gives the count per bin',
          '37 possible blends     /     cyan circles improve in both shape checks, orange crosses fail at least one',
          'Eight layer matches at 3σ across seven bins     /     the gold square also passes at 4σ'][j],loc='left',size=11,pad=9)
    for ax,recs in [(axs[1],tests),(axs[2],hit)]:
        for x,y in set(map(coord,recs)):
            assert 80<=x<=172
            passed=any(coord(r)==(x,y) for r in good)
            if recs is hit:passed=True
            ax.scatter(x,y,marker='o' if passed else 'x',s=68,c='#00bfc6' if passed else '#f46b25',edgecolors=ink if passed else None,lw=1.1 if passed else 2)
    axs[2].scatter(156,99,marker='s',fc=gold,ec=ink,s=98)
    axs[0].scatter(125,100,s=128,marker='s',facecolors='none',edgecolors=gold,lw=2)
    fig.text(.075,.037,'Gold outline at top marks P05. Both gray scales show measured counts/s summed over the 1,443 shared angles, with darker bins indicating higher intensity.',color=gray)
    finish(fig,'overview.png')
if __name__=='__main__':main()


