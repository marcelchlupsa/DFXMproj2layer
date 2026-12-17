from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from stages import *
import show
from show import plt,finish,ink,teal,gray,rust,Rectangle
from matplotlib.colors import ListedColormap
show.out=root
def main():
    with (root/'stages.csv').open() as f:stages=list(csv.DictReader(f))
    records=[];idx=list(events)
    for i,s in zip(idx,stages):
        assert int(s['projection_id'])==P[i]['id']
        x=pos[i];_,h=window(i)
        r=ablate(i)
        row0=dict(**loc(i),core_delta=r['core_delta'],neighborhood_delta=r['neighborhood_delta'])
        for key,b in [('standard',0),('half_step',.5),('one_step',1)]:
            v=gaussian_filter(model[x].reshape(41,40),b,mode='constant').ravel()
            row0[key]=cos(v[h],obs[x,h])
        records.append(row0)
    write('blur.csv',records)
    for k in ['standard','half_step','one_step']:
        print(k,np.mean([r[k] for r in records]),sum(r[k]>r['standard'] for r in records))
    keys=['pair_native','all_native','base','left','right','up','down','blur_050','blur_100']
    titles=['Pair only','All native','Standard','−½ col','+½ col','−½ row','+½ row','Blur ½','Blur 1']
    a=np.array([[int(s[k]) for k in keys] for s in stages])
    fig=plt.figure(figsize=(13.8,14.8))
    fig.text(.05,.952,'When do two layer peaks get one DARLING label?',weight='bold',size=20)
    fig.text(.05,.922,'All 37 candidate pairs share a measured 8.1 label by selection. Each cell below tests the same source pair under a different prediction.',color=gray,size=10.8)
    ax=fig.add_axes([.112,.13,.542,.712])
    ax.imshow(a,origin='upper',aspect='auto',interpolation='nearest',cmap=ListedColormap(['#e4edf1','#007b73']))
    ax.set_xticks(range(9),[f'{t}\n{n} / 37' for t,n in zip(titles,a.sum(0))],size=9)
    ax.xaxis.tick_top();ax.set_yticks(range(37),[f"{s['column']}, {s['row']}" for s in stages],size=9)
    ax.set_xticks(np.arange(-.5,9),minor=True);ax.set_yticks(np.arange(-.5,37),minor=True)
    ax.grid(which='minor',lw=1,color='white');ax.tick_params(which='both',length=0,pad=5)
    for x in [1.5,2.5,6.5]:ax.axvline(x,color='white',lw=3.5)
    ax.set_ylabel('Detector bin  (column, row)',labelpad=14)
    ax2=fig.add_axes([.719,.13,.235,.712])
    for j,key in enumerate(['core_delta','neighborhood_delta']):
        y=np.arange(37)+(.14 if j else -.14)
        ax2.barh(y,[r[key] for r in records],height=.245,color=['#223d62','#c66c25'][j])
    ax2.set_ylim(36.5,-.5);ax2.set_xlim(-.36,.41);ax2.set_yticks([])
    ax2.axvline(0,c=gray,lw=.8);ax2.grid(axis='x',alpha=.18)
    ax2.set_title('Cosine gain from the offset layer',size=10,pad=16)
    ax2.set_xlabel('Full minus layer removed')
    for j in [idx.index(1388),idx.index(1918)]:
        ax.add_patch(Rectangle((-.48,j-.465),8.96,.93,ec='#df8526',fc='none',lw=1.6))
        ax.get_yticklabels()[j].set_color(rust)
    fig.text(.112,.889,'Teal    one label       /       Pale    two labels       /       Orange outlines    P05 and its neighbor',size=10,weight='bold',color=teal)
    fig.text(.717,.889,'Navy    peak       Orange    neighborhood',size=10)
    fig.text(.05,.075,'Pair only and All native sum on the layer angular grid. Standard uses the 8.1 angular grid. Shifts perturb the detector registration by half a bin.',size=10)
    fig.text(.05,.05,'Blur uses Gaussian widths of half or one angular step on the standard prediction. These are sensitivity tests. The instrument response is uncalibrated.',size=10)
    finish(fig,'joins.png')
if __name__=='__main__':main()
