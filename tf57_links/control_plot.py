"""Show the difference between a predicted continuation and observed identity."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from examples import local,plt,head,save,ink,mid,rust,teal,cloud,np

q=json.loads(local('fresh_controls.json').read_text())
fig=plt.figure(figsize=(14,9.4))
head(fig,'Where continuity can mislead','Synthetic controls    /    Same DARLING settings as TF57    /    16 fresh noise and sampling realizations per case')
xx=np.arange(10)
h=3.5+.16*(xx-4.5)
for j,tag in enumerate(['Crossing','Turn back']):
    ax=fig.add_axes([.083+.465*j,.575,.365,.205])
    vals=[h,7-h] if j==0 else [np.minimum(h,7-h),np.maximum(h,7-h)]
    for a,c in zip(vals,[teal,rust]):
        ax.plot(xx,a,'o-',color=c,markersize=5,lw=2)
    ax.axvspan(4,5,color=cloud,alpha=.68,zorder=0)
    ax.set(xticks=xx,xlabel='Detector position',ylabel='φ (°)',ylim=(2.65,4.35))
    ax.set_title(tag+'   /   Same set of positions',pad=10,size=12)
    ax.spines[['right','top']].set_visible(False)
fig.text(.055,.475,'The colors show two possible identity assignments. The simulated images are identical. Both interpretations fit the measurements.',size=11,color=mid)
fig.text(.055,.418,'Links kept across the central boundary',weight='bold',size=13)
for j,t in enumerate(['Direct','Spatial','Screened']):
    fig.text(.378+j*.108,.418,t,ha='center',size=11,weight='bold',color=teal if j==2 else ink)
fig.text(.695,.418,'What the screened result means',size=11,weight='bold')
cases=[('rank_swap','Brightness reversal','Both tracks continue.'),
       ('crossing','Crossing or turn','No identity is forced across the crossing.'),
       ('split','One peak becomes two','The branch is left open.'),
       ('small_jump','0.13° jump to a new identity','Correctly left open.'),
       ('continuous_013','0.13° step, same identity','A real continuation is lost.'),
       ('jump_006','0.06° jump to a new identity','A false continuation survives.')]
for j,(name,label,msg) in enumerate(cases):
    y=.366-.046*j
    fig.text(.055,y,label,size=10.7)
    for k,method in enumerate(['direct','context','v2']):
        v=q[name][method]['selected_middle']
        fig.text(.378+k*.108,y,f'{v} / {32 if j<2 else 16}',ha='center',color=ink if k!=2 else teal,weight='bold' if k==2 else 'normal',size=11)
    fig.text(.695,y,msg,size=10.3,color=rust if j>=4 else mid)
fig.text(.055,.054,'These numbers count proposed links, including incorrect ones. The test cases were constructed to expose failure modes. They do not estimate accuracy on the sample.',size=9.9,color=mid)
save(fig,'stress_tests')

