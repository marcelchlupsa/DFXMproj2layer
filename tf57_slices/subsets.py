"""Ablation on the same A3 angular split. Never fit new gains to smaller layer sets."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from figures import *
def main():
    with h5py.File(file('slices.h5'),'r') as h:
        t=h['train'][:];v=h['test'][:]
        obs=unpack(h['measured'])[:,v].tocsr()
        layer_stack=unpack(h['layer_angular'])
    records=[];overview_rows=[]
    def words(ids):return ' '.join(map(str,ids))
    for j in range(N):
        section=slice(j*M,(j+1)*M)
        measured_test=obs[section]
        pieces=[layer_stack[section.start+i*len(flat):section.stop+i*len(flat)] for i in range(48)]
        totals=np.array([a.sum() for a in pieces])
        train_total=np.array([a[:,t].sum() for a in pieces])
        active=np.flatnonzero(totals>0)
        primary=np.argmax(train_total)
        left,median,right=quantiles(train_total)
        core=np.arange(left,right+1)
        overview_rows.append(dict(band=band_name(j),row_first=y[j,0],row_last=y[j,-1],nonzero_count=len(active),
            all_nonzero_layers=words(active),fractional_percent_threshold=1,layers_at_least_one_percent=words(np.flatnonzero(totals>=.01*totals.sum())),
            strongest_on_training=primary,central_window_on_training=words(core),central_train_share=train_total[core].sum()/train_total.sum()))
        for name,select in [('one',[primary]),('central',core),('all',active)]:
            p=sum([pieces[k][:,v] for k in select])
            for mode,u in [('uniform',p),('row_gain',p.multiply(gain[section,None]).tocsr())]:
                stats=all_stats(measured_test,u)
                reference=score(j,mode)
                if name=='all':
                    for k in stats:assert np.isclose(stats[k],float(reference[k]))
                records.append(dict(band=band_name(j),selection=name,layer_ids=words(select),weight=mode,
                       share_of_full_test_prediction=stats['predicted']/float(reference['predicted']),**stats))
    table('layer_sets.csv',overview_rows)
    table('subset_scores.csv',records)
    fig,axes=plt.subplots(1,2,figsize=(14.2,7.1))
    fig.subplots_adjust(left=.085,right=.965,top=.755,bottom=.25,wspace=.25)
    title(fig,'What do additional layers recover?',
         'TF57 8.1    /    Choose layer sets using 1,091 training angles. Compare predictions on 352 reserved angles with no new gain fit.')
    for ax,label,metric in zip(axes,['Local φ–μ similarity','Fraction of the full predicted intensity'],['local_angular_cosine','share_of_full_test_prediction']):
        xx=np.arange(N)
        for k,(name,desc,col) in enumerate([('one','Strongest single layer',orange),('central','Central layer window',teal),('all','All contributing layers',ink)]):
            vals=np.array([r[metric] for r in records if r['weight']=='uniform' and r['selection']==name])
            print(metric,name,np.round(vals,3))
            if name=='all' and metric=='share_of_full_test_prediction':
                ax.axhline(1,color=ink,lw=1.6,ls='--')
            else:
                ax.bar(xx+(k-1)*.24,vals,width=.225,label=desc,color=col)
        ax.set_xticks(xx,[band_name(j) for j in xx],fontsize=9)
        ax.set_title(label,pad=13)
        ax.set_ylim(0,1.06)
        ax.grid(axis='y',alpha=.20);ax.set_axisbelow(True)
        ax.set_xlabel('Slice, top to bottom')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.102),frameon=False,ncol=3)
    fig.text(.05,.05,'Central window spans the 5th to 95th percentiles of training intensity over layer index. S01 reaches the stack end. S08–S10 depend heavily on uncertain alignment.',size=9.9,color=mid)
    savefig(fig,'subsets')
if __name__=='__main__':main()

