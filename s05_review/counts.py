from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'s05_hidden'))
from below import *
from peaks import domains
from scipy.ndimage import maximum_filter
from scipy.stats import skew,kurtosis,rankdata
from projection import proj
from scipy.special import ndtr
def write(name,records):
    with (root/name).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
columns=np.arange(len(data))%252+2
rows=np.arange(len(data))//252+98
side=((columns>=8)&(columns<=39))|((columns>=216)&(columns<=247))
check=((columns>=40)&(columns<=72))|((columns>=180)&(columns<=215))
sample=(columns>=85)&(columns<=167)
v=data.astype(float)/sigma
def background():
    ans=[]
    for name,sel in [('side',side),('other',check),('all_outside',~sample),('central',sample)]:
        w=v[sel].ravel();ctr=w[np.abs(w)<6]
        ans.append(dict(region=name,bins=sel.sum(),cells=w.size,sigma_counts=sigma,sd=np.std(w),center_sd=np.std(ctr),skew_below_6=skew(ctr),
          excess_kurt_below_6=kurtosis(ctr),pct_ge3=100*np.mean(w>=3),pct_le_neg3=100*np.mean(w<=-3),
          above6=(w>=6).sum(),below_neg6=(w<=-6).sum(),max_z=w.max()))
    print(ans);write('background.csv',ans)
    # Substitute observed control traces for the central strip, preserving row and angular structure.
    # A maximum under 6 sigma cannot survive next to a retained 6 sigma cell.
    maxima=maximum_filter(v.reshape(-1,41,40),(1,3,3)).reshape(v.shape)
    new=(v>=3)&(v<6)&(v==maxima)
    rng=np.random.default_rng(875);outcomes=[]
    for name,sel in [('side',side),('other',check),('pooled',check|side)]:
        trials=np.zeros(2000)
        for r in range(98,103):
            pool=np.where(sel&(rows==r))[0]
            targets=np.where(sample&(rows==r))[0]
            score=new[pool].astype(float)@(maxima[targets]<6).T
            trials+=score[rng.integers(len(pool),size=(len(trials),len(targets))),np.arange(len(targets))].sum(1)
        outside=new[~sample].sum()
        lo,hi=np.percentile(trials,[2.5,97.5])
        outcomes.append(dict(region=name,extra_total=new.sum(),outside=outside,inside=new[sample].sum(),estimated_inside=trials.mean(),
             inside_sim_low=lo,inside_sim_high=hi,estimated_total=outside+trials.mean()))
    print(outcomes);write('noise.csv',outcomes)
def support(P,assignment,pos,peak,eligible):
    n=len(P)
    ii,jj=assignment.nonzero()
    label=np.full(obs.shape,-1,dtype=int)
    label[pos[ii],jj]=ii
    def pairs(shift=0):
        # For controls, use source column x+shift with the same destination row.
        f=F.tocoo()
        a,b,v=f.row,f.col,f.data
        inside=(b%252-shift>=0)&(b%252-shift<252)&(v>0)
        a,b,v=a[inside],b[inside]-shift,v[inside]
        ang=A[a].tocoo()
        p=label[b[ang.row],ang.col]
        sel=(p>=0)&(ang.data>0)
        z=ang.row[sel]
        w=sparse.csr_matrix((v[z]*ang.data[sel],(p[sel],a[z])),shape=(n,m)).tocoo()
        p,s,y=w.row,w.col,w.data
        d=dist(P['center_deg'][p],S['center_deg'][s])
        has_top=label[pos[p],speak[s]]==p
        ok=valid[s]&eligible[p]
        near=ok&(d<=.15)
        def group(r):
            return np.bincount(p*13+L[s]-24,weights=y*r,minlength=n*13).reshape(n,13)
        overlap=group(1)
        screened=group(near)
        def frac(x):return x/np.maximum(x.sum(1,keepdims=True),1.e-20)
        screen_share=frac(screened)
        full_share=frac(overlap)
        within=y/np.maximum(overlap.sum(1)[p],1e-20)
        # Branch share falling in a given projection domain.
        spatial=np.asarray(F[s,pos[p]+shift]).ravel()
        assert np.all(spatial>0)
        captured=y/(spatial*rate(A)[s])
        assert np.all(captured<=1+1e-8)
        supported=near&has_top&(screen_share[p,L[s]-24]>.10)&(full_share[p,L[s]-24]>.10)&(captured>=.5)
        good=np.bincount(p[supported],minlength=n)>0
        return dict(p=p,s=s,y=y,d=d,has_top=has_top,near=near,screened=screened,overlap=overlap,screen_share=screen_share,full_share=full_share,within=within,spatial=spatial,captured=captured,supported=supported,good=good)
    return pairs()['good']
def auc(g,x):
    return float((rankdata(x)[g].mean()-(g.sum()+1)/2)/sum(~g))
def main():
    background()
    records=[];allpeaks=[];scores=[];sets={}
    for cut in [6,5,4,3.5,3]:
        sig=np.where(v>=cut,data,0)
        p,a,x=domains(sparse.csr_matrix(sig.T),np.arange(1260),proj,-1)
        k=field(a)
        eligible0=(p['support']>=3)&~p['edge']&mask[k]
        good=support(p,a,x,k,eligible0)
        if cut==6:
            assert np.array_equal(p['id'],P['id']) and np.array_equal(good,D['good'])
            assert np.array_equal(k,peak)
        allkeys=set(zip(x,k))
        assert len(allkeys)==len(p) and set(zip(pos,peak))<=allkeys
        new=p['sample_max']<6*sigma
        assert sum(new)==len(p)-len(P)
        issecondary=p['sample_max']<sig.max(1)[x]
        summ=rate(a[:,mask])/float(pr['exposure_s'])
        pos0=eligible0&issecondary
        rec=dict(sigma=cut,total=len(p),new=sum(new),new_single=sum(new&(p['support']==1)),new_pair=sum(new&(p['support']==2)),new_three=sum(new&(p['support']>=3)),new_outside=sum(new&~sample[x]),new_three_outside=sum(new&~sample[x]&(p['support']>=3)),new_eligible=sum(new&eligible0),new_match=sum(new&good),eligible=sum(eligible0),eligible_old_apex=sum((~new)&eligible0),all_matched=sum(good),secondary=sum(pos0),matched_secondary=sum(good&pos0))
        records.append(rec);print(rec)
        if cut not in [6,3]:continue
        # Neighbor evidence from 8.1 alone. Integrate exactly the same angular footprint in the four nearest spatial bins.
        neigh=np.zeros((len(p),4));peakwin=a.sign().multiply(mask[None,:]).tocsr()
        for j,(dr,dc) in enumerate([(-1,0),(1,0),(0,-1),(0,1)]):
            r=x//252+dr;c=x%252+dc
            ok=(r>=0)&(r<5)&(c>=0)&(c<252)
            neigh[ok,j]=rate(peakwin[ok].multiply(sig[r[ok]*252+c[ok]]))/float(pr['exposure_s'])
        mean_n=neigh.sum(1)/(4-(x//252==0)-(x//252==4)-(x%252==0)-(x%252==251))
        persistence=np.sqrt(summ*mean_n)
        for name,score in [('peak_height',p['sample_max']),('support_size',p['support']),('shared_sum',summ),('neighbor_mean',mean_n),('geometric_mean',persistence)]:
            gg=good[pos0];y=score[pos0];print(name,auc(gg,y))
            scores.append(dict(cut=cut,metric=name,auc=auc(gg,y),n=len(y)))
        for i in np.flatnonzero(pos0):
            allpeaks.append(dict(cut=cut,column=columns[x[i]],row=rows[x[i]],phi=xy[k[i],0],mu=xy[k[i],1],is_new=int(new[i]),height_sigma=p['sample_max'][i]/sigma,shared_sum=summ[i],neighbor_mean=mean_n[i],score=persistence[i],cells=p['support'][i],layer_supported=int(good[i])))
        for low,high in [(0,100),(100,200),(200,400),(400,np.inf)]:
            sel=pos0&(persistence>=low)&(persistence<high)
            print('range',low,high,sum(sel),sum(good[sel]))
    write('thresholds.csv',records);write('ranking.csv',scores);write('secondary.csv',allpeaks)
if __name__=='__main__':main()
