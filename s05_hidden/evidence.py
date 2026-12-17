"""Build the candidate catalog and counterfactual tests. No refitting."""
import runpy
from pathlib import Path
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).resolve().with_name('audit'))).items() if not k.startswith('__')})
from darling import properties
from scipy.ndimage import binary_dilation
def layer_signal(x,l):
    return layer_maps[(l-24)*1260+x].toarray().ravel()
def loc(i):
    return dict(column=col[i],row=row[i],local_id=P[i]['local_id'],projection_id=P[i]['id'])
def src(a):
    return dict(layer=L[a],source_id=S[a]['id'],source_col=sx[a],source_row=sy[a],native_phi=S[a]['center_deg'][0],native_mu=S[a]['center_deg'][1])
def angles(k):
    return tuple(map(float,xy[k]))
def which(d,i):
    return np.flatnonzero((d['p']==i)&d['supported'])
def ids_for(i):
    return np.unique(L[D['s'][which(D,i)]])
def join(a):return ' '.join(str(v) for v in a)
def distinct(d,gap=.20):
    matches={}
    for i,u,v in blends(d,gap=.199):
        a,b=d['s'][[u,v]]
        if dist(S['center_deg'][a],S['center_deg'][b])<gap:continue
        if np.linalg.norm(np.subtract(divmod(speak[a],40),divmod(speak[b],40)))<2:continue
        matches.setdefault(i,[]).append((u,v))
    return matches
events=distinct(D)
def choose(i):
    return max(events[i],key=lambda ab:min(D['within'][list(ab)]))
def window(i):
    core=label[pos[i]]==i
    halo=binary_dilation(core.reshape(41,40),structure=np.ones((3,3),bool)).ravel()&mask
    return core,halo
def ablate(i):
    x=pos[i]
    u,v=choose(i)
    a,b=D['s'][[u,v]]
    y,z=obs[x],model[x]
    r=layer_signal(x,L[b])
    part=one_peak(i,b)
    assert np.all(z-r>=-1.e-8)
    core,halo=window(i)
    groups,npeaks=properties.local_max_label(z.reshape(41,40),loop_outer_dims=False)
    phi,mu=angles(peak[i])
    rec=dict(**loc(i),apex_phi=phi,apex_mu=mu,secondary=secondary[i],pairs=len(events[i]),
          main_layer=L[a],offset_layer=L[b],main_source=S[a]['id'],offset_source=S[b]['id'],
          main_phi=xy[speak[a],0],main_mu=xy[speak[a],1],offset_phi=xy[speak[b],0],offset_mu=xy[speak[b],1],
          center_gap_deg=dist(S['center_deg'][a],S['center_deg'][b]),
          main_source_share=D['within'][u],offset_source_share=D['within'][v],
          main_layer_share=D['full_share'][i,L[a]-24],offset_layer_share=D['full_share'][i,L[b]-24],
          merged_in_model=bool(groups.ravel()[speak[a]]==groups.ravel()[speak[b]]))
    for name,sel in [('core',core),('neighborhood',halo)]:
        full=cos(y[sel],z[sel])
        minus=cos(y[sel],(z-r)[sel])
        rec.update({name+'_full':full,name+'_without_layer':minus,name+'_delta':full-minus,
                    name+'_without_source':cos(y[sel],(z-part)[sel])})
    return rec
def catalog():
    pk=[];ev=[]
    for i in range(n):
        phi,mu=angles(peak[i])
        pk.append(dict(**loc(i),apex_phi=phi,apex_mu=mu,apex_rate=P[i]['sample_max']/float(pr['exposure_s']),shared_rate=meas[i],
            support=P['support'][i],edge=P[i]['edge'],eligible=eligible[i],brightest=tallest[i],supported=D['good'][i],
            candidate_layers=join(ids_for(i)),possible_blend=i in events,
            **{f'L{l}_share':D['full_share'][i,l-24] for l in layers}))
    for k,(i,a) in enumerate(zip(D['p'],D['s'])):
        ev.append(dict(**loc(i),**src(a),rate=D['y'][k],center_distance_deg=D['d'][k],source_apex_inside=D['has_top'][k],
            captured_share=D['captured'][k],branch_share=D['within'][k],layer_share=D['full_share'][i,L[a]-24],
            screened_layer_share=D['screen_share'][i,L[a]-24],screened=D['near'][k],match=D['supported'][k]))
    table('projection_peaks.csv',pk);table('overlaps.csv',ev)
    fullrows=[ablate(i) for i in events]
    table('blends.csv',fullrows)
    metrics=[(r['core_delta'],r['neighborhood_delta'],r['merged_in_model'],r['neighborhood_full']-r['neighborhood_without_source']) for r in fullrows]
    a,b,c,t=np.asarray(metrics).T
    print('blend audit',len(events),sum(map(len,events.values())),sum(c),sum(a>0),sum(b>0),sum((a>0)&(b>0)),sum((a>0)&(b>0)&(t>0)),sum((a>.02)&(b>.02)),len(distinct(D,.25)))
    for i,r in zip(events,fullrows):
        if (r['core_delta']>0 and r['neighborhood_delta']>0) or i in [1401,712,1388,1918]:
            print(i,col[i],row[i],r['main_layer'],r['offset_layer'],int(r['merged_in_model']),np.round([r['core_delta'],r['neighborhood_full'],r['neighborhood_delta'],r['neighborhood_full']-r['neighborhood_without_source']],3))
    print('both',len(set(np.flatnonzero(secondary&D['good']))&set(events)))
    checks=[]
    for shift in [-12,-8,-4,-2,0,2,4,8,12]:
        d=D if not shift else pairs(shift)
        checks.append(dict(shift_columns=shift,secondary_matches=int(sum(secondary&d['good'])),blends=len(distinct(d))))
    table('controls.csv',checks)
    print(checks)
    # Separately count strong modeled sources without positive measurement anywhere in their support.
    f=F.tocoo()
    x,a=f.col,f.row
    u=f.data*rate(A)[a]
    sel=valid[a]&(u>.10*model.sum(1)[x])
    x,a,u=x[sel],a[sel],u[sel]
    hit=rate(A[a].multiply(obs[x]>0))
    cases=[]
    for j in np.flatnonzero(hit==0):
        q=x[j]
        cases.append(dict(column=2+q%252,row=98+q//252,**src(a[j]),predicted_rate=u[j],pixel_share=u[j]/model[q].sum(),any_measured_shared=obs[q,mask].sum()>0))
    table('prediction_only.csv',cases)
    print('branches',len(x),len(cases),len(np.unique(x[hit==0])))
    print('secondary',secondary.sum(),sum(secondary&D['good']),sum(meas[secondary&D['good']])/sum(meas))
    assert np.allclose(D['overlap'].sum(1),np.bincount(ii,weights=model[pos[ii],jj],minlength=n))
if __name__=='__main__':catalog()

