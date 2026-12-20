"""Work Package B paired synthetic observation benchmarks and archived comparison."""
import argparse
import csv
from pathlib import Path
import sys
from time import perf_counter

import h5py
import numpy as np
from scipy.ndimage import label as regions

sys.path.insert(0,str(Path(__file__).resolve().parent))
import cylinder_challenge as cylinder
from cylinder_challenge import RUNS,SRC,identity,digest,store,table,save,verify
from s05_panel import DATA,ROOT,read,legacy,read_csr
from partition_challenge import GAIN,D,pack
from sudoku_benchmark_geometry import Fixture,fixtures,BOUNDARY_SLOPE
from dfxmproj2layer.benchmark_geometry import Detector,centers,coarse_average
from dfxmproj2layer.benchmark_observations import catalogs,assignments,extend_integrals,signed_aperture
from dfxmproj2layer.benchmark_scoring import boundary_scores,historical_spatial_scores as spatial_scores
from dfxmproj2layer.scan import object_pixel_um
from dfxmproj2layer.ray_assignment import interval_ids

SEED = 462501
ANGLE = .10


def parents():
    meta,base,background,hashes,draws = cylinder.setup()
    for name in ("4c4d-cylinder-v1","4c4e-lamella-v1"):
        verify(RUNS/name,"study")
        hashes[name] = digest(RUNS/name/"study.json")
    review = RUNS/"4c4e-lamella-v1/review-v1"
    verify(review,"figures")
    hashes["frozen_manifest"] = digest(review/"suite.json")
    known = {e["file"]:e["sha256"] for e in read(review/"suite.json")["cases"]}
    for file,sha in known.items():
        if file.startswith("4c4b"):
            expected = verify((RUNS/file).parent,"challenge")["outputs"]["challenge.h5"]
        else:
            expected = read((RUNS/file).parent/"study.json")["outputs"]["study.h5"]
        assert expected==sha
    rows = DATA/"tf57_match/inventory.csv"
    hashes.update(legacy([rows]))
    with rows.open(newline="") as f:
        m = next(r for r in csv.DictReader(f) if r["scan"]=="8.1")
    pitch = object_pixel_um(*(float(m[k]) for k in ("pitch_um","binning","optic","mainx","obx")))
    np.testing.assert_allclose(pitch,.4597618690708183,rtol=0,atol=1e-12)
    return meta,base,background,draws,hashes,pitch


def backgrounds():
    # Extract matched 4x4 native blocks from the archived signed side strips.
    # At bin4, median subtraction was performed after binning.
    banks = {}
    with h5py.File(RUNS/"3c-v1/noise.h5") as h:
        for k in (1,2,4):
            g = h[f"scan-1/bin{k}"]
            side = np.concatenate([g["signed"][:,:,32//k:160//k],
                                   g["signed"][:,:,864//k:992//k]],axis=2)
            sigma = float(g.attrs["sigma"])
            np.testing.assert_allclose(sigma,side.std(dtype="d"),atol=1e-10,rtol=0)
            q = 4//k
            bank = side.reshape(1640,5,q,64,q).transpose(1,3,2,4,0).reshape(320,q,q,1640)
            banks[k] = bank,sigma
    coarse_mean = banks[1][0].mean((1,2))
    measured = banks[4][0][:,0,0]
    paired = float(np.corrcoef(coarse_mean.ravel(),measured.ravel())[0,1])
    return banks,paired


def noise_array(banks,index,factor):
    bank,sigma = banks[factor]
    n = 4//factor
    a = bank[index]
    a = a.transpose(0,2,1,3,4).reshape(index.shape[0]*n,index.shape[1]*n,1640)
    return a.reshape(-1,1640),sigma


def forward_signal(length,grid,angles,calibration):
    dist = ((grid[None]-angles[:,:,None,None])**2).sum(1)
    profiles = np.exp(-4*np.log(2)*dist/.34**2).reshape(len(length.T),-1)
    profiles /= profiles.sum(1)[:,None]
    signal = (length.astype("f4")@profiles.astype("f4"))*np.float32(calibration)
    np.testing.assert_allclose(signal.sum(1,dtype=float)/calibration,length.sum(1),atol=1e-4,rtol=0)
    return signal,profiles


def interval_census(truth,piece_parent):
    support = truth>=0
    ids = interval_ids(support)
    # A single run can contain several independent true angular populations.
    next_piece = (ids[:,1:]==ids[:,:-1])&(ids[:,1:]>0)&(
        piece_parent[truth[:,1:]]!=piece_parent[truth[:,:-1]])
    multi = np.unique(ids[:,1:][next_piece])
    many = np.isin(ids,multi)
    return int(ids.max()),len(multi),many


def score_case(name,tag,obs,labels,links,results,det,geom,output):
    truth,envelope,length,center_length,near,fixture = geom
    support = truth>=0
    if not support.any():
        raise ValueError("Empty scoring support")
    ray,eligible,angles = (obs[k] for k in ("ray","eligible","angle"))
    seed = labels["seed"]
    seed_rays = ray[seed]
    signature = fixture.angular_centers
    compatible = np.zeros((len(truth),len(signature)),bool)
    for j,angle in enumerate(signature):
        delta = np.linalg.norm(angles-angle,axis=1)
        good = eligible&(delta<=ANGLE)&(length[ray,j]>1e-8)
        compatible[ray[good],j] = True
    dominant = length[seed_rays].argmax(1)
    seed_err = np.linalg.norm(angles[seed]-signature[dominant],axis=1)
    mixed = (length[seed_rays]>1e-8).sum(1)>1
    seeded = seed_err<=ANGLE
    occupied = length.sum(1)>1e-8
    components,_ = regions(support.reshape(len(det.v),len(det.u),-1))
    components = components.reshape(support.shape)
    reached = np.isin(components,np.unique(components[seed_rays][support[seed_rays]]))&support
    r,k = np.nonzero(support)
    available = compatible[r,fixture.piece_parent[truth[r,k]]]
    runs,multi,in_multi = interval_census(truth,fixture.piece_parent)
    linked = links["status"]==1
    false = ~occupied[ray]
    near = near&support
    u,v = det.uv
    h = v[r]/det.c+det.tangent*D[k]
    near_ext = np.minimum(50-np.hypot(u[r],D[k]),50-abs(h))<5
    short = labels["short"]
    # Runs share parent identities but exact footprint signal is allowed to cross multiple runs.
    common = dict(case=name,**tag,cells=support.sum(),seed_candidates=short.sum(),
         alpha=fixture.alpha,analytic_pieces=len(fixture.piece_parent),
         maxima=len(ray),eligible=eligible.sum(),background=false.sum(),background_eligible=(false&eligible).sum(),
         seeds=seed.sum(),seed_groups=len(np.unique(labels["group"][seed])),
         independent_true=len(np.unique(dominant[seeded])),
         seed_reliability=seeded.mean() if len(seeded) else np.nan,
         mixed_seeds=mixed.mean() if len(mixed) else np.nan,short_median=np.median(length[short].sum(1)),
         seed_path_median=np.median(length[seed_rays].sum(1)) if len(seed_rays) else np.nan,
         seeded_wall_share=np.mean(abs(u[seed_rays])>=45) if len(seed_rays) else np.nan,
         ceiling=available.mean(),access=reached.sum()/len(r),
         interval_count=runs,multi_intervals=multi,multi_interval_share=multi/runs,
         accepted_links=linked.sum(),median_link_cos=np.median(links["cosine"][linked]) if linked.any() else np.nan)
    brief = []
    for method,values in results.items():
        pick,component = values["assignment"],values["component"]
        selected = pick>=0
        assert not (selected&~support).any()
        np.testing.assert_array_equal(ray[pick[selected]],np.nonzero(selected)[0])
        angles3 = np.full((*truth.shape,2),np.nan,"f4")
        angles3[selected] = angles[pick[selected]]
        error3 = np.linalg.norm(angles[pick[selected]]-
                                signature[fixture.piece_parent[truth[selected]]],axis=1)
        correct = np.zeros(support.shape,bool)
        correct[selected] = error3<=ANGLE
        spatial = spatial_scores(truth,component,correct,det.pitch**2*.625/det.c,fixture.part_volume)
        faces = boundary_scores(truth,component,angles3,signature[fixture.piece_parent],D/det.c,
                                tolerance=.625/det.c)
        n = len(r)
        row = dict(**common,method=method,coverage=selected.sum()/n,
            correct=correct.sum()/n,incorrect=(selected&~correct).sum()/n,
            unresolved=(support&(pick==-1)).sum()/n,competing=(pick==-2).sum()/n,
            precision=correct[selected].mean() if selected.any() else np.nan,
            err50_deg=np.median(error3) if selected.any() else np.nan,
            near_exterior=np.mean(correct[r,k][near_ext]) if near_ext.any() else np.nan,
            near_alpha=correct[near].mean() if near.any() else np.nan,
            multi_correct=correct[in_multi].mean() if in_multi.any() else np.nan,
            **spatial,**faces)
        np.testing.assert_allclose(row["correct"]+row["incorrect"]+row["unresolved"]+row["competing"],1.)
        output.append(row)
        brief.append(row)
    return brief


def match_peaks(obs,length,centers):
    """Scoring-only match to a true contributor, at most one observation per signature."""
    eligible = obs["eligible"]
    a = obs["angle"]
    r = obs["ray"]
    best = np.full(len(r),np.inf)
    parent = np.full(len(r),-1,int)
    for j,ctr in enumerate(centers):
        d = np.linalg.norm(a-ctr,axis=1)
        use = eligible&(length[r,j]>1e-8)&(d<best)&(d<=ANGLE)
        best[use] = d[use]
        parent[use] = j
    all_ids = np.flatnonzero(parent>=0)
    pair = r[all_ids]*len(centers)+parent[all_ids]
    order = np.lexsort((best[all_ids],pair))
    _,keep = np.unique(pair[order],return_index=True)
    b = all_ids[order[keep]]
    index = np.full(length.shape,-1,int)
    index[r[b],parent[b]] = b
    return index


def integrated(case,tag,obs,signal,grid,sigma,length,signature,profile,calibration,inp,evalg,rows):
    lo,hi = obs[3],obs[6]
    extended,scaled,matched = extend_integrals(hi,lo)
    signed,ncell = signed_aperture(signal,grid,hi,np.arange(0,len(signal),23))
    store(inp,integral_6discovery_lower=extended,sigma_lower=scaled,lower_observation_id=matched,
          signed_aperture=signed,signed_cells=ncell,signed_sigma=sigma*np.sqrt(ncell))
    lid,hid = [match_peaks(c,length,signature) for c in (lo,hi)]
    ray,pop = np.nonzero((lid>=0)&(hid>=0))
    if not len(ray):
        return
    i,j = lid[ray,pop],hid[ray,pop]
    actual = length[ray,pop]*calibration
    ntrue = (length[ray]>1e-8).sum(1)
    peak = actual*profile[pop].max(1)/sigma
    separation = np.full(len(ray),np.inf)
    for k,c in enumerate(signature):
        dis = np.linalg.norm(signature[pop]-c,axis=1)
        separation = np.minimum(separation,np.where((k!=pop)&(length[ray,k]>1e-8),dis,np.inf))
    value = np.stack([hi["integral"][j],lo["integral"][i],extended[j],signed[j]],axis=1)
    fractional = value/actual[:,None]-1
    store(evalg,ray=ray,parent=pop,peak6_id=j,peak3_id=i,chord_um=length[ray,pop],
          true_integral=actual,true_peak_sigma=peak,angular_separation=separation,
          contributors=ntrue,estimated=value,fractional_error=fractional,
          native3_matched=(lid>=0).sum(),native6_matched=(hid>=0).sum())
    selection = {"all":np.ones(len(ray),bool),"isolated":ntrue==1,"multipeak":ntrue>1}
    for field,values,bins in [("chord",length[ray,pop],[5,15,30]),
                              ("apex",peak,[6,12,25]),("separation",separation,[.4,.7,1.])]:
        b = np.digitize(values,bins)
        for k in np.unique(b):
            selection[f"{field}-{k}"] = b==k
    for j,method in enumerate(("6/6","3/3","6/3-unique","6/signed")):
        for stratum,select in selection.items():
            error = fractional[select,j]
            error = error[np.isfinite(error)]
            if len(error):
                q = np.percentile(error,[10,50,90])
                rows.append(dict(case=case,**tag,method=method,stratum=stratum,n=len(error),
                                 median=q[1],p10=q[0],p90=q[2],mae=np.mean(abs(error))))
    if len(signature)==2:
        selected = np.flatnonzero(np.sum((lid>=0)&(hid>=0),axis=1)==2)
        matrix = np.full((len(selected),4),np.nan)
        for col,area in enumerate([hi["integral"][hid[selected]],lo["integral"][lid[selected]],
                                  extended[hid[selected]],signed[hid[selected]]]):
            num,den = area.T
            matrix[:,col] = np.divide(num,den,out=np.full(len(den),np.nan),where=den!=0)
        # Fractional log ratio treats A/B and B/A symmetrically.
        exact = length[selected,0]/length[selected,1]
        ratio_error = np.log(np.where(matrix>0,matrix,np.nan)/exact[:,None])
        store(evalg,pair_ray=selected,true_ratio=exact,estimated_ratio=matrix,log_ratio_error=ratio_error)
        for k,mode in enumerate(("6/6","3/3","6/3-unique","6/signed")):
            delta = ratio_error[:,k]
            delta = delta[np.isfinite(delta)]
            if len(delta):
                q = np.percentile(delta,[10,50,90])
                rows.append(dict(case=case,**tag,method=mode,stratum="log-ratio",n=len(delta),
                    median=q[1],p10=q[0],p90=q[2],mae=np.mean(abs(delta))))


def run_case(h,fixture,det,averaged,noise,sigma,grid,calibration,tag,results,intensity,
             clean=True,empirical=True):
    started = perf_counter()
    name = fixture.name
    truth,envelope,length,near,error = fixture.sampled(det)
    score_geom = truth,envelope,averaged,length,near,fixture
    core = f"{name}/{tag}x"
    inputs = h.require_group("inputs/"+core)
    store(inputs,U=det.u,V=det.v,D=D,grid=grid,support=truth>=0,envelope=envelope)
    inputs.attrs.update(native_multiplier=tag,pitch_um=det.pitch,beta_deg=det.beta,
                        validity="All angular cells valid; signed arrays precede detection cuts")
    g = h.require_group("truth/"+core)
    store(g,truth=truth,center_length=length,footprint_length=averaged,
          angular_centers=fixture.angular_centers,piece_parent=fixture.piece_parent,
          piece_volume_um3=fixture.part_volume,near_alpha=near)
    g.attrs.update(alpha=fixture.alpha,max_sample_length_error_um=error)
    if fixture.plate:
        store(g,boxes=np.array(list(fixture.plate.intervals())),normal=fixture.plate.axes[0])
    if fixture.spheres is not None:
        store(g,spheres=fixture.spheres)
        g.attrs["sphere_radius_um"] = fixture.radius
    if fixture.boundary:
        face = np.clip(BOUNDARY_SLOPE*det.uv[0],-45,45)
        store(g,boundary_D_um=-face if fixture.mirror else face)
        g.attrs.update(mirror=fixture.mirror,normal_angle_deg=np.rad2deg(np.arctan(BOUNDARY_SLOPE)))
    clean_signal,profile = forward_signal(averaged,grid,fixture.angular_centers,calibration)
    for kind in ("clean","empirical"):
        if not (clean if kind=="clean" else empirical):
            continue
        t0 = perf_counter()
        test = inputs.create_group(kind)
        sources = test.create_dataset("signed_counts",shape=clean_signal.shape,dtype="f4",
            chunks=(min(256,len(clean_signal)),1640),compression="lzf",shuffle=True)
        for j in range(0,len(clean_signal),512):
            s = slice(j,j+512)
            sources[s] = clean_signal[s] if kind=="clean" else clean_signal[s]+noise[s]
        test.attrs["sigma_counts"] = sigma
        obs = catalogs(sources,grid,sigma)
        scores = h.require_group("evaluation/"+core+"/"+kind)
        for cut,catalog in obs.items():
            t1 = perf_counter()
            labels,links,solved = assignments(catalog,(len(det.v),len(det.u)),truth>=0,envelope)
            trials = test.create_group(f"cut{cut}")
            for key,a in labels.items():
                store(trials,**{key:a})
            for key,value in catalog.items():
                if key=="profiles":
                    pack(trials.create_group(key),value)
                else:
                    store(trials,**{key:value})
            # Censoring can be reconstructed exactly from signed_counts and sigma_counts.
            trials.attrs["threshold_sigma"] = cut
            store(trials.create_group("edges"),**links)
            dest = scores.create_group(f"cut{cut}")
            for method,arrays in solved.items():
                store(dest.create_group(method),**arrays)
            stats = score_case(name,dict(bin=tag,noise=kind,cut=cut),catalog,labels,
                               links,solved,det,score_geom,results)
            dt = perf_counter()-t1
            for a in stats:
                a["solver_and_score_s"]=dt
            print(name,tag,kind,cut,"seeds",stats[-1]["seeds"],"correct",
                  round(stats[-1]["correct"],4),"seconds",round(dt,2),flush=True)
        integrated(name,dict(bin=tag,noise=kind),obs,sources,grid,sigma,averaged,
                   fixture.angular_centers,profile,calibration,test.create_group("integrals"),
                   scores.create_group("integrals"),intensity)
        print(name,tag,kind,"total seconds",round(perf_counter()-t0,2),flush=True)
    print(name,tag,"complete seconds",round(perf_counter()-started,2),flush=True)
    return averaged


def replay_completed(h,old,fixture,det,averaged,noise,sigma,grid,calibration,tag,results,intensity):
    """Recover completed cases from a partial run without rerunning DARLING or propagation."""
    start = perf_counter()
    name = f"{fixture.name}/{tag}x"
    source = old["inputs/"+name]
    truth = old["truth/"+name]
    observed = (source["D"][:],source["U"][:],source["V"][:],source["grid"][:])
    for a,b in zip(observed,(D,det.u,det.v,grid)):
        np.testing.assert_array_equal(a,b)
    np.testing.assert_array_equal(truth["footprint_length"][:],averaged)
    sampled,envelope,center_length,near,_ = fixture.sampled(det)
    for k,a in [("truth",sampled),("center_length",center_length),("near_alpha",near)]:
        np.testing.assert_array_equal(truth[k][:],a)
    for group in ("inputs","truth","evaluation"):
        dest = h.require_group(group+"/"+fixture.name)
        old.copy(old[group+"/"+name],dest,name=f"{tag}x")
    geom = sampled,envelope,averaged,center_length,near,fixture
    selection = np.arange(0,len(averaged),137)
    clean,profile = forward_signal(averaged[selection],grid,fixture.angular_centers,calibration)
    for kind in ("clean","empirical"):
        dest = h["inputs/"+name+"/"+kind]
        expected = clean if kind=="clean" else clean+noise[selection]
        np.testing.assert_allclose(expected,dest["signed_counts"][selection],atol=.002,rtol=2e-7)
        assert dest.attrs["sigma_counts"]==sigma
        scores = h["evaluation/"+name+"/"+kind]
        obs = {}
        for cut in (3,6):
            trial = dest[f"cut{cut}"]
            cat = {k:trial[k][:] for k in ("ray","angle","integral","eligible","sigma_integral")}
            cat["profiles"] = read_csr(trial["profiles"])
            obs[cut] = cat
            labels = {k:trial[k][:] for k in ("group","short","seed")}
            links = {k:trial["edges"][k][:] for k in ("status","cosine")}
            saved = {m:{k:g[k][:] for k in ("assignment","component")}
                     for m,g in scores[f"cut{cut}"].items()}
            for row in score_case(fixture.name,dict(bin=tag,noise=kind,cut=cut),cat,labels,
                                  links,saved,det,geom,results):
                row["solver_and_score_s"] = np.nan
        # Replace the copied integration groups in the new product only. Recompute
        # score summaries from the frozen catalogs, preserving blind inputs.
        del dest["integrals"],scores["integrals"]
        integrated(fixture.name,dict(bin=tag,noise=kind),obs,dest["signed_counts"],grid,sigma,
                   averaged,fixture.angular_centers,profile,calibration,dest.create_group("integrals"),
                   scores.create_group("integrals"),intensity)
    print(name,"verified and reused",round(perf_counter()-start,2),flush=True)


def replay_old(base,background,draws):
    with h5py.File(cylinder.CUBE[0]/"challenge.h5") as old:
        group = old["0.0/0.0/empirical"]
        support = old["0.0/support"][:]
        signal,_ = cylinder.forward(old["0.0/length"][:],old["0.0/0.0/centers"][:],base)
        obs = catalogs(signal+background[draws].reshape(signal.shape),base["phi_mu_deg"],1.)[6]
        pick,edges,results = assignments(obs,cylinder.SHAPE,support,old["envelope"][:])
        for k in ("ray","angle","eligible"):
            np.testing.assert_allclose(obs[k],group[k][:],atol=1e-12,rtol=0)
        for k in ("seed","short","group"):
            np.testing.assert_array_equal(pick[k],group[k][:])
        for method,m in results.items():
            np.testing.assert_array_equal(m["assignment"],group[method+"/assignment"][:])
    print("Historical noisy cube baseline replay matched",flush=True)


def run(out,pilot,partial=None):
    start = perf_counter()
    meta,base,bg,draws,hashes,pitch = parents()
    banks,paired = backgrounds()
    replay_old(base,bg,draws)
    grid = base["phi_mu_deg"]
    angle = base["centers_deg"]
    beta = meta["beta_deg"]
    calibration = GAIN*banks[4][1]/(20*base["profiles"][0].max())
    results,intensity,info,footprint_checks,blanks = [],[],{},[],[]
    dims = (20,20) if pilot else (72,58)
    dt = Detector(pitch,centers(dims[1]*4,pitch),centers(dims[0]*4,pitch),D,beta)
    coarse = Detector(4*pitch,centers(dims[1],4*pitch),centers(dims[0],4*pitch),D,beta)
    rng = np.random.default_rng(SEED)
    index = rng.integers(320,size=dims)
    from contextlib import nullcontext
    archive = h5py.File(out/"study.h5","x")
    with archive as h, (h5py.File(partial/"study.h5","r") if partial else nullcontext()) as old:
        if old is not None:
            np.testing.assert_array_equal(old["inputs/noise_tiles"][:],index)
            assert old.attrs["calibration_counts_per_um"]==calibration
            hashes["partial_factorial"] = digest(partial/"study.h5")
        h.attrs.update(schema="sudoku-benchmarks-1",calibration_counts_per_um=calibration,
                       background_seed=SEED,footprint_native_subdivision=2)
        store(h.require_group("inputs"),noise_tiles=index)
        for k in (4,1):
            signal,sigma = noise_array(banks,index,k)
            for cut,obs in catalogs(signal,grid,sigma).items():
                blanks.append(dict(bin=k,cut=cut,rays=len(signal),maxima=len(obs["ray"]),
                                   eligible=obs["eligible"].sum()))
            del signal,obs
        for fix in fixtures(angle,pilot):
            t0 = perf_counter()
            fine = fix.forward(dt,2)
            co = coarse_average(fine,(len(dt.v),len(dt.u)))
            np.testing.assert_allclose(16*co.sum(0),fine.sum(0),atol=1e-7,rtol=1e-13)
            # Repeat the footprint quadrature on edge and center rows, without full rerun.
            iv = np.unique([len(dt.v)//2,max(0,len(dt.v)-20)])
            iu = np.arange(max(0,len(dt.u)-40),len(dt.u),3)
            edge_grid = Detector(pitch,dt.u[iu],dt.v[iv],D,beta)
            edge_ref = fix.forward(edge_grid,8)
            err = abs(edge_ref-fine.reshape(len(dt.v),len(dt.u),-1)[np.ix_(iv,iu)].reshape(edge_ref.shape))
            footprint_checks.append(dict(case=fix.name,um_mae=err.mean(),um_max=err.max(),
                                         total_path_max=abs(edge_ref.sum(1)-
                fine.reshape(len(dt.v),len(dt.u),-1)[np.ix_(iv,iu)].reshape(edge_ref.shape).sum(1)).max(),
                                         seconds=perf_counter()-t0))
            print(fix.name,"forward seconds",round(perf_counter()-t0,2),flush=True)
            info[fix.name] = dict(alpha=fix.alpha,piece_count=len(fix.piece_parent),placement=fix.placement)
            noise,sigma = noise_array(banks,index,4)
            if old is not None and f"inputs/{fix.name}/4x" in old:
                replay_completed(h,old,fix,coarse,co,noise,sigma,grid,calibration,4,results,intensity)
            else:
                run_case(h,fix,coarse,co,noise,sigma,grid,calibration,4,results,intensity)
            del noise
            if fix.spheres is None:
                noise,sigma = noise_array(banks,index,1)
                if old is not None and f"inputs/{fix.name}/1x" in old:
                    replay_completed(h,old,fix,dt,fine,noise,sigma,grid,calibration,1,results,intensity)
                else:
                    run_case(h,fix,dt,fine,noise,sigma,grid,calibration,1,results,intensity)
                del noise
        if not pilot:
            select = np.array([0,13])
            # Exact ambiguity pair uses identical grid and footprints; weak case
            # keeps only central columns, where neither population is isolated.
            depth = Detector(4*pitch,coarse.u[:],centers(26,4*pitch),D,beta)
            weak = Detector(4*pitch,depth.u[20:-20],depth.v,D,beta)
            shared = rng.integers(320,size=(len(depth.v),len(depth.u)))
            control = None
            for name,model in [("inclined",depth),("mirrored",depth),("weak",weak)]:
                each_volume = model.pitch**2*len(model.u)*len(model.v)*45/model.c
                fixture = Fixture(name,(),angle[select],np.arange(2),np.full(2,each_volume),0.,
                                  mirror=name=="mirrored",boundary=True)
                averaged = fixture.forward(model,8)
                if name=="inclined":
                    control = averaged.copy()
                    count = (averaged>1e-8).sum(1)
                    assert (count==1).any() and (count==2).any()
                elif name=="mirrored":
                    np.testing.assert_allclose(averaged,control,rtol=0,atol=1e-12)
                else:
                    assert np.all((averaged>1e-8).sum(1)==2)
                noise,sigma = noise_array(banks,shared if name!="weak" else shared[:,20:-20],4)
                run_case(h,fixture,model,averaged,noise,sigma,grid,calibration,4,results,intensity)
                info[name] = dict(alpha=0,piece_count=2,independent_pure_rays=int(((averaged>1e-8).sum(1)==1).sum()))
            for kind in ("clean","empirical"):
                a = h[f"inputs/inclined/4x/{kind}/signed_counts"][:]
                b = h[f"inputs/mirrored/4x/{kind}/signed_counts"][:]
                np.testing.assert_array_equal(a,b)
    table(out/"scores.csv",results)
    table(out/"intensity.csv",intensity)
    table(out/"footprints.csv",footprint_checks)
    table(out/"background.csv",blanks)
    outputs = {p.name:digest(p) for p in out.iterdir() if p.is_file()}
    paths = [Path(__file__).resolve(),Path(__file__).resolve().with_name("sudoku_benchmark_geometry.py"),
             *(SRC/(n+".py") for n in ("benchmark_geometry","benchmark_observations","benchmark_scoring",
                                       "blind","partition_cube","ray_assignment","populations"))]
    save(out/"study.json",dict(**identity(),parents=hashes,pilot=pilot,noise_sigma={k:s for k,(_,s) in banks.items()},
         paired_background_correlation=paired,native_pitch_um=pitch,coarse_pitch_um=4*pitch,
         seed=SEED,calibration_counts_per_um=calibration,geometry=info,seconds=perf_counter()-start,
         code={p.name:digest(p) for p in paths},outputs=outputs))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--pilot",action="store_true")
    parser.add_argument("--reuse-factorial",type=Path,help="Verified local partial run with completed factorial cases")
    args = parser.parse_args()
    out = args.out.resolve()
    if out.parent!=RUNS or out.exists():
        parser.error("Choose a new local results/synthetic directory")
    out.mkdir()
    partial = args.reuse_factorial.resolve(strict=True) if args.reuse_factorial else None
    if partial and (partial.parent!=RUNS or (partial/'study.h5').resolve(strict=True).parent!=partial):
        parser.error("Use a project-local unlinked partial run")
    run(out,args.pilot,partial)
