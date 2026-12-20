"""Work Package A. Stage arrays for a MATLAB v7.3 workspace."""
import argparse
from importlib.metadata import version
from itertools import product
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import map_coordinates

sys.path.insert(0,str(Path(__file__).resolve().parent))
from fit_stack_without_shear import verify as verify_fit_parents
from s05_ray_context import COORDS, FIT, PCT, ROOT, pull, sample
from check_s05_panel import digest, read, save, table
from dfxmproj2layer.phase_paths import phase_scores
from dfxmproj2layer.registered_volume import Registration, colorize, masked_zsum, xyz_grid

PHASE = ROOT/"results/s05-4c4c-v3/comparison.json"
WIDTH = ROOT/"results/s05-4c4a-v1/phase.json"
SRC = ROOT/"src/dfxmproj2layer"
MOSA = "entry/Mosaicity/Mosaicity"
KEY = "entry/Color Key"
ANGLE = {k:f"entry/{k}/Center of mass/Center of mass" for k in ("mu","phi")}
HALO = 12
LOGICAL = ("valid","beta","betaBinary","diffractionValid","mosaicValid","comFinite",
           "positiveSignal","historicalMask","historicalMaskCoverage")
SCALAR = {
    "pct":dict(int="f4",beta="u1",betaScore="f4",betaBinary="u1",valid="u1"),
    "dfxm":dict(muCOM="f8",phiCOM="f8",zsum="f4",beta="u1",valid="u1",
        diffractionValid="u1",mosaicValid="u1",comFinite="u1",positiveSignal="u1",
        nearestLayer="u1",distanceToLayer_um="f4",historicalLabel="i4",
        historicalMask="u1",historicalMaskCoverage="u1")
}


def file_in(root, path):
    if path.resolve(strict=True)!=path or not path.is_relative_to(root):
        raise ValueError(f"Unexpected source path for {path.name}")
    return path


def check_fit():
    coords,tomo,_ = verify_fit_parents()
    fit = read(FIT)
    for path in [COORDS,PCT/"v1/arrays.json"]:
        assert fit["parents"][path.relative_to(ROOT).as_posix()]==digest(path)
    for name,sha in fit["outputs"].items():
        assert digest(FIT.parent/name)==sha
    assert digest(SRC/"phase_paths.py")==read(PHASE)["code"]["phase_paths.py"]
    width = read(WIDTH)["width"]
    assert width==1.375
    points = np.load(PCT/"v1/points.npz")
    pitch = float(points["dxP"])
    dx,dy = float(points["dx"]),float(points["dy"])
    assert (dx,dy)==(coords["dx"],coords["dy"])
    shifts,tilt = fit["models"]["C"]
    assert tilt==0
    np.testing.assert_allclose(shifts,coords["shifts"]["C"],rtol=0,atol=1e-12)
    matrix = np.array(fit["fits"]["C"])
    scales = 1+np.array(fit["best"]["C"]["params"][6:])/100
    np.testing.assert_allclose((matrix[:3,:3]*dx/pitch).T@(matrix[:3,:3]*dx/pitch),
                               np.diag(scales**2),atol=1e-12)
    reg = Registration(matrix,[dx,dy],coords["z"],shifts)
    error,roundtrip,verified = 0.,0.,0
    with h5py.File(FIT.parent/"reslices.h5") as old:
        np.testing.assert_array_equal(old["sections_one_based"][:],fit["reserved"])
        r,c = np.mgrid[0:201:9,0:501:13]
        c,r = c.ravel()+199,r.ravel()+549
        for j,k in enumerate(fit["reserved"]):
            layer = np.full(c.shape,k-1)
            xyz = reg.to_pct(c,r,layer)
            expected = pull(coords,fit,(np.c_[c,r]-1.5)/4,layer,"C")
            np.testing.assert_allclose(xyz[:,[1,0,2]],expected,atol=1e-10,rtol=0)
            cx,ry,near,distance,inside = reg.from_pct(xyz,(1024,1024))
            assert inside.all()
            np.testing.assert_array_equal(near,layer)
            roundtrip = max(roundtrip,float(max(abs(cx-c).max(),abs(ry-r).max(),distance.max())))
            actual = sample(tomo,xyz[:,[1,0,2]])
            saved = old["C"][j][r-549,c-199]
            np.testing.assert_array_equal(np.isfinite(actual),np.isfinite(saved))
            error = max(error,float(np.nanmax(abs(actual-saved))))
            verified += np.isfinite(actual).sum()
    assert error<1e-5 and roundtrip<1e-8
    return tomo,reg,pitch,width,fit,dict(reslice_error=error,reslice_points=int(verified),
         coordinate_roundtrip_max=roundtrip,nearest_angle_source="float64 exact lookup")


def read_layers(source,reg,output):
    base = source/"ex_situ_batch"
    zpath = PCT/"v1/zsum.npy"
    native_z = np.load(zpath,mmap_mode="r")
    import hashlib
    sha = hashlib.sha256()
    for k in range(48):
        sha.update(native_z[:,:,k].tobytes(order="F"))
    assert sha.hexdigest()==read(PCT/"v1/arrays.json")["zsum"]
    zsum = np.moveaxis(native_z,-1,0).copy()
    shape = zsum.shape
    assert shape==(48,1024,1024)
    angles = {k:np.empty(shape,"f8") for k in ANGLE}
    valid = np.empty(shape,bool)
    bounds, stats, hashes = [], [], {}
    key = None
    for layer in range(48):
        folder = base/"redo"/f"CuAlMn_nov2025_remount_mosa_layer_2x_{layer}"
        path,zfile = [file_in(source,folder/k) for k in ("maps.h5","zsum.npy")]
        z = np.load(zfile).squeeze()
        np.testing.assert_array_equal(z,zsum[layer])
        with h5py.File(path,"r") as h:
            for k,dset in ANGLE.items():
                angles[k][layer] = h[dset][:]
            raw = h[MOSA][:]
            valid[layer] = np.isfinite(raw).all(2)&np.any(raw>0,axis=2)
            rgb_key = h[KEY+"/Color Key"][:]
            phi_axis,mu_axis = [h[KEY+"/"+k][:] for k in ("mu","phi")]
            current = rgb_key,phi_axis,mu_axis
            if key is None:
                key = current
            for a,b in zip(current,key):
                np.testing.assert_array_equal(a,b)
            finite = np.isfinite(angles["mu"][layer])&np.isfinite(angles["phi"][layer])
            mosaic = valid[layer]&finite
            rebuilt = colorize(angles["phi"][layer],angles["mu"][layer],mosaic,*key)
            error = float(abs(rebuilt-raw).max())
            assert error<.005, (layer,error)
            rgb_mismatch = int(np.count_nonzero(np.any(abs(rebuilt-raw)>1e-10,axis=2)))
        cut = (z>0)|finite|valid[layer]
        r,c = np.nonzero(cut)
        # Include the legacy registration crop even where observations are missing.
        xy = np.array(list(product([min(c.min(),199),max(c.max(),699)],
                                   [min(r.min(),549),max(r.max(),749)])))
        bounds.append(reg.to_pct(*xy.T,np.full(len(xy),layer)))
        stats.append(dict(layer=layer+1,processed_label=layer,height_um=reg.height[layer],
                     zsum_positive=int((z>0).sum()),finite_com=int(finite.sum()),
                     diffraction_valid=int(valid[layer].sum()),rgb_max_error=error,rgb_mismatch=rgb_mismatch,
                     diffraction_support_disagreement=int((valid[layer]!=(z>0)).sum())))
        for file in [path,zfile]:
            hashes[file.relative_to(source).as_posix()] = digest_external(file)
    labelpath = file_in(source,base/"dfxm_exsitu_2x_mapin.mat")
    maskpath = file_in(source,base/"dfxm_exsitu_2x_compin.mat")
    labels = loadmat(labelpath,variable_names=["map_in2"])["map_in2"]
    mask = loadmat(maskpath,variable_names=["comp_in"])["comp_in"]
    assert labels.shape==(201,501,48) and labels.dtype==np.int32
    np.testing.assert_array_equal(labels>0,mask.astype(bool))
    for file in (labelpath,maskpath):
        hashes[file.relative_to(source).as_posix()] = digest_external(file)
    table(output/"layer_checks.csv",stats)
    return zsum,angles,valid,key,np.moveaxis(labels,-1,0),np.concatenate(bounds),hashes


def digest_external(path):
    import hashlib
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def phase_slab(tomo, lo, hi, width):
    """Exact finite-budget edge score for a zero-based YXZ box."""
    a = np.maximum(0,lo-HALO)
    b = np.minimum(tomo.shape,hi+HALO)
    v = tomo[tuple(slice(i,j) for i,j in zip(a,b))]
    _,score = phase_scores(v,width)
    return score[tuple(slice(i,j) for i,j in zip(lo-a,hi-a))]


def pct_slab(tomo,x,y,z,width,native,score=None):
    coords = (y,x,z)
    lo = np.floor([a[0] for a in coords]).astype(int)
    hi = np.ceil([a[-1] for a in coords]).astype(int)+1
    box = tuple(slice(a,b) for a,b in zip(lo,hi))
    if score is None:
        score = phase_slab(tomo,lo,hi,width)
    values = tomo[box]
    binary = (values>17.25)&(values<42)
    candidate = score>=.5
    if native:
        fields = [v.transpose(2,0,1) for v in (values,candidate,score,binary,np.isfinite(values))]
    else:
        xyz = xyz_grid(x-lo[1],y-lo[0],z-lo[2])
        positions = xyz[...,[1,0,2]].transpose(3,0,1,2)
        fields = [map_coordinates(v,positions,order=i,prefilter=False)
                  for v,i in [(values,1),(candidate,0),(score,1),(binary,0),
                              (np.isfinite(values),0)]]
        fields[-1] &= np.isfinite(fields[0])
    return dict(zip(SCALAR["pct"],fields))


def dfxm_slab(reg,xyz,zsum,angles,diffraction,key,labels):
    col,row,layer,dist,valid = reg.from_pct(xyz,zsum.shape[1:])
    idx = np.nonzero(valid)
    i,j,k = layer[idx],row[idx],col[idx]
    r,c = np.floor(j+.5).astype(int),np.floor(k+.5).astype(int)
    def scatter(x, dtype, fill=0):
        dest = np.full(valid.shape,fill,dtype)
        dest[idx] = x
        return dest
    mu,phi = (angles[a][i,r,c] for a in ("mu","phi"))
    diff = diffraction[i,r,c]
    finite = np.isfinite(mu)&np.isfinite(phi)
    intensity,positive = masked_zsum(zsum,i,j,k)
    np.testing.assert_array_equal(positive,intensity>0)
    in_crop = (r>=549)&(r<750)&(c>=199)&(c<700)
    hist = np.zeros(len(i),"i4")
    hist[in_crop] = labels[i[in_crop],r[in_crop]-549,c[in_crop]-199]
    colors = colorize(phi,mu,diff&finite,*key)
    rgb = np.zeros((*valid.shape,3),"u1")
    rgb[idx] = np.rint(255*colors).astype("u1")
    # HDF5 axes are reverse MATLAB order (channel,Z,X,Y).
    return dict(muCOM=scatter(mu,"f8",np.nan),phiCOM=scatter(phi,"f8",np.nan),
        zsum=scatter(intensity,"f4",np.nan),beta=scatter(positive,"u1"),valid=valid,
        diffractionValid=scatter(diff,"u1"),mosaicValid=scatter(diff&finite,"u1"),
        comFinite=scatter(finite,"u1"),positiveSignal=scatter(positive,"u1"),
        nearestLayer=scatter(i+1,"u1"),distanceToLayer_um=scatter(dist[idx],"f4",np.nan),
        historicalLabel=scatter(hist,"i4"),historicalMask=scatter(hist>0,"u1"),
        historicalMaskCoverage=scatter(in_crop,"u1"),mosa=rgb)


def grid_axes(tomo,points,native_pitch,pitch,demo):
    extent = np.asarray(tomo.shape)[[1,0,2]]
    lower = np.maximum(0,np.floor(points.min(0)).astype(int)-16)
    upper = np.minimum(extent-1,np.ceil(points.max(0)).astype(int)+16)
    if np.any(lower>upper):
        raise ValueError("No common PCT field")
    if demo:
        center = (lower+upper)//2
        lower = np.maximum(lower,center-[18,18,14])
        upper = np.minimum(upper,center+[18,18,14])
    # Anchor both grids at the first voxel center of full tomo3.
    ratio = pitch/native_pitch
    axes = [np.arange(int(np.ceil(a/ratio)),int(np.floor(b/ratio))+1)*ratio
            for a,b in zip(lower,upper)]
    return axes,lower,upper


def export(out,geometry,layers,pitch,demo=False):
    tomo,reg,native_pitch,width,fit,checks = geometry
    zsum,angles,diff,key,labels,points,source_hashes = layers
    native = pitch==native_pitch
    (x,y,z),bound0,bound1 = grid_axes(tomo,points,native_pitch,pitch,demo)
    print("Export YXZ", (len(y),len(x),len(z)), "pitch",pitch,"bounds",bound0,bound1,flush=True)
    shape = len(z),len(x),len(y)
    counts = np.zeros(48,"i8")
    coverage = 0
    # Verify a representative unchunked subvolume against two slabs.
    # Compare only the interior supported by identical physical halo.
    center = np.array([y[len(y)//2],x[len(x)//2],z[len(z)//2]]).astype(int)
    lo,hi = center-16,center+16
    whole = phase_slab(tomo,lo,hi,width)
    split = np.array([0,0,16])
    first = phase_slab(tomo,lo,hi-split,width)
    second = phase_slab(tomo,lo+split,hi,width)
    np.testing.assert_array_equal(whole,np.concatenate([first,second],axis=2))
    with h5py.File(out/"arrays.h5","x") as h:
        datasets = {}
        chunk = (min(8,shape[0]),min(128,shape[1]),min(128,shape[2]))
        for group,fields in SCALAR.items():
            for field,dtype in fields.items():
                k = f"{group}/{field}"
                datasets[k] = h.create_dataset(k,shape=shape,dtype=dtype,
                    chunks=chunk,compression="gzip",compression_opts=1,shuffle=True)
        rgb = h.create_dataset("dfxm/mosa",shape=(3,*shape),dtype="u1",
                               chunks=(3,*chunk),compression="gzip",compression_opts=1)
        for pos in range(0,len(z),12):
            jj = slice(pos,pos+12)
            zz = z[jj]
            pct = pct_slab(tomo,x,y,zz,width,native)
            dfxm = dfxm_slab(reg,xyz_grid(x,y,zz),zsum,angles,diff,key,labels)
            counts += np.bincount(dfxm["nearestLayer"].ravel(),minlength=49)[1:]
            coverage += dfxm["valid"].sum()
            assert np.isnan(dfxm["muCOM"][~dfxm["valid"]]).all()
            assert np.isnan(dfxm["distanceToLayer_um"][~dfxm["valid"]]).all()
            for group,fields in (("pct",pct),("dfxm",dfxm)):
                for name,data in fields.items():
                    if name!="mosa":
                        datasets[group+"/"+name][jj] = data.transpose(0,2,1)
            rgb[:,jj] = dfxm["mosa"].transpose(3,0,2,1)
        h["dfxm/colorKey"] = key[0].transpose(2,1,0)
        h["dfxm/colorKeyPhi_deg"] = key[1]
        h["dfxm/colorKeyMu_deg"] = key[2]
    assert coverage>0 and (demo or (counts>0).all())
    with h5py.File(out/"arrays.h5") as h:
        if native:
            for pos in range(0,len(z),24):
                jj = slice(pos,pos+24)
                actual = h["pct/int"][jj].transpose(2,1,0)
                np.testing.assert_array_equal(actual,tomo[np.ix_(y.astype(int),x.astype(int),
                                                                 z[jj].astype(int))])
        assert h["dfxm/mosa"].shape==(3,*shape)
    registration = dict(fixed="PCT full tomo3",moving="48 TF57 2x layer maps",
        model="Stage 2D.2 model C TF57 excursion + pose + independent scales",
        pctCropToCorrectedDfxm=reg.matrix,correctedDfxmToPctCrop=reg.inverse_matrix,
        transformConvention="[X Y Z 1] row, one-based PCT legacy crop to corrected DFXM indices",
        fullTomo3ZOffset=349,correctedDfxmAnchor=[251,325,261.5],
        nativeDetectorCenterColRow_zeroBased=[449,649],
        nativeDfxmNominalPitchXYZ_um=[*reg.pitch,5.],nativePctPitch_um=native_pitch,
        layerCenterSamz_um=reg.height,layerCenterRelative_um=reg.centered,
        sectionCorrectionXY_um=reg.shifts,layerSourceLabel=np.arange(48),
        layerIndexOneBased=np.arange(1,49),flaggedLayersOneBased=fit["flagged"],
        pitch_um=pitch,originXYZ_um=[x[0]*native_pitch,y[0]*native_pitch,z[0]*native_pitch],
        x_um=x*native_pitch,y_um=y*native_pitch,z_um=z*native_pitch,
        tomo3CropEnvelopeLowerXYZ_oneBased=bound0+1,tomo3CropEnvelopeUpperXYZ_oneBased=bound1+1,
        tomo3SizeYXZ=tomo.shape,outputSizeYXZ=(len(y),len(x),len(z)),
        zeroPosition="Center of full tomo3 voxel Y=1 X=1 Z=1",
        nativeAxes="tomo3 Y,X,Z; zsum native NPY detector row,column after squeeze; maps HDF5 row,column",
        outputAxes="Y,X,Z; mosa Y,X,Z,RGB; colorKey phi,mu,RGB",
        intensitySampling="native PCT exact or trilinear; Z-sum within-sheet support-gated bilinear",
        angularSampling="nearest measured height and nearest detector center; original degrees",
        maskSampling="nearest neighbor; no extrapolation past first or last layer center",
        distanceDefinition="Absolute pre-scale DFXM height distance to nearest measured samz center",
        calibrationNote="Nominal PCT pitch. Approximate landmark RMS 9.62 um. Effective correction and scales are specimen-dependent.")
    provenance = dict(schema="registered-volumes-1",parents={k:digest(path) for k,path in
         {"fit":FIT,"coordinates":COORDS,"pctArrays":PCT/"v1/arrays.json","phase":PHASE,
          "phaseWidthSource":WIDTH}.items()},sourceFiles=source_hashes,
        code={k.name:digest(k) for k in [Path(__file__).resolve(),SRC/"registered_volume.py",
              SRC/"phase_paths.py",ROOT/"experiments/pack_registered_stack.m",
              ROOT/"examples/view_tf57_registered.m"]},
        packages={k:version(k) for k in ("numpy","scipy","h5py")},pctEdgeWidth=width,
        pctEdgeBudget=12,pctBetaThreshold=.5,registration=registration,logicalFields=LOGICAL,
        keyConvention="Original HDF5 mu coordinate holds phi_deg; phi coordinate holds mu_deg; floor + clipping",
        historicDfxmSegmentation="Read-only map_in2 and comp_in, legacy rows 550:750 and columns 200:700; segmentation method unverified",
        checks={**checks,"phase_chunk_exact":True,"all_native_pct_exact":native,
                "dfxmCovered":int(coverage),"layerSamples":counts})
    save(out/"export.json",provenance)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--processed",type=Path,required=True)
    parser.add_argument("--fine-out",type=Path,help="Optional fresh directory for a fine-pitch demonstration")
    parser.add_argument("--pitch-um",type=float,help="Main export pitch, default native PCT")
    args = parser.parse_args()
    if args.pitch_um is not None and (not np.isfinite(args.pitch_um) or args.pitch_um<=0):
        parser.error("Expected a finite positive --pitch-um")
    out = args.out.resolve()
    fine = args.fine_out.resolve() if args.fine_out else None
    for folder in (out,fine) if fine else (out,):
        if folder.parent!=PCT or folder.exists():
            parser.error("Use fresh results/pct_registration directories")
    if out==fine:
        parser.error("Use distinct output directories")
    out.mkdir()
    geometry = check_fit()
    layers = read_layers(args.processed.resolve(strict=True),geometry[1],out)
    if fine:
        from shutil import copyfile
        fine.mkdir()
        copyfile(out/"layer_checks.csv",fine/"layer_checks.csv")
        export(fine,geometry,layers,geometry[1].pitch[0],demo=True)
    export(out,geometry,layers,args.pitch_um if args.pitch_um is not None else geometry[2])


if __name__=="__main__":
    main()
