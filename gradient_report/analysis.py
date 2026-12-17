"""Run from the darfix root with the local DARLING Python, -I -B and --save.
Use the project-local cache settings in dfxm.ps1. Existing outputs are never replaced.
"""
import h5py,numpy as np
from scipy.stats import theilslopes
import pathlib
row=np.arange(256)*4+1.5
def fit(e,cut=15):
    ok=np.isfinite(e).sum(1)>=cut
    x=row[ok];y=np.nanmedian(e[ok],axis=1)
    m,b,*_=theilslopes(y,x,method='joint')
    return m,b,x,y
samples=[]
for typ,path in [('TF57','tf57/TF57_DARLING.h5'),('Midlayer','midlayer/midlayer.h5')]:
    assert pathlib.Path(path).resolve().is_relative_to(pathlib.Path(__file__).resolve().parent.parent)
    with h5py.File(path,'r') as f:
        tf=typ=='TF57'
        e=f['interior_microstrain' if tf else 'relative_microstrain'][:]
        spec=f['ccmth_profile'][:] if tf else f['zsums'][:].transpose(1,2,0)
        ang=f['ccmth_deg'][:]
        ref=f.attrs['reference_ccmth_deg' if tf else 'reference_deg']
        m,b,x,y=fit(e)
        total=spec.sum(2)
        frac=(spec[:,:,0]+spec[:,:,-1])/np.maximum(total,1)
        alt=np.where(frac<.02,e,np.nan)
        deep=e.copy();deep[total<np.nanmedian(total[np.isfinite(e)])]=np.nan
        clip=np.where(np.isfinite(e),1e6*np.deg2rad((spec[:,:,1:-1]@ang[1:-1])/np.maximum(1,spec[:,:,1:-1].sum(2))-ref)/np.tan(np.deg2rad(ref)),np.nan)
        print(typ,ref,'N',np.isfinite(e).sum(),'rows',len(x),x[[0,-1]],m,b,'delta',m*np.ptp(x),'median abs dev',np.median(abs(y-(m*x+b))),'alt,bright,clip',fit(alt)[0],fit(deep)[0],fit(clip)[0])
        print('steps',1e6*np.deg2rad(np.diff(ang).mean())/np.tan(np.deg2rad(ref)), 'ang/slope',np.rad2deg(m*1e-6*np.tan(np.deg2rad(ref))))
        print('thirds', [fit(a,8)[0] if (np.isfinite(a).sum(1)>=8).sum()>5 else None for a in np.array_split(e[:,np.isfinite(e).any(0)],3,axis=1)])
        samples.append((typ,e,m,b,x,y,fit(alt)[0],fit(deep)[0],fit(clip)[0]))

import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from pathlib import Path
from io import BytesIO
import re,sys
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.unicode_minus':True})
out=Path(__file__).resolve().parent if '__file__' in globals() else Path('gradient_report')
W,H=612,792
ink='#142e43'; text='#203c50'; teal='#006e71'; red='#b64125'; gray='#50677a'; blue='#e8f3f2'; rule='#cddae0'
stream=BytesIO()
pdf=PdfPages(stream,metadata={'Title':'Why measured strain varies with detector height','Author':'CuAlMn DFXM analysis'})
def box(x,y,w,h,c):
    f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=f.transFigure,color=c,lw=0,zorder=-1))
def write(x,y,s,size=11,bold=False,color=text,maxw=None,link=None):
    obj=f.text(x/W,1-y/H,s,va='top',ha='left',fontsize=size,weight='bold' if bold else 'normal',color=color,url=link)
    length=obj.get_window_extent(renderer=renderer).width
    if length>(maxw or W-x-35)+1: print('OVERWIDTH',round(length),s)
def para(y,s,x=44,w=524,sz=11,leading=15.5,color=text):
    line=''
    for word in s.split():
        tmp=(line+' '+word).strip()
        if renderer.get_text_width_height_descent(tmp,FontProperties(size=sz),False)[0]>w-2:
            write(x,y,line,sz,color=color,maxw=w); y+=leading; line=word
        else: line=tmp
    write(x,y,line,sz,color=color,maxw=w)
    return y+leading
def start(page,tag,title):
    global f,renderer
    f=plt.figure(figsize=(8.5,11),dpi=72)
    renderer=f.canvas.get_renderer()
    box(44,29,22,4,teal)
    write(44,44,'CuAlMn     /     DARK-FIELD X-RAY MICROSCOPY',9,True,teal)
    write(424,44,tag,8.8,True,gray)
    write(44,77,title,21,True,ink)
    box(44,746,524,.8,rule)
    write(44,756,'NOVEMBER 2025 REMOUNT     /     QUENCHED CuAlMn',8.5,True,gray)
    write(524,756,f'{page}  /  3',9,True,teal)
def finish(n):
    pdf.savefig(f)
    if '--save' in sys.argv:
        with (out/f'page_{n}.png').open('xb') as handle:f.savefig(handle,format='png',dpi=155)
    plt.close(f)
def head(y,s):write(44,y,s,13.3,True,ink)
start(1,'01    /    OBSERVATION','Why measured strain varies with height')
print('lead',para(118,'The TF57 projection shows a strong vertical trend. Off-axis diffraction through the objective is a plausible cause. The midlayer shows a much smaller trend whose sign depends on which pixels are kept. An optical calibration is needed before attributing either slope to the crystal.',sz=11.8,leading=16.2))
box(44,198,524,1,rule)
for i,(name,e,m,b,x,y,*_) in enumerate(samples):
    X=44+270*i
    write(X,214,['TF57 projection, redo','Midlayer, layer 30 position'][i],12.5,True,ink)
    write(X,235,f'{m:+.3f} µε per raw detector pixel'.replace('-','−'),11,True,teal)
    a=f.add_axes([(X+42)/W,1-407/H,203/W,139/H])
    a.spines[['right','top','bottom','left']].set_visible(False)
    a.set_axisbelow(True);a.grid(axis='y',color=rule,lw=.6)
    a.axhline(0,color=gray,lw=.6)
    a.scatter(x,y,s=7,color=teal,alpha=.82,edgecolors='none')
    a.plot(x,m*x+b,color=red,lw=1.7)
    a.set_xlim(100,900);a.set_xticks([200,400,600,800])
    a.set_ylim(*[(-1600,1450),(-400,400)][i])
    a.set_yticks([[-1200,-600,0,600,1200],[-400,-200,0,200,400]][i])
    a.tick_params(labelsize=8.8,colors=gray,length=0,pad=5)
    a.set_xlabel('Raw detector row',fontsize=9.5,color=gray)
write(44,458,'Row medians (µε)',9.6,True,teal)
write(154,458,'Theil–Sen line',9.6,True,red)
write(251,458,'The two panels use different vertical scales.',9.6,False,gray)
head(492,'What the fitted lines mean')
print('lines',para(516,'As row number increases, the fitted TF57 value falls by 2,490 µε over 716 raw pixels. The median absolute departure of the row medians from that line is only 35 µε. The midlayer falls by 84 µε over 532 pixels, less than its typical departure of 91 µε. A single slope describes the projection much better.'))
head(598,'How the profiles were measured')
print('methods',para(623,'Each acquisition has 11 monochromator settings, with 41 φ × 40 μ frames per setting. Both use 4 × 4 binning, background suppression and no flux normalization. We fitted rows with at least 15 valid bins, using raw pixel coordinates increasing downward. TF57 contributes 180 rows and the midlayer 134.',sz=10.7,leading=14.7))
print('note',para(699,'The illumination, optics, sampled volume and masks differ. The slopes are in detector coordinates. A physical strain gradient per millimetre requires a calibrated sample-space scale for each acquisition.',sz=9.5,leading=13,color=gray))
finish(1)
start(2,'02    /    MECHANISM','How the objective can create a slope')
head(119,'A uniform lattice can give different peak positions')
print('physics',para(144,'Consider two equally spaced sets of lattice planes at different heights. To reach the same finite objective aperture, their diffracted rays travel at slightly different angles. The lens therefore accepts a different range of scattering vectors at each height. Near the optical axis the center of that range moves approximately linearly with position. A ray trace can predict this shift [1].'))
print('physics2',para(231,'As the monochromator sweeps wavelength, each position reaches its highest accepted intensity at a slightly different setting. Summing over φ and μ can admit more orientations while preserving this height dependence in the wavelength centroid.'))
box(44,299,524,155,blue)
write(57,311,'Two angles enter the strain estimate',12,True,teal)
write(57,336,'Δd / d  ≈  cot(α) Δα  −  cot(θ) Δθ',14.5,True,ink)
print('eq',para(361,'Here α is the monochromator Bragg angle (ccmth), and θ is half the accepted sample scattering angle. Changes are in radians. This follows from λ ∝ sin α and λ = 2d sin θ [2]. Treating θ as constant leaves only the first term. Variation of θ then appears as strain even when d is uniform.',57,495,10.6,14.6))
head(475,'What an optical explanation would have to reproduce')
print('calc',para(501,'The intensity-weighted histogram mode of the TF57 centroids sets α₀ = 5.96603°. One 0.0032° step corresponds to about 534 µε. The fitted change across the image therefore requires a centroid shift of roughly 4.66 scan steps, or 0.0149° in ccmth. For illustration, at a sample Bragg angle of 9°, a uniform lattice would require about 0.045° of change in the accepted full scattering angle 2θ. That angle is a prediction target for a ray trace.'))
head(611,'Why calibration matters')
print('darfix',para(636,'Darfix 7.1.1 includes a vertical ccmth correction based on effective pixel size, sample-to-objective distance and scattering geometry [3]. Its sign depends on coordinate conventions. Verify image inversion, motor signs, magnification and the pupil position before applying it. The saved maps alone cannot determine these quantities. No calibrated ray trace was run.',sz=10.6,leading=14.8))
finish(2)
start(3,'03    /    TESTS','Which explanations survive the checks?')
print('test',para(119,'We repeated the row fits on the saved profiles, changing one selection or weighting choice at a time. Values are slopes in µε per raw pixel. The original masks already reject signals concentrated at the ends of the scan.',sz=10.8,leading=15))
for j,vals in enumerate([('Selection or calculation','TF57','Midlayer'),('Original strain masks',samples[0][2],samples[1][2]),('Combined endpoint intensity below 2% of total',samples[0][6],samples[1][6]),('Retain the brighter half of valid bins',samples[0][7],samples[1][7]),('Recompute centroids without the two end channels',samples[0][8],samples[1][8])]):
    Y=181+25*j
    box(44,Y,524,25,ink if j==0 else (blue if j%2 else '#f3f6f8'))
    for k,val in enumerate(vals):
        write([53,395,475][k],Y+6,val if isinstance(val,str) else f'{val:+.3f}'.replace('-','−'),10.2,j==0 or k>0,'white' if not j else ink)
print('test2',para(318,'Tighter endpoint selection retains 11,012 of 12,810 TF57 bins and 21,376 of 22,368 midlayer bins. TF57 stays steep. The midlayer slope approaches zero and changes sign. The mask also changes which regions contribute, so this test cannot isolate truncation alone.',sz=10.5,leading=14.3))
head(386,'What else could cause the trend?')
for Y,label1,body in [
(409,'Depth and orientation','A projection can mix multiple domains. Their relative intensities may vary with height and move a shared centroid. Compare peak-resolved fits and narrow φ–μ windows within the same projection.'),
(478,'Drift and beam motion','During a sequential energy scan, beam walk or specimen motion can shift features between channels. Register stable landmarks and repeat the sweep in reverse to test time-dependent bias.'),
(547,'Real lattice variation','Residual stress after quenching, bending or a composition gradient can change lattice spacing. A single reflection cannot separate stress from changes in the stress-free spacing.')]:
    write(44,Y,label1,10.5,True,teal)
    print('cause',para(Y,body,195,373,10.05,13.3))
box(44,604,524,66,blue)
print('decisive',para(614,'Best next test   Scan a uniform reference with the same optics. Repeat the sample scan after a known vertical translation. Compare matched sample features at different detector rows. A reproducible shift tied to detector row supports an optical correction. Keep both original and corrected maps.',54,504,9.7,12.4))
write(44,683,'[1] Poulsen et al.  •  Geometrical optics in DFXM, §5.3 and Fig. 6  •  arXiv 2007.09475',8.7,False,teal,link='https://arxiv.org/pdf/2007.09475#page=9')
write(44,697,'[2] IUCr Online Dictionary of Crystallography  •  Bragg’s law',8.7,False,teal,link='https://dictionary.iucr.org/Bragg%27s_law')
write(44,711,'[3] Local Darfix 7.1.1  •  _processing/gradient_correction.py and strain.py',8.7,False,gray)
write(44,725,'Data   tf57/TF57_DARLING.h5  •  midlayer/midlayer.h5  •  DARLING 2.0.0',8.7,False,gray)
finish(3)
pdf.close()
payload=stream.getvalue()
assert len(re.findall(rb'/Type /Page\b',payload))==3
if '--save' in sys.argv:
    with (out/'CuAlMn_strain_gradient.pdf').open('xb') as handle: handle.write(payload)

