"""Compare thin and compound lenses at the TF57 detector. Run with DARLING."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import scipy
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from dfxmproj2layer.crl import trace, characteristic_distance
from dfxmproj2layer.strain import fit_strain_rows, aperture_gradient

N, T, ENERGY = 87, 1.6, 19.
F17 = 21195.  # Poulsen 2017, p. 1448, one 50 µm radius Be lenslet at 17 keV
INK, SOFT, TEAL, RUST, PALE = "#112d46", "#405c72", "#00766e", "#b2471f", "#eef5f7"


def evaluate(inventory, product):
    with inventory.open(encoding="utf-8", newline="") as fp:
        g = next(csv.DictReader(fp))
    if g["scan"] != "8.1":
        raise ValueError("Expected TF57 projection first")
    with h5py.File(product, "r") as f:
        if f.attrs["binning"] != 4:
            raise ValueError("Expected 4 x 4 spatial means")
        fit = fit_strain_rows(f["interior_microstrain"][:])
    angle = float(g["obpitch"])
    cosine = np.cos(np.deg2rad(angle))
    location = float(g["obx"])/cosine
    screen = abs(float(g["mainx"]))/cosine
    detector_pitch = float(g["pitch_um"])*float(g["binning"])/float(g["optic"])

    def output(eff, mag):
        p = detector_pitch / mag
        grad = -aperture_gradient(p, eff, angle)
        return dict(effective_mm=eff, magnification=mag, pitch_um=p,
                    predicted_ue_per_px=grad, predicted_ue_per_um=grad/p,
                    measured_ue_per_um=fit.slope/p, ratio=fit.slope/grad,
                    residual_ue_per_px=fit.slope-grad)

    def stack(entrance, focal):
        rays, matrix = trace(N,T,focal,entrance,screen)
        if abs(matrix[0,1]) > 1e-7 or matrix[0,0] >= 0:
            raise ValueError("Expected focused inverted image")
        result = output(characteristic_distance(rays), -matrix[0,0])
        result.update(entrance_mm=entrance, center_mm=entrance+N*T/2,
                      exit_mm=entrance+N*T, focus_B_mm=matrix[0,1],
                      focal_per_lens_mm=focal, implied_keV=17*np.sqrt(focal/F17))
        return result

    thin = output(location, (screen-location)/location)
    focal = F17*(ENERGY/17)**2
    def focus(d, f):
        return trace(N,T,f,d,screen)[1][0,1]
    entrance = brentq(lambda x: focus(x, focal), 100, 500)
    cases = dict(thin=thin, nominal=stack(entrance, focal))
    for key, d in [("center",location-N*T/2), ("entrance",location)]:
        cases[key] = stack(d, brentq(lambda f: focus(d, f), 18000, 50000))
    benchmark = trace(69,1.6,F17,289.,5000.)[0]
    return dict(angle_deg=angle, motor_mm=location, detector_mm=screen, mainx_abs_mm=abs(float(g["mainx"])),
                scintillator_pitch_um=detector_pitch, lenssel=float(g["lenssel"]),
                obz_mm=float(g["obz"]), obx_mm=float(g["obx"]),
                obz_difference_mm=float(g["obz"])-location*np.sin(np.deg2rad(angle)),
                measured_ue_per_px=fit.slope, rows=len(fit.row), n=N, spacing_mm=T,
                radius_um=50, nominal_keV=ENERGY, reference_f17_mm=F17,
                poulsen_2017_prediction_per_m=2.93,
                discrete_69_per_m=1000/characteristic_distance(benchmark), cases=cases)


def page(d, crl, path, dpi):
    fig = plt.figure(figsize=(16,10), facecolor="white")
    def label(x,y,s,size=13,color=INK,bold=False, **kw):
        fig.text(x/16,1-y/10,s,va="center",fontsize=size,color=color,
                 fontweight="bold" if bold else "normal",**kw)
    def bar(y):
        fig.add_artist(plt.Line2D([.033,.967],[1-y/10]*2,lw=1,color="#c3d4dc"))
    def ax(x,y,w,h):
        return fig.add_axes([x/16,1-(y+h)/10,w/16,h/10])
    def step(y,k,title):
        label(.55,y,k,13,TEAL,True)
        label(1.01,y,title,14,INK,True)
    t, c = d["cases"]["thin"], d["cases"]["nominal"]
    case = c if crl else t
    label(.53,.37,"TF57    /    OPTICAL CONTRIBUTION TO APPARENT STRAIN",11,TEAL,True)
    label(15.45,.37,"02    /    CRL" if crl else "01    /    THIN APERTURE",11,TEAL,True,ha="right")
    label(.51,.92,"A compound lens selects rays across the whole stack" if crl else
          "A thin aperture selects rays through one plane",24,INK,True)
    label(.54,1.43,"Candidate ID03 objective    •    87 Be lenslets    •    50 µm radius    •    1.60 mm pitch    •    19.0 keV assumed" if crl else
          f"TF57 projection    •    2θ = {d['angle_deg']:.6f}°    •    obx = {d['obx_mm']:.1f} mm    •    |mainx| = {d['mainx_abs_mm']:,.0f} mm    •    {d['scintillator_pitch_um']:.2f} µm per saved pixel at the scintillator",13,SOFT)
    bar(1.77)
    if not crl:
        step(2.12,"1","Recover the distances along the diffracted beam")
        label(.56,2.64,r"$L=\mathrm{obx}/\cos(2\theta)$"+f" = {d['motor_mm']:.2f} mm",16)
        label(.56,3.12,r"$S=|\mathrm{mainx}|/\cos(2\theta)$"+f" = {d['detector_mm']:.2f} mm",16)
        label(.56,3.57,"L ends at the aperture. S ends at the detector.",12,SOFT)
        step(4.11,"2","Connect a change in ray angle to apparent strain")
        label(.56,4.66,r"$\lambda=2d\sin\theta \quad\Rightarrow\quad \frac{\Delta\lambda}{\lambda}"
              r"\simeq\frac{\Delta(2\theta)}{2\tan\theta}$",16)
        label(.56,5.23,r"$\Delta(2\theta)\simeq-h/L \quad\Rightarrow\quad"
              r"\frac{\partial\varepsilon_{\rm app}}{\partial h}=-\frac{1}{2L\tan\theta}$",16)
        label(.56,5.77,"With d fixed, the wavelength shift appears as strain at fixed analysis angle.",11.5,SOFT)
        step(6.33,"3","Convert one saved detector pixel to object height")
        label(.56,6.87,r"$M=(S-L)/L$"+f" = {t['magnification']:.3f}     p = {d['scintillator_pitch_um']:.2f}/M = {t['pitch_um']:.5f} µm",15)
        label(.56,7.33,r"$g_{\rm px}=-10^6\,p/(2L\tan\theta)$   with p and L in matching units.",13)
        diagram = ax(8.65,2.53,6.5,2.55)
        diagram.set(xlim=(-.35,6.65),ylim=(-1.5,1.35))
        diagram.axis("off")
        diagram.plot([0,6.05],[0,0],ls=":",color=SOFT)
        diagram.plot([0,0],[-.25,1.08],color=INK,lw=2)
        diagram.plot([6,6],[-1.06,.25],color=INK,lw=2)
        for sign in (-1,1):
            diagram.plot([3,3],[sign*.12,sign*.87],color=INK,lw=6)
        diagram.plot([0,3,6],[.87,0,-.87],lw=2.6,color=TEAL)
        diagram.scatter([0,6],[.87,-.87],s=55,color=RUST,zorder=5)
        for x,y,txt in [(0,1.23,"Object"),(3,1.14,"Aperture"),(5.85,.56,"Detector"),
                        (.49,.43,"+h"),(5.25,-1.18,"Row increases ↓")]:
            diagram.text(x,y,txt,ha="center",color=INK,fontsize=12)
        diagram.annotate("",(3,-.67),(0,-.67),arrowprops=dict(arrowstyle="<->",color=SOFT))
        diagram.text(1.5,-.99,"L",color=INK,ha="center",fontsize=13)
        label(8.67,2.14,"Chief ray in the scattering plane",14,INK,True)
        label(8.67,5.27,"Schematic along the optical axis. Image distance compressed.",11,SOFT)
        label(8.67,5.91,"Why the sign is negative",14,TEAL,True)
        label(8.67,6.68,"A higher point requires a shallower ray to reach the aperture.\n"
              "For upward diffraction and one image inversion, that point\n"
              "lands lower on the detector. Saved rows increase downward.",12,SOFT,linespacing=1.65)
    else:
        step(2.12,"1","Trace each ray through identical refracting elements")
        label(.56,2.61,r"$f=R/(2\delta)\approx 21.195\,(19/17)^2=26.48\ \mathrm{m}$",15)
        label(.56,3.09,r"$y_j=a_j h+b_j u \qquad u_{\rm out}=u_{\rm in}-y_j/f$",16)
        label(.56,3.55,r"h is object height and u the launch angle. Between lenses, $y_{j+1}=y_j+T u_{\rm out}$.",11.5,SOFT)
        step(4.06,"2","Find the direction with the least absorption")
        label(.56,4.59,r"$-\ln P=\mathrm{constant}+k\sum_j y_j^2 \quad (k>0)$",16)
        label(.56,5.14,r"$\partial_u\sum_j y_j^2=0\quad\Rightarrow\quad"
              r"u_*=-h\,\frac{\sum_j a_j b_j}{\sum_j b_j^2}=-h/L_{\rm eff}$",16)
        label(.56,5.70,"Equal parabolic lenslets give equal weights. Hard clipping is neglected.",11.5,SOFT)
        step(6.22,"3","Focus the stack and recalculate the image scale")
        label(.56,6.73,r"$y_{\rm image}=A h+B u \qquad B=0,\quad M=|A|$"+f"     p = {d['scintillator_pitch_um']:.2f}/M µm",14)
        label(.56,7.23,r"$g_{\rm px}=-10^6\,p/(2L_{\rm eff}\tan\theta)$   with p and L in matching units.",13)
        label(8.71,2.12,"Most transmitted ray from +100 µm",14,INK,True)
        rays,_ = trace(N,T,c["focal_per_lens_mm"],c["entrance_mm"],d["detector_mm"])
        pos = c["entrance_mm"]+T*(.5+np.arange(N))
        z = 100*(rays[:,0]-rays[:,1]/c["effective_mm"])
        panel = ax(9.34,2.54,5.96,2.22)
        panel.axvspan(c["entrance_mm"],c["exit_mm"],color="#dfecef")
        panel.axhline(0,color=SOFT,lw=.8)
        panel.plot(np.r_[0,pos],np.r_[100,z],color=TEAL,lw=2.6)
        panel.plot([0,420],[100,100*(1-420/t["effective_mm"])],ls="--",color=RUST,lw=1.5)
        panel.set(xlim=(0,440),ylim=(-30,112),xlabel="Distance along the optical axis (mm)",
                  ylabel="Height (µm)",xticks=[0,100,200,280,350,420])
        panel.text(349,80,"87 lenses",ha="center",color=INK,weight="bold")
        panel.spines[["top","right"]].set_visible(False)
        label(8.72,5.51,"Solid green   CRL ray",11.5,TEAL,True)
        label(11.53,5.51,"Dashed orange   thin chief ray",11.5,RUST,True)
        label(8.72,6.01,f"Focus at S = {d['detector_mm']:.2f} mm requires entry at {c['entrance_mm']:.2f} mm.",12)
        label(8.72,6.44,f"Stack midpoint  {c['center_mm']:.2f} mm     •     obx projected  {d['motor_mm']:.2f} mm",12)
        label(8.72,6.87,f"Effective distance  {c['effective_mm']:.2f} mm     •     M = {c['magnification']:.3f}     •     p = {c['pitch_um']:.5f} µm",12)
        label(8.72,7.33,"TF57 lens identity and motor reference remain unconfirmed.",12,RUST,True)
    fig.add_artist(Rectangle((.032,.094),.936,.131,transform=fig.transFigure,color=PALE,zorder=-1))
    for x,name,value,col in [(.76,"PREDICTED",f"{case['predicted_ue_per_px']:.3f} µε/px",TEAL),
                             (4.54,"MEASURED",f"{d['measured_ue_per_px']:.3f} µε/px",INK),
                             (8.28,"MEASURED / PREDICTED",f"{case['ratio']:.2%}",INK),
                             (12.10,"MEASURED − PREDICTED",f"{case['residual_ue_per_px']:+.3f} µε/px",RUST)]:
        label(x,8.14,name,10.5,SOFT,True)
        label(x,8.66,value.replace("-","−"),18,col,True)
    label(.55,9.38,"Poulsen et al. (2017), pp. 1443–1444, 1448   •   La Bella et al. (2026), DOI 10.1107/S1600576726005200   •   Conditional stack model, no correction applied." if crl else
          "Poulsen et al. (2021), pp. 1564–1565, Eq. 46 and §6.2   •   Theil–Sen fit to 180 TF57 row medians   •   The optical sign assumes no later camera flip.",11,SOFT)
    with path.open("xb") as f:
        fig.savefig(f,format="png",dpi=dpi)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--preview",action="store_true")
    args = parser.parse_args()
    files = [(args.data / name).resolve(strict=True) for name in
             ("tf57_match/inventory.csv","tf57/TF57_DARLING.h5")]
    out = args.output.resolve()
    if (not all(p.is_relative_to(ROOT/"data") for p in files)
            or out.parent != ROOT/"results/strain_gradient"):
        parser.error("Use workspace data and a new run directory in results/strain_gradient/")
    d = evaluate(*files)
    out.mkdir()
    for crl, name in [(False,"thin_aperture.png"),(True,"compound_lens.png")]:
        page(d,crl,out/name,85 if args.preview else 200)
        files.append(out/name)
    files.extend([Path(__file__).resolve(), ROOT/"src/dfxmproj2layer/crl.py",
                  ROOT/"src/dfxmproj2layer/strain.py"])
    d["sha256"] = {p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in files}
    d["versions"] = dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                         matplotlib=matplotlib.__version__,h5py=h5py.__version__)
    with (out/"comparison.json").open("x",encoding="utf-8") as fp:
        json.dump(d,fp,indent=2,allow_nan=False)
    print("Case, L_eff, M, pitch, prediction, measured/model, required energy")
    for name, case in d["cases"].items():
        print(name, *(round(case[k],6) for k in ("effective_mm","magnification","pitch_um",
              "predicted_ue_per_px","ratio")),case.get("implied_keV"))


if __name__ == "__main__":
    main()
