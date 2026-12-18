"""Animate TF57's illustrative angular overlap, using the same functions as the still."""
import argparse
from hashlib import sha256
from importlib.metadata import distributions
import json
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
EXTRA = (ROOT / ".dfxm/manim-v1").resolve(strict=True)
if not EXTRA.is_relative_to(ROOT / ".dfxm"):
    raise ValueError("Expected workspace-local Manim packages")
sys.path.append(str(EXTRA))
sys.path.insert(0, str(ROOT / "experiments"))
import render_tf57_overlap as model
import manim as m
import numpy as np
from matplotlib import colormaps

BG, WHITE, SOFT, RULE = "#091624", "#f3f8fe", "#b1c6d9", "#304459"
PURPLE, GREEN, ORANGE, CYAN = "#b29bff", "#49deb1", "#ff9a45", "#61d9fa"


def xy(x, y):
    return np.array([x-8, 4.5-y, 0.])


def line(x0, y0, x1, y1, color=RULE, width=1):
    return m.Line(xy(x0,y0), xy(x1,y1), color=color, stroke_width=width)


def label(string, x, y, size=22, color=WHITE, align="left", bold=False):
    t = m.Text(string, font="Segoe UI", font_size=size, color=color,
               weight="BOLD" if bold else "NORMAL", disable_ligatures=True)
    t.move_to(xy(x, y))
    if align == "left":
        t.shift(m.RIGHT*t.width/2)
    elif align == "right":
        t.shift(m.LEFT*t.width/2)
    return t


def poly(x, y, color, width=3, fill=0):
    points = np.column_stack((np.asarray(x)-8, 4.5-np.asarray(y), np.zeros(len(x))))
    path = m.VMobject(stroke_color=color, stroke_width=width, fill_color=color, fill_opacity=fill)
    return path.set_points_as_corners(points)


def analytic(t):
    """Closed-form Gaussian overlaps and their derivative with respect to t in mrad."""
    value, derivative = 0., 0.
    b = model.PUPIL_SIGMA
    for a, center, sigma in model.COMPONENTS:
        var = sigma**2 + b**2
        term = a*np.sqrt(2*np.pi/var)*sigma*b*np.exp(-.5*(t+center)**2/var)
        value += term
        derivative -= (t+center)*term/var
    return value, derivative


class Overlap(m.Scene):
    def construct(self):
        angles, theta, length = self.parameters
        shifts = model.shifts(angles, angles[5], theta)
        start, stop = shifts[0], shifts[-1]
        curve = model.response()
        peak = curve.max()
        def intensity(t):
            return np.interp(t, model.U, curve) / peak

        self.add(label("TF57    /    ANGULAR ACCEPTANCE", .5, .34, 17, CYAN, bold=True),
                 label("Uniform illumination    •    Illustrative profiles    •    L = 347.33 mm", 15.5, .34,
                       17, SOFT, "right"), line(.5,.64,15.5,.64))
        self.add(label("Angular overlap", .52, 2.02, 21, bold=True),
                 label("Diffraction", 3.12, 2.03, 18, PURPLE, bold=True),
                 label("Acceptance", 4.57, 2.03, 18, GREEN, bold=True),
                 label("Product", 6.28, 2.03, 18, ORANGE, bold=True))
        self.add(label("Convolution at the selected height", .52, 5.52, 22, bold=True),
                 label("Intensity across the scan", 8.6, 2.02, 22, bold=True),
                 label("Height profile", 13.36, 2.02, 22, bold=True))
        self.add(line(7.75,1.83,7.75,8.36), line(.5,8.46,15.5,8.46))
        self.add(label("Orange area = integral of diffraction × acceptance. All intensities share one model maximum.",
                       .5, 8.73, 17, SOFT))
        self.add(label("Height increases upward", 15.5,8.73,17,SOFT,"right"))
        left, right, top, base = 1.02, 7.24, 2.55, 7.63
        mx, mw, px, pw = 8.68, 4.24, 13.40, 2.04
        def ypos(h):
            return top+(180-h)*(base-top)/360
        def xangle(u):
            return left+(u+1.5)*(right-left)/3
        def fraction(s):
            return (s-start)/(stop-start)
        def xs(s):
            return left+fraction(s)*(right-left)
        for y0, y1 in [(2.50,4.35),(5.99,base)]:
            for v in [0,.5,1]:
                y = y1-v*(y1-y0)
                self.add(line(left,y,right,y),label(f"{v:g}",left-.11,y,15,SOFT,"right"))
            self.add(line(left,y0,left,y1))
        for u in [-1.5,-1,-.5,0,.5,1,1.5]:
            self.add(label(f"{u:g}".replace("-","−"), xangle(u),4.57,15,SOFT,"center"))
        self.add(label("Outgoing angle relative to the lens axis  (mrad)",4.1,4.93,17,SOFT,"center"))
        for i in (0,5,10):
            tick = f"{angles[i]:.5f}°"
            align = {0:"left",5:"center",10:"right"}[i]
            self.add(label(tick, xs(shifts[i]),7.9,15,SOFT,align),
                     label(tick, mx+fraction(shifts[i])*mw,7.9,14,SOFT,align))
        self.add(label("ccmth",4.12,8.21,17,SOFT,"center"),
                 label("ccmth",mx+mw/2,8.21,17,SOFT,"center"),
                 label("Relative intensity",px+pw/2,8.21,16,SOFT,"center"))
        hgrid = np.linspace(180,-180,721)
        sgrid = np.linspace(start,stop,641)
        data = intensity(sgrid[None,:]+hgrid[:,None]/length)
        image = m.ImageMobject(colormaps["inferno"](data,bytes=True))
        image.stretch_to_fit_width(mw).stretch_to_fit_height(base-top)
        image.move_to(xy(mx+mw/2,(top+base)/2))
        self.add(image)
        for h in (180,90,0,-90,-180):
            y = ypos(h)
            self.add(label(f"{h:+d}".replace("-","−"),mx-.12,y,16,SOFT,"right"),
                     line(px,y,px+pw,y))
        self.add(label("µm",mx-.12,top-.28,15,SOFT,"right"))
        for v in [0,.5,1]:
            self.add(line(px+pw*v,top,px+pw*v,base),
                     label(f"{v:g}",px+pw*v,7.9,15,SOFT,"center"))
        # Reuse glyph outlines instead of invoking a text renderer on each frame.
        glyphs = {c: label(c, 0, 0, 19, WHITE,"center",True) for c in "0123456789.+−"}
        def number(value, x, y, color):
            group = m.VGroup()
            for k, c in enumerate(value.replace("-","−")):
                glyph = glyphs[c].copy().set_color(color)
                group.add(glyph.move_to(xy(x+.153*k,y+(.074 if c=="." else 0))))
            return group
        for x, name in [(.54,"ccmth (°)"),(4.1,"Height (µm)"),(7.65,"Relative intensity"),(11.50,"Slope per µm")]:
            self.add(label(name,x,1.50,17,SOFT))
        shift = m.ValueTracker(start)
        height = m.ValueTracker(155.)
        u = np.linspace(-1.5,1.5,301)
        heights = np.linspace(-180,180,241)
        samples = np.linspace(start,stop,301)

        def frame():
            s, h = shift.get_value(), height.get_value()
            t = s+h/length
            v = intensity(t)
            derivative = analytic(t)[1]/(length*peak)
            alpha = np.interp(s, shifts, angles)
            d, a = model.diffraction(u-s), model.acceptance(u+h/length)
            xx, yy = mx+mw*fraction(s), ypos(h)
            group = m.VGroup(
                number(f"{alpha:.5f}",1.88,1.50,WHITE),
                number(f"{h:+04.0f}",5.90,1.50,CYAN),
                number(f"{v:.3f}",10.14,1.50,ORANGE),
                number(f"{derivative:+z.4f}",13.63,1.50,CYAN),
                poly(xangle(u),4.35-1.85*d*a,ORANGE,1,.84),
                poly(xangle(u),4.35-1.85*d,PURPLE,3.5),
                poly(xangle(u),4.35-1.85*a,GREEN,3.5),
                poly(xs(samples),base-1.64*intensity(samples+h/length),ORANGE,3),
                line(xs(s),5.99,xs(s),base,SOFT,1.5),
                m.Dot(xy(xs(s),base-1.64*v),radius=.073,color=ORANGE),
                poly(px+pw*intensity(s+heights/length),ypos(heights),ORANGE,3.5),
                line(xx,top,xx,base,WHITE,2),
                line(mx,yy,px+pw,yy,CYAN,2),
                m.Circle(radius=.079,color=WHITE,stroke_width=3).move_to(xy(xx,yy)),
                m.Dot(xy(px+pw*v,yy),radius=.065,color=ORANGE))
            # Tangent in normalized intensity vs projected height.
            delta = np.array([max(-21,-180-h), min(21,180-h)])
            group.add(poly(px+pw*(v+delta*derivative),ypos(h+delta),CYAN,4))
            return group

        phase = label("01    Scan the wavelength at one height. Watch the orange area grow and shrink.",
                      .51,1.0,24,WHITE,bold=True)
        moving = m.always_redraw(frame)
        self.add(phase,shift,height,moving)
        self.wait(1.5)
        self.play(shift.animate.set_value(stop),run_time=12,rate_func=m.linear)
        self.wait(.7)
        self.remove(phase)
        reset = label("Return to the middle setting. Now the diffraction profile stays fixed.",
                      .51,1.,24,WHITE,bold=True)
        self.add(reset)
        self.play(shift.animate.set_value(0.),run_time=2)
        self.wait(.7)
        self.remove(reset)
        phase = label("02    Scan height at fixed wavelength. The cyan tangent shows the local intensity gradient.",
                      .51,1.,23,WHITE,bold=True)
        self.add(phase)
        self.play(height.animate.set_value(-175.),run_time=11,rate_func=m.linear)
        self.wait(1.5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--preview", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.parent != ROOT/"results":
        parser.error("Choose a new directory directly under results/")
    files, angles, _, theta, length, _ = model.inputs(args.data)
    curve = model.response()
    np.testing.assert_allclose(analytic(model.U)[0],curve,atol=2e-14,rtol=0)
    t = np.linspace(-1.4,1.4,301)
    dh = .01
    finite = (analytic(t+dh/length)[0]-analytic(t-dh/length)[0])/(2*dh)
    deriv = analytic(t)[1]/length
    np.testing.assert_allclose(finite,deriv,atol=1e-10,rtol=0)
    out.mkdir()
    width, fps = (960, 3) if args.preview else (1920, 24)
    options = dict(frame_width=16, frame_height=9, pixel_width=width, pixel_height=width*9//16,
                   frame_rate=fps, background_color=BG, media_dir=str(out/"media"),
                   video_dir=str(out), output_file="TF57_overlap", progress_bar="none",
                   disable_caching=True, verbosity="WARNING", write_to_movie=True)
    with m.tempconfig(options):
        scene = Overlap()
        scene.parameters = angles, theta, length
        scene.render()
    files.extend([Path(__file__).resolve(),Path(model.__file__),ROOT/"src/dfxmproj2layer/scan.py",
                  out/"TF57_overlap.mp4"])
    report = dict(ccmth_deg=angles.tolist(),length_mm=length, theta_rad=theta,
                  sigma_mrad=model.PUPIL_SIGMA, components=model.COMPONENTS, fps=fps,
                  max_area_error=float(abs(analytic(model.U)[0]-curve).max()),
                  max_derivative_error=float(abs(finite-deriv).max()), peak=float(curve.max()),
                  python=platform.python_version(), packages={d.name:d.version for d in distributions()},
                  sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in files})
    with (out/"render.json").open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2)
    print(out, report["max_area_error"], report["max_derivative_error"])


if __name__ == "__main__":
    main()
