"""Manim demonstration of a strain-free projected cube. No acquisition inputs."""
import argparse
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import distributions
import json
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"experiments"))
sys.path.insert(0, str(ROOT/"src"))
from animate_tf57_overlap import (BG, CYAN, GREEN, ORANGE, PURPLE, RULE, SOFT, WHITE,
                                  label, line, poly, xy)
from dfxmproj2layer.cube import Cube
import manim as m
import numpy as np
from matplotlib import colormaps

CUBE = Cube()
LOW, HIGH = 5.95084, 5.98284
FIXED = 5.97004
HEIGHT = 90.
LUT = colormaps["inferno"]


def colored(values):
    return LUT(np.clip(values, 0., 1.), bytes=True)


class CubeScan(m.Scene):
    def construct(self):
        c = CUBE
        alpha, h = m.ValueTracker(LOW), m.ValueTracker(HEIGHT)
        self.add(label("SYNTHETIC DFXM     /     PERFECT CUBE", .46,.34,18,CYAN,bold=True),
                 label("300 µm cube    •    Uniform box beam    •    Zero strain    •    One crystal orientation",
                       15.54,.34,17,SOFT,"right"),line(.46,.65,15.54,.65))
        self.add(label("ccmth (°)",.46,1.55,17,SOFT),
                 label("Height (µm)",3.7,1.55,17,SOFT),
                 label("Local intensity",7.12,1.55,17,SOFT),
                 label("Total transmitted",11.55,1.55,17,SOFT))
        self.add(line(.46,1.91,15.54,1.91), line(6.49,2.18,6.49,7.87),
                 label("01   Overlap in height",.46,2.29,21,WHITE,bold=True),
                 label("02   Height vs ccmth",7.15,2.29,21,WHITE,bold=True),
                 label("03   Area detector",11.71,2.29,21,WHITE,bold=True))
        self.add(label("Cube",.49,2.70,17,PURPLE,bold=True),
                 label("Gaussian acceptance",1.50,2.70,17,GREEN,bold=True),
                 label("Product",4.48,2.70,17,ORANGE,bold=True))
        self.add(label("Object height increases upward",7.15,2.70,16,SOFT),
                 label("One inversion through the lens",11.71,2.70,16,SOFT))
        self.add(label("Box ∗ Gaussian",.49,5.50,18,WHITE,bold=True),
                 label("Selected height",3.77,5.50,17,CYAN,bold=True))
        # All positions below are in a 16 × 9 coordinate system, origin upper left.
        xl, xr = .91, 6.05
        top, bottom = 3.06, 4.40
        low_top, low_base = 5.87, 7.26
        mx, dx, screen, size = 7.15, 11.71, 3.12, 3.81
        def hx(z):
            return xl+(z+360)*(xr-xl)/720
        def frac(a):
            return (a-LOW)/(HIGH-LOW)
        def sx(a):
            return xl+frac(a)*(xr-xl)
        def row(z):
            return screen+size*(.5-z/400)
        for y0,y1 in [(top,bottom), (low_top,low_base)]:
            for v in [0,.5,1]:
                y = y1-v*(y1-y0)
                self.add(line(xl,y,xr,y),label(f"{v:g}",xl-.10,y,14,SOFT,"right"))
            self.add(line(xl,y0,xl,y1))
        for z in [-300,-150,0,150,300]:
            self.add(label(str(z).replace("-","−"),hx(z),4.61,14,SOFT,"center"))
        self.add(label("Projected height  (µm)",3.48,4.94,16,SOFT,"center"))
        for a,align in [(LOW,"left"),(c.reference_deg,"center"),(HIGH,"right")]:
            self.add(label(f"{a:.5f}°",sx(a),7.50,14,SOFT,align),
                     label(f"{a:.5f}°",mx+size*frac(a),7.15,14,SOFT,align))
        self.add(label("ccmth",3.48,7.78,15,SOFT,"center"),
                 label("ccmth",mx+size/2,7.46,15,SOFT,"center"))
        angles = np.linspace(LOW,HIGH,601)
        heights = np.linspace(-360,360,721)
        inside = np.linspace(-c.side_um/2,c.side_um/2,301)
        totals = c.total(angles)
        self.add(poly(sx(angles),low_base-(low_base-low_top)*totals,WHITE,3))
        self.add(poly(hx(np.array([-360,-150,-150,150,150,360])),
                      np.array([bottom,bottom,top,top,bottom,bottom]), PURPLE,4))

        def plane(pixels,x):
            obj = m.ImageMobject(pixels)
            obj.stretch_to_fit_width(size).stretch_to_fit_height(size)
            obj.move_to(xy(x+size/2,screen+size/2))
            self.add(obj)
            return obj
        coords = np.arange(-199.5,200.,1.)
        plane(colored(c.local(-coords[:,None],angles[None,:])),mx)
        detector = plane(colored(c.detector(coords,LOW)),dx)
        def change_image(obj):
            obj.pixel_array[:] = colored(c.detector(coords,alpha.get_value()))
        detector.add_updater(change_image)
        # The projected square remains fixed, including when the pupil misses the cube.
        self.add(m.Square(side_length=size*.75,stroke_width=1.25,color=SOFT)
                 .move_to(xy(dx+size/2,screen+size/2)))
        for z in [-150,0,150]:
            sign = f"{z:+d}" if z else "0"
            self.add(label(sign.replace("-","−"),mx-.08,row(z),14,SOFT,"right"),
                     label(sign.replace("-","−"),dx-.08,row(-z),14,SOFT,"right"))
        for x in (mx, dx):
            self.add(label("µm",x-.08,screen+.09,13,SOFT,"right"))
        self.add(label("Object height mapped onto detector rows",dx+size/2,7.22,14,SOFT,"center"))
        scale = m.ImageMobject(colored(np.linspace(0,1,256)[None,:]))
        scale.stretch_to_fit_height(.10).stretch_to_fit_width(2.68)
        self.add(scale.move_to(xy(dx+size/2,7.63)),
                 label("0",dx+.39,7.63,15,SOFT,"center"),label("1",dx+size-.39,7.63,15,SOFT,"center"))
        self.add(line(.46,8.06,15.54,8.06),
                 label("Orange area ÷ cube height gives total transmission. The cyan point gives local intensity.",
                       .46,8.34,17,WHITE),
                 label("Rocked through Bragg at each wavelength. Thin-lens model with vertical acceptance only.",
                       .46,8.72,16,SOFT),
                 label(f"σ = {c.sigma_mrad:.3f} mrad   •   {c.sigma_um:.1f} µm",15.54,8.34,17,GREEN,"right"),
                 label(f"L = {c.distance_mm:.2f} mm   •   2θ = {c.two_theta_deg:.5f}°",15.54,8.72,16,SOFT,"right"))

        glyphs = {ch:label(ch,0,0,20,WHITE,"center",True) for ch in "0123456789.+−%"}
        def number(value,x,color):
            return m.VGroup(*(glyphs[ch].copy().set_color(color).move_to(
                xy(x+.166*k,1.55+(.08 if ch=="." else 0)))
                for k,ch in enumerate(value.replace("-","−"))))

        def moving():
            a, z = alpha.get_value(), h.get_value()
            val, total = c.local(z,a), c.total(a)
            ry, dy = row(z), row(-z)
            xx = mx+size*frac(a)
            # Explicit closure at zero keeps the filled area correct at the hard edges.
            fill_x = hx(np.r_[inside[0],inside,inside[-1],inside[0]])
            fill_y = bottom-(bottom-top)*np.r_[0,c.acceptance(inside,a),0,0]
            profile = c.local(z,angles)
            elements = m.VGroup(
                number(f"{a:.5f}",1.85,WHITE),number(f"{z:+z.0f}",5.36,CYAN),
                number(f"{val:.3f}",9.26,CYAN),number(f"{100*total:.1f}%",14.04,WHITE),
                poly(fill_x,fill_y,ORANGE,1,.85),
                poly(hx(heights),bottom-(bottom-top)*c.acceptance(heights,a),GREEN,3.4),
                line(hx(z),top-.08,hx(z),bottom,CYAN,2),
                m.Dot(xy(hx(z),bottom-(bottom-top)*val),radius=.06,color=CYAN),
                poly(sx(angles),low_base-(low_base-low_top)*profile,CYAN,2.8),
                line(sx(a),low_top,sx(a),low_base,SOFT,1.4),
                m.Dot(xy(sx(a),low_base-(low_base-low_top)*total),radius=.065,color=WHITE),
                m.Dot(xy(sx(a),low_base-(low_base-low_top)*val),radius=.055,color=CYAN),
                line(xx,screen,xx,screen+size,WHITE,2.2),
                line(mx,ry,mx+size,ry,CYAN,2.5),
                m.Circle(radius=.08,color=WHITE,stroke_width=3).move_to(xy(xx,ry)),
                line(dx,dy,dx+size,dy,CYAN,2.6))
            for x, y in [(dx,dy),(dx+size,dy),(mx,ry),(mx+size,ry)]:
                elements.add(m.Dot(xy(x,y),radius=.042,color=CYAN))
            return elements
        dynamic = m.always_redraw(moving)
        self.add(alpha,h,dynamic)
        first = label("A    Scan ccmth at +90 µm. The bright band moves down the cube and up the detector.",
                      .46,1.05,23,WHITE,bold=True)
        self.add(first)
        self.wait(1.5)
        self.play(alpha.animate.set_value(HIGH),run_time=13,rate_func=m.linear)
        self.wait(1)
        self.remove(first)
        transition = label("Return to 5.97004°. Hold the image still and select a row above the cube.",
                           .46,1.05,23,WHITE,bold=True)
        self.add(transition)
        self.play(alpha.animate.set_value(FIXED),h.animate.set_value(190),run_time=2.5)
        self.wait(.75)
        self.remove(transition)
        second = label("B    Scan height at fixed ccmth. The cyan lines track the same slice before and after inversion.",
                       .46,1.05,22,WHITE,bold=True)
        self.add(second)
        self.play(h.animate.set_value(-190),run_time=12,rate_func=m.linear)
        self.wait(1.5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--preview",action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.parent != ROOT/"results":
        parser.error("Choose a new directory directly under results/")
    out.mkdir()
    width, fps = (960,4) if args.preview else (1920,24)
    options = dict(frame_width=16,frame_height=9,pixel_width=width,pixel_height=width*9//16,
                   frame_rate=fps,background_color=BG,media_dir=str(out/"media"),
                   video_dir=str(out),output_file="cube_scan",progress_bar="none",
                   disable_caching=True,verbosity="WARNING",write_to_movie=True)
    with m.tempconfig(options):
        CubeScan().render()
    files = [Path(__file__).resolve(), ROOT/"src/dfxmproj2layer/cube.py",
             ROOT/"experiments/animate_tf57_overlap.py", ROOT/"experiments/render_tf57_overlap.py",
             out/"cube_scan.mp4"]
    report = dict(model=asdict(CUBE),height_um=HEIGHT,fixed_ccmth_deg=FIXED,scan_deg=[LOW,HIGH],
                  height_range_um=[190,-190],fps=fps,python=platform.python_version(),
                  packages={d.name:d.version for d in distributions()},
                  sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in files})
    with (out/"render.json").open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2)


if __name__ == "__main__":
    main()
