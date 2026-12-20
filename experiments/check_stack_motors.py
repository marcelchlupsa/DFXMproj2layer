"""Test a possible relationship between the two positioner triplets without calibrating axes."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from stack_displacement import RUN, read, save, digest


def check(out):
    if out.parent!=RUN.parent or digest(out/"motors.csv")!=read(out/"scores.json")["files"]["motors.csv"]:
        raise ValueError("Unexpected input")
    with (out/"motors.csv").open() as fp:
        scans = list(csv.DictReader(fp))
    def motor(key):
        return np.array([float(s[key]) for s in scans])
    sam = 1000*np.column_stack([motor("samx"),motor("samz")])
    u = 1000*np.column_stack([motor("ux"),motor("uz")])
    dz = np.diff(sam[[0,47]],axis=0)[0]
    result = dict(script=digest(Path(__file__)),input=digest(out/"motors.csv"),
                  excursion=dz,length=np.linalg.norm(dz),inclination_deg=np.degrees(np.arctan2(*dz)),
                  r2=np.corrcoef(sam[:-1].T)[0,1]**2)
    for angle in (0,3.5,-3.5):
        a = np.deg2rad(angle)
        matrix = np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
        err = sam-u@matrix
        err -= err[:48].mean(0)
        result[str(angle)] = dict(matrix=matrix,residuals_um=err,layer_ranges=np.ptp(err[:48],axis=0),
                tf57_error=err[48],predicted_excursion=(u[47]-u[0])@matrix)
    save(out/"motor_frame.json",result)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    check(parser.parse_args().run.resolve(strict=True))
