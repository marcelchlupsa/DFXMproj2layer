"""Print the dimensions and exposure of the cached TF57 redo 8.1 projection."""

import argparse
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "scan_directory",
        type=Path,
        help="Project-local directory containing scan08.h5 and scan08.npz",
    )
    args = parser.parse_args()
    inputs = [
        (args.scan_directory / name).resolve()
        for name in ("scan08.h5", "scan08.npz")
    ]
    if not all(path.is_relative_to(ROOT) and path.is_file() for path in inputs):
        parser.error("Expected scan08.h5 and scan08.npz inside the project")

    from dfxmproj2layer.scan import read_sparse_scan

    signal, motors, exposure = read_sparse_scan(*inputs)
    if motors.shape != (2, 41, 40) or signal.shape != (1640, 256**2):
        parser.error("Expected TF57 redo 8.1 with 41 by 40 settings and 256 by 256 detector bins")
    print("TF57 redo 8.1 | 41 phi by 40 mu settings | 256 by 256 detector bins")
    print(f"Median exposure {exposure:.9g} s | {signal.nnz:,} stored signal cells")


if __name__ == "__main__":
    main()
