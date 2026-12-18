"""Recompute the TF57 8.1 S05 secondary-peak criterion from saved assignments."""

import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dfxmproj2layer.secondary_support import s05_support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Project-local directory holding the preserved products")
    parser.add_argument("report", type=Path, help="New JSON file under the workspace results directory")
    args = parser.parse_args()
    inventory, cache, reference = [
        (args.data / path).resolve()
        for path in ("tf57_match/inventory.csv", "s05_raw/bin4.h5", "s05_hidden/projection_peaks.csv")
    ]
    report = args.report.resolve()
    if not all(p.is_relative_to(ROOT / "data") for p in (inventory, cache, reference)):
        parser.error("Use inputs under the workspace data directory")
    if not report.is_relative_to(ROOT / "results"):
        parser.error("Write the report under the workspace results directory")
    with inventory.open(newline="", encoding="utf-8") as stream:
        projection = next(csv.DictReader(stream))
    if projection["scan"] != "8.1":
        raise ValueError("Expected the TF57 redo 8.1 projection as the first inventory record")
    result = s05_support(cache, float(projection["exposure_s"]))
    secondary = result.eligible & ~result.brightest
    confirmed = secondary & result.supported

    with reference.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    expected = {
        int(row["projection_id"]): tuple(row[key] == "True" for key in ("eligible", "brightest", "supported"))
        for row in rows
    }
    actual = {
        int(peak): (bool(e), bool(b), bool(s))
        for peak, e, b, s in zip(result.peak_id, result.eligible, result.brightest, result.supported)
    }
    if actual != expected or len(actual) != len(rows) or len(actual) != len(result.peak_id):
        raise ValueError("Peak identities or saved eligibility, rank or support flags differ")
    summary = {
        "scan": projection["scan"],
        "ccmth_deg": float(projection["ccmth"]),
        "layer_indices": list(range(24, 37)),
        "projection_peaks": len(result.peak_id),
        "eligible_peaks": int(result.eligible.sum()),
        "eligible_secondaries": int(secondary.sum()),
        "supported_secondaries": int(confirmed.sum()),
        "supported_fraction": float(confirmed.sum() / secondary.sum()),
        "overlap_pairs": result.overlap_pairs,
        "peak_flags_match_reference": True,
    }
    with report.open("x", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
