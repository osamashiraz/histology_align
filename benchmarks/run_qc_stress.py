"""Negative control for the QC grade, on public data: which grade does a KNOWN wrong transform get?

The alignment 10x published with each public section is taken as "right"; it is then moved on purpose (a shift of
5, 20, 50, 100, 300 or 1000 µm, or a turn of 1, 3 or 10 degrees about the image centre) and graded by the package
exactly as its own fits are: align_image(init_matrix=<moved matrix>, refine=False) keeps the given transform and runs
the full QC on it (tile keypoints under that transform, tissue and signal overlap, scale, ...).

  * whole sections: the public H&E sections
  * crops: the public 1.5 mm crops written by run_public.py

Output: results/qc_stress.csv (one row per image x perturbation).
Run:   python benchmarks/run_qc_stress.py <brain_dir> <pancreas_dir> <pancreatic_cancer_dir> <breast_cancer_dir> [--crops-only]
       (data set folders as for run_public.py; the crops are the ones run_public.py wrote)
"""
import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

ap = argparse.ArgumentParser()
ap.add_argument("data", nargs="+", help="data set folders, in the order of --names")
ap.add_argument("--names", nargs="+", default=["mouse_brain", "human_pancreas", "human_pancreatic_cancer", "human_breast_cancer"])
ap.add_argument("--out", default="benchmarks/results")
ap.add_argument("--crops-only", action="store_true")
a = ap.parse_args()
C.VERBOSE = False
NAMES = a.names[:len(a.data)]
PERTURB = [("none", 0.0, 0.0)] + [(f"shift {d:g} um", d, 0.0) for d in (5, 20, 50, 100, 300, 1000)] + \
          [(f"turn {r:g} deg", 0.0, r) for r in (1, 3, 10)]


def moved(M, shift_um, turn_deg, shape_hw, fpx):
    """M followed by a shift along x and a turn about the image centre, both in the fixed (Xenium) frame."""
    cy, cx = shape_hw[0] / 2, shape_hw[1] / 2
    return C.T(shift_um / fpx, 0) @ C.T(cx, cy) @ C.R(turn_deg) @ C.T(-cx, -cy) @ M


def grade(fixed, fpx, moving, M, shape_hw, mpx):
    rows = []
    for label, sh, tu in PERTURB:
        Mp = moved(M, sh, tu, shape_hw, fpx)
        t0 = time.time()
        r = ha.align_image(fixed, fpx, moving, signal="dapi", init_matrix=Mp, refine=False, moving_px_um=mpx)
        q = r["qc"]
        e = K.grid_error_um(Mp, M, shape_hw, fpx)
        rows.append({"perturbation": label, "true_error_median_um": e["median_um"], "status": q["status"],
                     "reasons": q["reasons"], "n_keypoints": q.get("n_keypoints"),
                     "keypoint_inlier_fraction": q.get("keypoint_inlier_fraction"),
                     "tile_residual_p90_um": q.get("tile_residual_p90_um"), "tissue_overlap": q.get("tissue_overlap"),
                     "signal_overlap_iou": q.get("signal_overlap_iou"), "time_s": round(time.time() - t0, 1)})
        print(label, rows[-1]["status"], rows[-1]["reasons"], flush=True)
    return rows


out = []
for name, d in zip(NAMES, a.data):
    pub = K.public_dataset_paths(d)
    # crops written by run_public.py: reference.json holds the published alignment in crop coordinates
    for cdir in sorted(glob.glob(os.path.join(pub["crops"], f"public_{name}_r*"))):
        ref = C.read_json(os.path.join(cdir, "reference.json"))
        fixed, fpx = C.find_xenium_dapi(os.path.join(cdir, "xenium"))
        M = np.array(ref["moving"]["he"]["M_reference_moving_px_to_xenium_px"])
        for r in grade(fixed, fpx, os.path.join(cdir, "he.ome.tif"), M, tuple(ref["fixed_shape_px"]),
                       ref["moving"]["he"]["pixel_size_um"]):
            out.append({"data": name, "image": os.path.basename(cdir), "scope": "1.5 mm crop", **r})
    if a.crops_only:
        continue
    fixed, fpx = C.find_xenium_dapi(pub["xenium"])
    img = ha.PyramidImage(fixed, fpx)
    shape = (img.H, img.W)
    img.close()
    mpx = ha.PyramidImage(pub["he"]).pixel_size
    M10 = np.loadtxt(pub["he_matrix"], delimiter=",")
    want = mpx / fpx                      # the direction whose scale is the pixel-size ratio maps H&E px -> Xenium px
    M = M10 if abs(C.decompose(M10)["scale"] - want) < abs(C.decompose(np.linalg.inv(M10))["scale"] - want) else np.linalg.inv(M10)
    for r in grade(fixed, fpx, pub["he"], M, shape, mpx):
        out.append({"data": name, "image": "whole section", "scope": "whole section", **r})
    pd.DataFrame(out).to_csv(os.path.join(a.out, "qc_stress.csv"), index=False)
pd.DataFrame(out).to_csv(os.path.join(a.out, "qc_stress.csv"), index=False)
print("done")
