"""Public NEIGHBOURING-section benchmark: the H&E of a serial section aligned to a Xenium DAPI image.

Data: 10x Genomics FFPE human breast cancer (Janesick et al. 2023), `download_public.py human_breast_cancer`:
  fixed   Xenium replicate 1 morphology (DAPI) image
  moving  Visium CytAssist H&E of a serial section (`serial_he_image.tif`); pixel size as stated in the file
  reference  a matrix 10x made with keypoints in Xenium Explorer between the two images (Xenium px -> Visium px, a
          homography), from the companion repository of the paper (MIT licence), stored in `REFERENCE` below.
The serial H&E is aligned as a neighbouring section (`serial=True`, `signal="auto"`, all Xenium stains) from nothing.

Scores (µm, Xenium frame):
  ref_median_um / ref_max_um  distance to the reference on a 9 x 9 grid over the central 80 % of the Xenium image.
      The reference is itself a hand fit between two different sections, so this is agreement, not error.
  Also written: the QC grade, the two signals tried, and a panel of three 1.5 mm regions (this fit vs the reference).

Output: results/public_serial_<name>.csv, docs/img/cases/public_serial_<name>_r*.jpg
Run:    python benchmarks/run_public_serial.py <data_dir> [--name human_breast_cancer]
"""
import argparse
import os
import time
import resource

import cv2
import numpy as np
import pandas as pd

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

# Xenium morphology full-resolution px -> Visium CytAssist full-resolution H&E px. Exported from Xenium Explorer by
# 10x Genomics; github.com/10XGenomics/janesick_nature_comms_2023_companion, companion_notebook.ipynb (MIT licence).
REFERENCE = np.array([[1.87594468e-02, -4.07641677e-01, 1.63476055e04],
                      [3.91300071e-01, 1.26819551e-02, 4.12499099e03],
                      [-8.39854141e-08, -9.91112632e-07, 1.03706895e00]])

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--name", default="human_breast_cancer")
ap.add_argument("--out", default="benchmarks/results")
ap.add_argument("--fig", default="docs/img/cases")
ap.add_argument("--moving-px-um", type=float, default=None, help="default: as stated in the file")
ap.add_argument("--moving", default="serial_he_image.tif", help="file name of the neighbouring-section H&E in <data_dir>")
ap.add_argument("--no-reference", action="store_true", help="data set without a reference alignment")
ap.add_argument("--title", default="Public 10x human breast cancer")
ap.add_argument("--panels-only", action="store_true", help="draw the panels from the saved fit, do not align again")
ap.add_argument("--centers-um", nargs="*", default=[],
                help="panel centres chosen by eye, 'x,y' in Xenium µm, one per region ('auto' keeps the automatic choice)")
a = ap.parse_args()
C.VERBOSE = True
os.makedirs(a.out, exist_ok=True)
os.makedirs(a.fig, exist_ok=True)

d = a.data
fixed, fpx = C.find_xenium_dapi(os.path.join(d, "xenium"))
extras = C.find_xenium_channels(os.path.join(d, "xenium"))
moving = os.path.join(d, a.moving)
mpx = a.moving_px_um or ha.PyramidImage(moving).pixel_size     # the file states 0.548 µm/px
M_ref = None if a.no_reference else np.linalg.inv(REFERENCE)     # Visium px -> Xenium px
img = ha.PyramidImage(fixed, fpx)
shape = (img.H, img.W)
img.close()
print(f"moving pixel size {mpx:.4f} um (file)" + ("" if M_ref is None else
      f"; reference scale {C.decompose(M_ref / M_ref[2, 2])['scale']:.4f} Xenium px per moving px -> "
      f"{fpx * C.decompose(M_ref / M_ref[2, 2])['scale']:.4f} um/px"), flush=True)

rows = []
best = None
if a.panels_only:
    best = {"M_mov2fix_px": np.array(C.read_json(os.path.join(a.out, f"public_serial_{a.name}_fit.json"))["M_moving_px_to_xenium_px"])}
for sig in (() if a.panels_only else ("auto", "dapi", "tissue")):
    t0 = time.time()
    res = ha.align_image(fixed, fpx, moving, moving_kind="rgb", moving_px_um=mpx, serial=True, signal=sig,
                         fixed_extra_paths=extras, tag=f"serial:{sig}")
    q = res["qc"]
    e = K.grid_error_um(res["M_mov2fix_px"], M_ref, shape, fpx) if M_ref is not None else {"median_um": np.nan, "max_um": np.nan}
    rows.append({"what": "whole section, neighbouring-section H&E", "signal_asked": sig, "signal": q["signal"],
                 "time_s": round(time.time() - t0, 1),
                 "peak_ram_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9, 1),
                 "status": q["status"], "reasons": q["reasons"], "ref_median_um": e["median_um"], "ref_max_um": e["max_um"],
                 **{k: q.get(k) for k in ("keypoint_rmse_um", "n_keypoint_inliers", "n_keypoints", "keypoint_inlier_fraction",
                                         "tile_residual_p90_um", "tissue_overlap", "signal_overlap_iou", "anisotropy",
                                         "rotation_deg", "reflection", "scale", "signal_candidates", "signal_disagreement_um")},
                 "moving_um_per_px": mpx})
    print({k: rows[-1][k] for k in ("signal_asked", "signal", "time_s", "status", "reasons", "ref_median_um", "ref_max_um")}, flush=True)
    if sig == "auto":
        best = res
if not a.panels_only:
  pd.DataFrame(rows).to_csv(os.path.join(a.out, f"public_serial_{a.name}.csv"), index=False)
  C.write_json({"M_moving_px_to_xenium_px": best["M_mov2fix_px"], "signal": best["qc"]["signal"], "status": best["qc"]["status"],
              "moving_file": os.path.basename(moving), "moving_um_per_px": mpx, "histology_align": ha.__version__},
             os.path.join(a.out, f"public_serial_{a.name}_fit.json"), indent=1)

# panels: three 1.5 mm regions of the Xenium image; the serial H&E placed by the reference (exact homography) and by this fit
dapi_all = K._read_full(fixed)
_mi = ha.PyramidImage(moving)
mov_page = _mi.levels[0].pages[0] if hasattr(_mi.levels[0], "pages") else _mi.tf.pages[0]
tm = C.tissue_mask(cv2.resize(C._norm01(dapi_all), None, fx=fpx / 8, fy=fpx / 8, interpolation=cv2.INTER_AREA), 8.0)
ys, xs = np.nonzero(tm)
half = int(750 / fpx)
for i, (fy, fx) in enumerate(((0.3, 0.3), (0.5, 0.6), (0.7, 0.45)), 1):
    cy, cx = np.quantile(ys, fy) * 8 / fpx, np.quantile(xs, fx) * 8 / fpx
    if len(a.centers_um) >= i and a.centers_um[i - 1] != "auto":              # a region with clear structures, chosen by eye
        cx, cy = (float(v) / fpx for v in a.centers_um[i - 1].split(","))
    x0, y0 = int(cx) - half, int(cy) - half
    T0 = C.T(-x0, -y0)
    dapi = dapi_all[max(y0, 0):y0 + 2 * half, max(x0, 0):x0 + 2 * half]
    def wp(M):
        """The part of the moving image under this region, then one warp (OpenCV cannot warp images above 32767 px)."""
        Mn = np.asarray(M, float) / M[2, 2]
        c = C.apply(np.linalg.inv(T0 @ Mn), np.array([[0, 0], [dapi.shape[1], 0], [0, dapi.shape[0]], [dapi.shape[1], dapi.shape[0]]]))
        mx0, my0 = np.maximum(np.floor(c.min(0)).astype(int) - 8, 0)
        mx1, my1 = np.ceil(c.max(0)).astype(int) + 8
        part = K.read_region(mov_page, my0, my1, mx0, mx1)
        return cv2.warpPerspective(part, T0 @ Mn @ C.T(mx0, my0), (dapi.shape[1], dapi.shape[0]), flags=cv2.INTER_LINEAR,
                                   borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255))
    top = wp(M_ref) if M_ref is not None else wp(best["M_mov2fix_px"])
    ha.side_by_side([{"title": "Xenium DAPI", "before": K._stretch(dapi), "after": K._stretch(dapi)},
                     {"title": "H&E of a neighbouring section", "before": top, "after": wp(best["M_mov2fix_px"])}],
                    os.path.join(a.fig, f"public_serial_{a.name}_r{i}.jpg"), px_um=fpx,
                    title=f"{a.title}: H&E of a neighbouring section, region {i}, 1.5 mm",
                    row_labels=[("Reference: 10x hand alignment" if M_ref is not None else "This package, from nothing") + " (bar 250 µm)",
                                "This package, from nothing (bar 250 µm)", "This package: centre 300 µm (bar 50 µm)"])
print("done")
