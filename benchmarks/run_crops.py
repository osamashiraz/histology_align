"""Align every test crop from scratch, score it, and draw the before / after panels.

For each <cases>/<name>/ (a crop folder written by histology_align.crops.crop_case; the folder name is the case name):
  * post-Xenium H&E  -> align_image(signal="dapi", serial=False)
  * serial-section IF -> align_image(signal="auto", serial=True, DAPI channel)   (if the case has one)
No prior is given: the rotation / mirror search starts from nothing, as on a new image.
Scores (all in µm, Xenium frame):
  ref_median_um / ref_max_um   distance to the reference transform on a 9 x 9 grid (crops.grid_error_um).
                               H&E reference = hand-placed Xenium Explorer keypoints of the whole section;
                               serial IF reference = the tool's own whole-section fit (agreement, not accuracy).
  local_median_um / local_p90_um   shift left between Xenium DAPI and the registered haematoxylin image in 100 µm tiles
                               (crops.local_residuals; same-section H&E only).
  time_s                       wall time of align_image (reading + all steps), one process.
Output: <out>/crop_results.csv, <out>/local_residuals.csv, <fig>/<case>_<region>.jpg

Run:  python benchmarks/run_crops.py <cases_dir> --out benchmarks/results --fig docs/img/cases
"""
import argparse
import glob
import json
import os
import time

import cv2
import numpy as np
import pandas as pd

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

ap = argparse.ArgumentParser()
ap.add_argument("cases")
ap.add_argument("--out", default="benchmarks/results")
ap.add_argument("--fig", default="docs/img/cases")
ap.add_argument("--only", nargs="*", default=None)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
os.makedirs(a.fig, exist_ok=True)
C.VERBOSE = False
IF_COLORS = {"DAPI": (0.25, 0.35, 1.0), "FITC": (0, 1, 0), "R-B": (1, 0, 0)}   # display only: DAPI, VIM, CK19
IF_HIDE = set()                                     # channel names not to draw
rows, resid = [], []


def naive(moving, mpx, fpx, shape_hw):
    """'Before' placement for the overlay: pixel sizes matched and centres put together, no rotation / mirror."""
    s = mpx / fpx
    M = C.T(shape_hw[1] / 2, shape_hw[0] / 2) @ C.S(s) @ C.T(-moving.shape[1] / 2, -moving.shape[0] / 2)
    return cv2.warpAffine(moving, M[:2], (shape_hw[1], shape_hw[0]), flags=cv2.INTER_LINEAR)


def landscape_ncc(fixed, extras, fpx, mp, M, um=4.0):
    """Correlation of the tissue landscape (all channels, smoothed at 8 µm) between Xenium and the registered serial
    IF. A coarse similarity of tissue architecture; higher = better overlap. Not an error in µm."""
    f0, _, ffac = ha.PyramidImage(fixed, fpx, kind="fluor").read(um)
    stack = [C._norm01(f0)] + [C._norm01(cv2.resize(ha.PyramidImage(e, fpx, kind="fluor").read(um)[0], (f0.shape[1], f0.shape[0])))
                               for e in extras if e != fixed]
    fl = C.landscape_signal(np.mean(stack, axis=0), "fluor", um)
    m0, _, mfac = ha.PyramidImage(mp, kind="fluor", channel="all").read(um)
    ml = C.warp(C.landscape_signal(m0, "fluor", um), np.linalg.inv(ffac) @ M @ mfac, fl.shape)
    return float(C.ncc(fl, ml, ml > 0))


def corner_landmarks(M_ref, shape_hw):
    """Five point pairs (corners + centre) that encode a known transform, as a starting point for align_image."""
    H, W = shape_hw
    f = np.array([[0.1 * W, 0.1 * H], [0.9 * W, 0.1 * H], [0.1 * W, 0.9 * H], [0.9 * W, 0.9 * H], [0.5 * W, 0.5 * H]])
    m = C.apply(np.linalg.inv(M_ref), f)
    return pd.DataFrame({"fixed_x": f[:, 0], "fixed_y": f[:, 1], "moving_x": m[:, 0], "moving_y": m[:, 1]})


def overlay(dapi, nuc):
    d = K._stretch(dapi, 1, 99.0)
    return np.dstack([d, K._stretch(nuc), d])     # DAPI magenta, moving nuclei green


for d in sorted(glob.glob(os.path.join(a.cases, "*", "reference.json"))):
    case_dir = os.path.dirname(d)
    name = os.path.basename(case_dir)
    if a.only and name not in a.only:
        continue
    ref = json.load(open(d))
    xen = os.path.join(case_dir, "xenium")
    fixed, fpx = C.find_xenium_dapi(xen)
    extras = C.find_xenium_channels(xen)
    Hf, Wf = ref["fixed_shape_px"]
    dapi = K._read_full(fixed)
    cols = [{"title": "Xenium DAPI", "before": K._stretch(dapi), "after": K._stretch(dapi), "before_um_per_px": fpx}]
    ov_before = ov_after = None
    for img, kw in (("he", dict(serial=False, signal="dapi")),
                    ("serial_if", dict(serial=True, signal="auto", moving_channel="DAPI"))):
        if img not in ref["moving"]:
            continue
        mp = os.path.join(case_dir, f"{img}.ome.tif")
        M_ref = np.array(ref["moving"][img]["M_reference_moving_px_to_xenium_px"])
        t0 = time.time()
        res = ha.align_image(fixed, fpx, mp, fixed_extra_paths=extras, tag=f"{name}:{img}", **kw)
        dt = time.time() - t0
        M, q = res["M_mov2fix_px"], res["qc"]
        e = K.grid_error_um(M, M_ref, (Hf, Wf), fpx)
        rec = {"case": name, "region": ref["region"], "tissue": ref["tissue"],
               "image": img, "size_um": ref["size_um"], "time_s": round(dt, 1), "status": q["status"],
               "reasons": q["reasons"], "signal": q["signal"], "ref_median_um": e["median_um"], "ref_max_um": e["max_um"],
               "keypoint_rmse_um": q["keypoint_rmse_um"], "n_keypoint_inliers": q["n_keypoint_inliers"],
               **{k: q.get(k) for k in ("tissue_overlap", "signal_overlap_iou", "n_keypoints", "keypoint_inlier_fraction", "tile_residual_p90_um", "tile_residual_max_um", "anisotropy")},
               "rotation_deg": q["rotation_deg"], "reflection": q["reflection"], "scale": q["scale"],
               "reference": ref["moving"][img]["reference_source"]}
        if img == "he":
            raw = K._read_full(mp)
            reg = K.warp_to_fixed(mp, M, (Hf, Wf))
            f05 = cv2.resize(C.nuclear_signal(dapi, "fluor"), None, fx=fpx / 0.5, fy=fpx / 0.5, interpolation=cv2.INTER_AREA)
            for label, Mx in (("aligned", M), ("reference", M_ref)):
                nuc = C.nuclear_signal(K.warp_to_fixed(mp, Mx, (Hf, Wf)), "rgb")
                lr = K.local_residuals(f05, cv2.resize(nuc, (f05.shape[1], f05.shape[0]), interpolation=cv2.INTER_AREA), 0.5)
                lr.insert(0, "transform", label)
                lr.insert(0, "case", name)
                resid.append(lr)
                pre = "local" if label == "aligned" else "local_ref"
                rec.update({f"{pre}_median_um": float(lr.shift_um.median()) if len(lr) else np.nan,
                            f"{pre}_p90_um": float(lr.shift_um.quantile(0.9)) if len(lr) else np.nan,
                            f"{pre}_n_tiles": len(lr)})
            cols.append({"title": "Post-Xenium H&E (same section)", "before": raw, "after": reg,
                         "before_um_per_px": ref["moving"][img]["pixel_size_um"]})
            ov_before = overlay(dapi, C.nuclear_signal(naive(raw, ref["moving"][img]["pixel_size_um"], fpx, (Hf, Wf)), "rgb"))
            ov_after = overlay(dapi, C.nuclear_signal(reg, "rgb"))
        else:
            # a 1.5 mm crop of a NEIGHBOURING section has no tissue outline and different cells, so the search from
            # nothing is not reliable; the intended use is the whole-section fit. Shown in the panel: whole-section fit.
            names = K._channel_names(mp)
            show = [i for i, n in enumerate(names) if n not in IF_HIDE]
            raw = [K._read_full(mp, i) for i in show]
            reg = [K.warp_to_fixed(mp, M_ref, (Hf, Wf), channel=i) for i in show]
            colr = [IF_COLORS.get(names[i], (1, 1, 1)) for i in show]
            cols.append({"title": "Serial-section IF; after = whole-section fit\n(DAPI blue, VIM green, CK19 red; display stretch)",
                         "before": K.composite(raw, colr), "after": K.composite(reg, colr),
                         "before_um_per_px": ref["moving"][img]["pixel_size_um"]})
            rec["mode"] = "crop, from nothing"
            rec["landscape_ncc"] = landscape_ncc(fixed, extras, fpx, mp, M)
            rows.append({**{k: rec[k] for k in ("case", "region", "tissue", "image", "size_um", "reference")},
                         "mode": "whole-section fit (reference)", "landscape_ncc": landscape_ncc(fixed, extras, fpx, mp, M_ref)})
            t0 = time.time()
            r2 = ha.align_image(fixed, fpx, mp, fixed_extra_paths=extras, tag=f"{name}:{img}:init",
                                init_landmarks=corner_landmarks(M_ref, (Hf, Wf)), refine=True, **kw)
            e2 = K.grid_error_um(r2["M_mov2fix_px"], M_ref, (Hf, Wf), fpx)
            rows.append({**{k: rec[k] for k in ("case", "region", "tissue", "image", "size_um", "reference")},
                         "mode": "crop, started from the whole-section fit", "time_s": round(time.time() - t0, 1),
                         "status": r2["qc"]["status"], "reasons": r2["qc"]["reasons"], "signal": r2["qc"]["signal"],
                         "ref_median_um": e2["median_um"], "ref_max_um": e2["max_um"],
                         "refinement_reverted": r2["qc"]["refinement_reverted"],
                         **{k: r2["qc"].get(k) for k in ("tissue_overlap", "signal_overlap_iou", "n_keypoints", "keypoint_inlier_fraction", "tile_residual_p90_um", "tile_residual_max_um", "anisotropy")},
                         "landscape_ncc": landscape_ncc(fixed, extras, fpx, mp, r2["M_mov2fix_px"])})
        rec.setdefault("mode", "crop, from nothing")
        rows.append(rec)
        print(name, img, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in rec.items()
                          if k in ("time_s", "status", "ref_median_um", "ref_max_um", "local_median_um", "local_p90_um", "signal", "reasons")}, flush=True)
    if ov_before is not None:
        cols.append({"title": "Xenium DAPI (magenta) + H&E nuclei (green)\nbefore: rescaled and centred only",
                     "before": ov_before, "after": ov_after, "before_um_per_px": fpx})
    K.side_by_side(cols, os.path.join(a.fig, f"{name}.jpg"), px_um=fpx,
                   title=f"{name} — {ref['tissue']} region, {ref['size_um'] / 1000:g} mm crop")
res = pd.DataFrame(rows)
if a.only and os.path.exists(os.path.join(a.out, "crop_results.csv")):
    old = pd.read_csv(os.path.join(a.out, "crop_results.csv"))
    res = pd.concat([old[~old.case.isin(a.only)], res])
res.to_csv(os.path.join(a.out, "crop_results.csv"), index=False)
if resid and not a.only:
    pd.concat(resid).to_csv(os.path.join(a.out, "local_residuals.csv"), index=False)
