"""Public test: 10x Genomics Xenium Prime 5K fresh-frozen mouse brain, post-Xenium H&E (CC BY 4.0).
Anyone can rerun this:  python examples/data/download_public.py mouse_brain   then
                        python benchmarks/run_public.py examples/data/mouse_brain --out benchmarks/results

Reference = the alignment matrix 10x Genomics published with the H&E (he_imagealignment.csv). It was not made with this
package. Its direction is not stated in the file; the direction whose scale equals the pixel-size ratio (H&E µm/px divided
by Xenium µm/px) is taken, and the choice is printed.
Steps: (1) align the whole H&E from nothing; time, peak memory, QC; distance to the 10x matrix on a 9 x 9 grid.
       (2) cut three 1.5 mm regions (fixed positions on the tissue) from the images as downloaded; align each crop from
           nothing; residual nuclear shift inside each region for the crop fit, the whole-section fit and the 10x matrix.
       (3) before / after panels.
Other data sets of examples/data/download_public.py: add --name human_pancreas --title "..." --tissue "...".
Output: <out>/public_<name>.csv, <fig>/public_<name>_r*.jpg, and the crops in <data>/crops/.
"""
import argparse
import json
import os
import resource
import sys
import time

import cv2
import numpy as np
import pandas as pd

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--out", default="benchmarks/results")
ap.add_argument("--fig", default="docs/img/cases")
ap.add_argument("--name", default="mouse_brain", help="data set name used in file names: public_<name>.csv, public_<name>_r1.jpg")
ap.add_argument("--title", default="Public 10x mouse brain (fresh frozen)")
ap.add_argument("--tissue", default="mouse brain")
ap.add_argument("--centers-um", nargs="*", default=[],
                help="region centres chosen by eye, 'x,y' in Xenium µm, one per region ('auto' keeps the automatic choice)")
a = ap.parse_args()
C.VERBOSE = False
os.makedirs(a.out, exist_ok=True)
PUB = K.public_dataset_paths(a.data)                # works for the download_public.py layout and for an archive layout
xen, he = PUB["xenium"], PUB["he"]
fixed, fpx = C.find_xenium_dapi(xen)
extras = C.find_xenium_channels(xen)

t0 = time.time()
res = ha.align_image(fixed, fpx, he, signal="dapi", tag="public")
t_align = time.time() - t0
ram = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1e9 if sys.platform == "darwin" else 1e6)
M, q = res["M_mov2fix_px"], res["qc"]
H, W = res["fixed_shape_px"]
mpx = res["moving_px_um"]
M10 = np.loadtxt(PUB["he_matrix"], delimiter=",")
want = mpx / fpx
direct = abs(C.decompose(M10)["scale"] - want) < abs(C.decompose(np.linalg.inv(M10))["scale"] - want)
M_ref = M10 if direct else np.linalg.inv(M10)
print(f"10x matrix read as {'moving -> Xenium' if direct else 'Xenium -> moving (inverted)'}; "
      f"scale {C.decompose(M_ref)['scale']:.4f}, pixel-size ratio {want:.4f}")
e = K.grid_error_um(M, M_ref, (H, W), fpx)
rows = [{"what": "whole section", "region": "", "time_s": round(t_align, 1), "peak_ram_gb": round(ram, 1), "status": q["status"],
         "reasons": q["reasons"], "ref_median_um": e["median_um"], "ref_max_um": e["max_um"],
         "keypoint_rmse_um": q["keypoint_rmse_um"], "n_keypoint_inliers": q["n_keypoint_inliers"],
         **{k: q.get(k) for k in ("tissue_overlap", "signal_overlap_iou", "n_keypoints", "keypoint_inlier_fraction", "tile_residual_p90_um", "tile_residual_max_um", "anisotropy")},
         "image_mm2": H * W * fpx ** 2 / 1e6, "fixed_px": f"{W} x {H}", "moving_px": "{1} x {0}".format(*res["moving_shape_px"]),
         "moving_um_per_px": mpx, "rotation_deg": q["rotation_deg"], "reflection": q["reflection"]}]
print(rows[0], flush=True)

# three regions: fixed fractions of the image, each moved (by at most 1 mm) to the spot with the most nuclei
d16 = C.tissue_density(C.nuclear_signal(ha.PyramidImage(fixed, fpx, kind="fluor").read(16.0)[0], "fluor"), 6)
half = 750 / 16
for i, (fx, fy) in enumerate([(0.35, 0.35), (0.6, 0.55), (0.45, 0.75)], 1):
    box = cv2.blur(d16, (int(2 * half), int(2 * half)))
    yy, xx = np.mgrid[0:d16.shape[0], 0:d16.shape[1]]
    ok = (xx > half) & (xx < d16.shape[1] - half) & (yy > half) & (yy < d16.shape[0] - half)
    near = np.hypot(xx - fx * d16.shape[1], yy - fy * d16.shape[0]) < 1000 / 16      # within 1 mm of the target
    score = np.where(ok & near, box, -1)
    cy, cx = np.unravel_index(np.argmax(score), score.shape)
    if len(a.centers_um) >= i and a.centers_um[i - 1] != "auto":              # a region with clear structures, chosen by eye
        cx, cy = (float(v) / 16.0 for v in a.centers_um[i - 1].split(","))
    cdir = os.path.join(PUB["crops"], f"public_{a.name}_r{i}")
    ref = ha.crop_case(xen, cdir, (cx * 16.0, cy * 16.0), 1500.0,
                       {"he": {"path": he, "M": M_ref, "pixel_size_um": mpx,
                               "source": "alignment matrix published by 10x Genomics with the data set"}})
    ref.update({"case": f"public_{a.name}", "region": f"r{i}", "tissue": a.tissue})
    json.dump(ref, open(os.path.join(cdir, "reference.json"), "w"), indent=2)
    cf, _ = C.find_xenium_dapi(os.path.join(cdir, "xenium"))
    mp = os.path.join(cdir, "he.ome.tif")
    Hf, Wf = ref["fixed_shape_px"]
    f0 = ref["fixed_origin_px"]
    Mc_ref = np.array(ref["moving"]["he"]["M_reference_moving_px_to_xenium_px"])
    Mc_whole = C.T(-f0[0], -f0[1]) @ M @ np.linalg.inv(M_ref) @ C.T(f0[0], f0[1]) @ Mc_ref
    t0 = time.time()
    r = ha.align_image(cf, fpx, mp, signal="dapi", tag=f"r{i}")
    dt = time.time() - t0
    dapi = K._read_full(cf)
    f05 = cv2.resize(C.nuclear_signal(dapi, "fluor"), None, fx=fpx / 0.5, fy=fpx / 0.5, interpolation=cv2.INTER_AREA)
    rec = {"what": "1.5 mm crop", "region": f"r{i}", "time_s": round(dt, 1), "status": r["qc"]["status"],
           "reasons": r["qc"]["reasons"], **{"ref_" + k: v for k, v in K.grid_error_um(r["M_mov2fix_px"], Mc_ref, (Hf, Wf), fpx).items()},
           "center_um": f"{cx * 16.0:.0f}, {cy * 16.0:.0f}", "time_exact_s": round(dt, 3),
           "keypoint_rmse_um": r["qc"]["keypoint_rmse_um"], "n_keypoint_inliers": r["qc"]["n_keypoint_inliers"],
           **{k: r["qc"].get(k) for k in ("tissue_overlap", "signal_overlap_iou", "n_keypoints", "keypoint_inlier_fraction", "tile_residual_p90_um", "tile_residual_max_um", "anisotropy")}}
    for label, Mx in (("crop_fit", r["M_mov2fix_px"]), ("whole_fit", Mc_whole), ("published_10x", Mc_ref)):
        nuc = C.nuclear_signal(ha.warp_to_fixed(mp, Mx, (Hf, Wf)), "rgb")
        lr = ha.local_residuals(f05, cv2.resize(nuc, (f05.shape[1], f05.shape[0]), interpolation=cv2.INTER_AREA), 0.5)
        rec[f"local_median_um_{label}"] = float(lr.shift_um.median()) if len(lr) else np.nan
        rec[f"local_n_tiles_{label}"] = len(lr)
    rows.append(rec)
    print(rec, flush=True)
    raw, reg = K._read_full(mp), ha.warp_to_fixed(mp, r["M_mov2fix_px"], (Hf, Wf))
    s = mpx / fpx
    Mn = C.T(Wf / 2, Hf / 2) @ C.S(s) @ C.T(-raw.shape[1] / 2, -raw.shape[0] / 2)
    d = K._stretch(dapi, 1, 99.0)
    ov = [np.dstack([d, K._stretch(C.nuclear_signal(x, "rgb")), d])
          for x in (cv2.warpAffine(raw, Mn[:2], (Wf, Hf)), reg)]
    ha.side_by_side([{"title": "Xenium DAPI", "before": K._stretch(dapi), "after": K._stretch(dapi), "before_um_per_px": fpx},
                     {"title": "Post-Xenium H&E (same section)", "before": raw, "after": reg, "before_um_per_px": mpx},
                     {"title": "Xenium DAPI (magenta) + H&E nuclei (green)\nbefore: rescaled and centred only", "before": ov[0],
                      "after": ov[1], "before_um_per_px": fpx}],
                    os.path.join(a.fig, f"public_{a.name}_r{i}.jpg"), px_um=fpx,
                    title=f"{a.title}, region {i}, 1.5 mm crop")
pd.DataFrame(rows).to_csv(os.path.join(a.out, f"public_{a.name}.csv"), index=False)
