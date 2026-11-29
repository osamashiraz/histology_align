"""Public test of a same-section IF: 10x Genomics FFPE human pancreatic cancer, IF stained after the run (CC BY 4.0).
Get the data:  python examples/data/download_public.py human_pancreatic_cancer
Run:           python benchmarks/run_public_if.py examples/data/human_pancreatic_cancer --out benchmarks/results

The whole IF image (channels PPY, TROP2, CD20, DAPI) is aligned from nothing on its DAPI channel. Reference = the
alignment matrix 10x published with the IF (if_imagealignment.csv), read as image px -> Xenium px (not from the
pixel-size ratio. Distance to it on a 9 x 9 grid; time; peak memory; QC grade.
Output: <out>/public_<name>_if.csv
"""
import argparse
import os
import resource
import sys
import time

import numpy as np
import pandas as pd

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("--out", default="benchmarks/results")
ap.add_argument("--channel", default="DAPI")
ap.add_argument("--name", default="human_pancreatic_cancer")
ap.add_argument("--moving-px-um", type=float, default=None, help="override a wrong pixel size in the file")
a = ap.parse_args()
C.VERBOSE = False
PUB = K.public_dataset_paths(a.data)
fixed, fpx = C.find_xenium_dapi(PUB["xenium"])
t0 = time.time()
res = ha.align_image(fixed, fpx, PUB["if"], moving_channel=a.channel, signal="dapi", tag="public_if", moving_px_um=a.moving_px_um)
dt = time.time() - t0
ram = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1e9 if sys.platform == "darwin" else 1e6)
M, q = res["M_mov2fix_px"], res["qc"]
H, W = res["fixed_shape_px"]
M10 = np.loadtxt(PUB["if_matrix"], delimiter=",")
# The 10x matrix maps image px -> Xenium px (as for every public H&E here); not guessed from the pixel size, because the
# pixel size stated in an IF file can be wrong (the breast cancer IF states 0.2125 µm/px; its matrix implies 0.739).
direct = True
M_ref = M10
e = K.grid_error_um(M, M_ref, (H, W), fpx)
row = {"what": "whole section, same-section IF", "channel": a.channel, "time_s": round(dt, 1), "peak_ram_gb": round(ram, 1),
       "status": q["status"], "reasons": q["reasons"], "ref_median_um": e["median_um"], "ref_max_um": e["max_um"],
       "keypoint_rmse_um": q["keypoint_rmse_um"], "n_keypoint_inliers": q["n_keypoint_inliers"],
       **{k: q.get(k) for k in ("tissue_overlap", "signal_overlap_iou", "n_keypoints", "keypoint_inlier_fraction", "tile_residual_p90_um", "tile_residual_max_um", "anisotropy")},
       "image_mm2": H * W * fpx ** 2 / 1e6, "moving_um_per_px": res["moving_px_um"], "rotation_deg": q["rotation_deg"],
       "reflection": q["reflection"], "matrix_10x_read_as": "moving -> in situ" if direct else "inverted"}
print(row)
row["moving_px_um_given"] = a.moving_px_um
pd.DataFrame([row]).to_csv(os.path.join(a.out, f"public_{a.name}_if{'_px_from_file' if a.moving_px_um is None and a.name != 'human_pancreatic_cancer' else ''}.csv"), index=False)
