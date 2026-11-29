"""Align one test crop and look at the result.

Run:  python examples/align_one_case.py <crop folder> out/
Runs on any crop folder written by histology_align.crops.crop_case (xenium/, he.ome.tif, reference.json). About 5 s on a laptop.
"""
import json
import os
import sys

import numpy as np

import histology_align as ha
from histology_align import crops as K

case, out = sys.argv[1], sys.argv[2]
xenium = os.path.join(case, "xenium")                       # a folder laid out like a Xenium output bundle
fixed, px = ha.find_xenium_dapi(xenium)                     # DAPI image and its pixel size (0.2125 µm)

# 1. Align the post-Xenium H&E (same section): nuclei against nuclei.
res = ha.align_image(fixed, px, os.path.join(case, "he.ome.tif"), signal="dapi")
print("QC:", res["qc"]["status"], res["qc"]["reasons"] or "", f"| {res['qc']['runtime_s']} s")

# 2. Write the files for Xenium Explorer and QuPath, the QC picture and the full JSON record.
paths = ha.write_outputs(res, out, "he")
print("\n".join(f"  {k}: {v}" for k, v in paths.items()))

# 3. Compare with the reference transform stored in reference.json (see its "reference_source").
ref = json.load(open(os.path.join(case, "reference.json")))
M_ref = np.array(ref["moving"]["he"]["M_reference_moving_px_to_xenium_px"])
print("distance to the hand reference (µm):", K.grid_error_um(res["M_mov2fix_px"], M_ref, ref["fixed_shape_px"], px))

# 4. The H&E in the Xenium pixel grid (for a whole section use ha.write_registered_ome_tiff instead).
reg = ha.warp_to_fixed(os.path.join(case, "he.ome.tif"), res["M_mov2fix_px"], ref["fixed_shape_px"])
print("registered H&E:", reg.shape, reg.dtype)
