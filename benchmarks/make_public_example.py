"""Cut the public example region used by the graphical abstract and notebook 3 (anyone can rerun this).

10x Genomics FFPE human breast cancer, replicate 1 (`download_public.py human_breast_cancer`): a 1.5 mm region with
  xenium/          the Xenium stains of the region
  he.ome.tif       the post-Xenium H&E of the SAME section, as scanned; reference = the matrix 10x published
  serial_he.ome.tif  the H&E of a NEIGHBOURING section (Visium CytAssist), as scanned; reference = this package's own
                   whole-section fit (results/public_serial_human_breast_cancer_fit.json, from run_public_serial.py),
                   whose distance to the hand alignment 10x made is in results/public_serial_human_breast_cancer.csv
Run:  python benchmarks/make_public_example.py <breast data dir> <out dir> [--center-um X Y]
"""
import argparse
import os

import numpy as np

import histology_align as ha
from histology_align import core as C

ap = argparse.ArgumentParser()
ap.add_argument("data")
ap.add_argument("out")
ap.add_argument("--center-um", type=float, nargs=2, default=(1664, 2160), help="x y in Xenium µm (default: region r1 of run_public.py)")
ap.add_argument("--fit", default="benchmarks/results/public_serial_human_breast_cancer_fit.json")
a = ap.parse_args()
pub = ha.crops.public_dataset_paths(a.data)
M_he = np.loadtxt(pub["he_matrix"], delimiter=",")                       # 10x: H&E px -> Xenium px
fit = C.read_json(a.fit)
ref = ha.crop_case(pub["xenium"], a.out, center_um=a.center_um, size_um=1500,
                   moving={"he": {"path": pub["he"], "M": M_he},
                           "serial_he": {"path": os.path.join(a.data, fit["moving_file"]), "M": np.array(fit["M_moving_px_to_xenium_px"]),
                                         "pixel_size_um": fit["moving_um_per_px"]}})
ref["moving"]["he"]["reference_source"] = "alignment matrix published by 10x Genomics with the data set (same section)"
ref["moving"]["serial_he"]["reference_source"] = ("histology_align whole-section fit of the neighbouring-section H&E "
                                                  "(no independent reference inside the crop)")
ref["tissue"] = "human breast cancer (public 10x data set)"
ref["case"], ref["region"] = "public_human_breast_cancer", "r1"
C.write_json(ref, os.path.join(a.out, "reference.json"), indent=2)
print("written", a.out)
