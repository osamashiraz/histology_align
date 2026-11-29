"""Build (and with --execute, run) the example notebooks.

    python examples/build_examples.py --execute [name]

  01_synthetic               no data needed
  02_public_mouse_brain      needs  python examples/data/download_public.py mouse_brain          (public, about 3 GB)
  03_public_same_and_neighbouring_section  needs  download_public.py human_breast_cancer  (public, about 4 GB), then
                             benchmarks/run_public_serial.py and benchmarks/make_public_example.py
The data folder is examples/data, or the folder named by the environment variable HISTOLOGY_ALIGN_DATA.
HISTOLOGY_ALIGN_KERNEL names the Jupyter kernel to run with (default python3).
"""
import os
import subprocess
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
SETUP = ("import os, json, tempfile, time\nimport numpy as np, pandas as pd\nimport matplotlib.pyplot as plt\nfrom IPython.display import Image\n"
         "import histology_align as ha\nfrom histology_align import core as C, crops as K\n"
         "C.VERBOSE = False                                   # set True to see every step\n"
         "DATA = os.environ.get('HISTOLOGY_ALIGN_DATA', 'data')\nOUT = tempfile.mkdtemp()\nprint('histology_align', ha.__version__)")


def nb(cells):
    n = nbf.v4.new_notebook()
    n.cells = [nbf.v4.new_markdown_cell(c[3:]) if c.startswith("md:") else nbf.v4.new_code_cell(c) for c in cells]
    n.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return n


SYN = [
    "md:# histology_align — 1. Synthetic images with a known answer\n\nA fake DAPI image and three fake moving images are written: an "
    "H&E of the same section (rotated 23°, mirrored, other pixel size), an IF of the same section (rotated 90°) and an IF of a "
    "'neighbouring section' (other nuclei, same tissue outline, locally warped). The true transforms are known, so the error can be "
    "measured exactly. Synthetic images show that the code and the geometry are right; they say nothing about real tissue.",
    SETUP,
    "syn = C.make_synthetic_set(OUT, seed=0, size_px=6000)          # 1.3 mm 'section'\nrow = pd.read_csv(syn['sheet']).iloc[0]\n"
    "fixed, px = ha.find_xenium_dapi(row.xenium_dir)\nprint('DAPI pixel size', px, 'µm')",
    "md:## Same section: H&E\n`signal='dapi'` aligns nuclei to nuclei. For H&E the nuclei are the haematoxylin stain.",
    "t0 = time.time()\nres = ha.align_image(fixed, px, row.he_path, signal='dapi')\nq = res['qc']\n"
    "print(f\"{q['status']}  {time.time() - t0:.1f} s  rotation {q['rotation_deg']:.1f}°  mirrored {q['reflection']}  \"\n"
    "      f\"keypoints {q['n_keypoint_inliers']}  residual {q['keypoint_rmse_um']:.2f} µm\")\n"
    "print('error against the true transform: %.2f µm' % C.transform_error_um(res['M_mov2fix_px'], syn['truth']['he'], syn['tissue_shape'], px))",
    "md:## The files that are written\nXenium Explorer matrix and keypoints, QuPath landmarks, a JSON record, and a QC picture.",
    "paths = ha.write_outputs(res, os.path.join(OUT, 'out'), 'he')\nprint('\\n'.join(f'{k:22s} {os.path.basename(v)}' for k, v in paths.items()))\nImage(paths['qc_png'], width=900)",
    "md:## Same section: IF, with the nuclear channel given by name",
    "res_if = ha.align_image(fixed, px, row.if_path, moving_channel='DAPI', signal='dapi')\n"
    "print(res_if['qc']['status'], 'error %.2f µm' % C.transform_error_um(res_if['M_mov2fix_px'], syn['truth']['if'], syn['tissue_shape'], px))",
    "md:## Neighbouring section: a failure that is flagged\nThe synthetic tissue is a near-symmetric ellipse and the 'serial' image has other "
    "nuclei, so the rotation search cannot tell the right orientation from one turned by 180°. The fit is wrong, and the QC grade says "
    "so: it is CHECK with the reason 'ambiguous orientation'. Read the grade and the QC picture before using a serial-section fit.",
    "res_se = ha.align_image(fixed, px, row.serial_if_path, moving_channel='DAPI', serial=True, signal='auto')\n"
    "print(res_se['qc']['status'], '|', res_se['qc']['reasons'])\n"
    "print('error against the true transform: %.0f µm' % C.transform_error_um(res_se['M_mov2fix_px'], syn['truth']['serial_if'], syn['tissue_shape'], px))",
]

PUB = [
    "md:# histology_align — 2. A public Xenium section with its H&E\n\n10x Genomics *Xenium Prime 5K, fresh frozen mouse brain hemisphere* "
    "(CC BY 4.0). The data set comes with the post-Xenium H&E and with the alignment matrix 10x published for it, which is used here as "
    "an independent reference. Get the data with `python examples/data/download_public.py mouse_brain` (about 3 GB).",
    SETUP,
    "d = os.environ.get('HISTOLOGY_ALIGN_MOUSE_BRAIN', os.path.join(DATA, 'mouse_brain'))   # the data set folder\n"
    "pub = K.public_dataset_paths(d)                 # finds the files in the download layout or in an archive layout\n"
    "fixed, px = ha.find_xenium_dapi(pub['xenium'])\nhe = pub['he']\n"
    "t0 = time.time()\nres = ha.align_image(fixed, px, he, signal='dapi')\nq = res['qc']\n"
    "print(f\"whole section aligned in {time.time() - t0:.0f} s: {q['status']} ({q['reasons'] or 'no warning'}), rotation {q['rotation_deg']:.1f}°, \"\n"
    "      f\"{q['n_keypoint_inliers']} keypoints, residual {q['keypoint_rmse_um']:.2f} µm\")",
    "md:## Compare with the matrix 10x published\nThe file does not state its direction. The direction whose scale equals the ratio of the "
    "pixel sizes is the one that maps H&E pixels to Xenium pixels.",
    "M10 = np.loadtxt(pub['he_matrix'], delimiter=',')\nwant = res['moving_px_um'] / px\n"
    "M_ref = M10 if abs(C.decompose(M10)['scale'] - want) < abs(C.decompose(np.linalg.inv(M10))['scale'] - want) else np.linalg.inv(M10)\n"
    "e = K.grid_error_um(res['M_mov2fix_px'], M_ref, res['fixed_shape_px'], px)\n"
    "print('distance to the published alignment: median %.2f µm, max %.2f µm' % (e['median_um'], e['max_um']))",
    "md:The QC picture: overlay of the two nuclear signals, a checkerboard and a zoom. Look at it for every fit; the grade is a "
    "global check and does not bound the local error.",
    "paths = ha.write_outputs(res, os.path.join(OUT, 'out'), 'mouse_brain_he')\nImage(paths['qc_png'], width=900)",
    "md:## One region, before and after\n`crop_case` cuts a 1.5 mm region out of both images **as downloaded** (the H&E keeps its own rotation "
    "and pixel size). The crop is then aligned from nothing.",
    "case = os.path.join(OUT, 'region')\nref = ha.crop_case(pub['xenium'], case, center_um=(3424, 2240), size_um=1500,\n"
    "                   moving={'he': {'path': he, 'M': M_ref, 'pixel_size_um': res['moving_px_um']}})\n"
    "cf, _ = ha.find_xenium_dapi(os.path.join(case, 'xenium'))\nmp = os.path.join(case, 'he.ome.tif')\n"
    "t0 = time.time()\nr = ha.align_image(cf, px, mp, signal='dapi')\n"
    "Mc_ref = np.array(ref['moving']['he']['M_reference_moving_px_to_xenium_px'])\n"
    "print(f\"crop aligned in {time.time() - t0:.1f} s: {r['qc']['status']};\", 'distance to the published alignment',\n"
    "      {k: round(v, 2) for k, v in K.grid_error_um(r['M_mov2fix_px'], Mc_ref, ref['fixed_shape_px'], px).items()})",
    "dapi = K._read_full(cf)\nraw = K._read_full(mp)\nreg = ha.warp_to_fixed(mp, r['M_mov2fix_px'], dapi.shape)\n"
    "d_ = K._stretch(dapi, 1, 99)\nov = np.dstack([d_, K._stretch(C.nuclear_signal(reg, 'rgb')), d_])\n"
    "ha.side_by_side([{'title': 'Xenium DAPI', 'before': K._stretch(dapi), 'after': K._stretch(dapi)},\n"
    "                 {'title': 'Post-Xenium H&E', 'before': raw, 'after': reg},\n"
    "                 {'title': 'DAPI (magenta) + H&E nuclei (green)', 'before': np.zeros_like(ov), 'after': ov}],\n"
    "                os.path.join(OUT, 'panel.jpg'), px_um=px, dpi=70)\nImage(os.path.join(OUT, 'panel.jpg'), width=900)",
    "md:## How much shift is left locally\n`local_residuals` measures, in 100 µm tiles, the shift that remains between Xenium nuclei and "
    "H&E nuclei. It uses the signal the aligner optimises, so it shows how tight the fit is locally; it is not an independent truth.",
    "import cv2\nf05 = cv2.resize(C.nuclear_signal(dapi, 'fluor'), None, fx=px / 0.5, fy=px / 0.5, interpolation=cv2.INTER_AREA)\n"
    "for name, M in (('this crop fit', r['M_mov2fix_px']), ('published 10x alignment', Mc_ref)):\n"
    "    nuc = C.nuclear_signal(ha.warp_to_fixed(mp, M, dapi.shape), 'rgb')\n"
    "    lr = ha.local_residuals(f05, cv2.resize(nuc, (f05.shape[1], f05.shape[0]), interpolation=cv2.INTER_AREA), 0.5)\n"
    "    print(f'{name:26s} median {lr.shift_um.median():.2f} µm, 90th percentile {lr.shift_um.quantile(0.9):.2f} µm, {len(lr)} tiles')",
]

PAN = [
    "md:# histology_align — 3. Same section and neighbouring section: a public breast cancer region\n\n10x Genomics FFPE human "
    "breast cancer, replicate 1 (Janesick et al. 2023; CC BY 4.0). A 1.5 mm region cut **as scanned** from three images: the "
    "Xenium stains, the H&E stained on the **same** section after the run, and the H&E of a **neighbouring** section (Visium "
    "CytAssist). Get the data with `python examples/data/download_public.py human_breast_cancer` and cut the region with "
    "`python benchmarks/make_public_example.py <data> <data>/crops/public_example_r1` (needs `run_public_serial.py` first).",
    SETUP,
    "case = os.environ.get('HISTOLOGY_ALIGN_EXAMPLE', os.path.join(DATA, 'human_breast_cancer', 'crops', 'public_example_r1'))\n"
    "ref = json.load(open(os.path.join(case, 'reference.json')))\n"
    "fixed, px = ha.find_xenium_dapi(os.path.join(case, 'xenium'))\nextras = ha.find_xenium_channels(os.path.join(case, 'xenium'))\n"
    "print({k: v['reference_source'] for k, v in ref['moving'].items()})",
    "md:## Same section: H&E, aligned from nothing\nThe reference is the matrix 10x published with the data set.",
    "mp = os.path.join(case, 'he.ome.tif')\nt0 = time.time()\nres = ha.align_image(fixed, px, mp, signal='dapi')\n"
    "M_ref = np.array(ref['moving']['he']['M_reference_moving_px_to_xenium_px'])\n"
    "print(f\"{res['qc']['status']} in {time.time() - t0:.1f} s;\", 'distance to the alignment 10x published (µm):',\n"
    "      {k: round(v, 2) for k, v in K.grid_error_um(res['M_mov2fix_px'], M_ref, ref['fixed_shape_px'], px).items()})",
    "md:## Neighbouring section: H&E\nA neighbouring section holds other cells. Aligned as a **whole** section, this H&E is about "
    "13 µm (median) from a hand alignment 10x made in Xenium Explorer (`benchmarks/results/public_serial_human_breast_cancer.csv`); "
    "the region below shows that whole-section fit. A 1.5 mm crop of a neighbouring section, aligned on its own, has little "
    "to hold on to; the grade says how far to trust it.",
    "sp = os.path.join(case, 'serial_he.ome.tif')\n"
    "rs = ha.align_image(fixed, px, sp, serial=True, signal='auto', fixed_extra_paths=extras)\n"
    "S_ref = np.array(ref['moving']['serial_he']['M_reference_moving_px_to_xenium_px'])\n"
    "print(rs['qc']['status'], '|', rs['qc']['reasons'])\nprint('distance of this crop fit to the whole-section fit (µm):',\n"
    "      {k: round(v) for k, v in K.grid_error_um(rs['M_mov2fix_px'], S_ref, ref['fixed_shape_px'], px).items()})",
    "dapi = K._read_full(fixed)\nshape = dapi.shape\n"
    "ha.side_by_side([{'title': 'Xenium DAPI', 'before': K._stretch(dapi), 'after': K._stretch(dapi), 'before_um_per_px': px},\n"
    "                 {'title': 'H&E, same section', 'before': K._read_full(mp), 'after': ha.warp_to_fixed(mp, res['M_mov2fix_px'], shape),\n"
    "                  'before_um_per_px': ref['moving']['he']['pixel_size_um']},\n"
    "                 {'title': 'H&E, neighbouring section\\n(after: whole-section fit)', 'before': K._read_full(sp),\n"
    "                  'after': ha.warp_to_fixed(sp, S_ref, shape), 'before_um_per_px': ref['moving']['serial_he']['pixel_size_um']}],\n"
    "                os.path.join(OUT, 'panel.jpg'), px_um=px, dpi=70)\nImage(os.path.join(OUT, 'panel.jpg'), width=950)",
    "md:The same-section H&E lies on the Xenium nuclei. The neighbouring section shows the same structures (ducts, tumour nests, "
    "fat) in the same place but other cells: use it for regions, not for single cells.",
]

NOTEBOOKS = {"01_synthetic": SYN, "02_public_mouse_brain": PUB, "03_public_same_and_neighbouring_section": PAN}

if __name__ == "__main__":
    want = [x for x in sys.argv[1:] if not x.startswith("--")] or list(NOTEBOOKS)
    for name in want:
        path = os.path.join(HERE, name + ".ipynb")
        nbf.write(nb(NOTEBOOKS[name]), path)
        print("written", path)
        if "--execute" in sys.argv:
            subprocess.run([sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                            "--ExecutePreprocessor.timeout=3600",
                            "--ExecutePreprocessor.kernel_name=" + os.environ.get("HISTOLOGY_ALIGN_KERNEL", "python3"), path],
                           check=True, cwd=HERE)
            n = nbf.read(path, as_version=4)               # keep a neutral kernel name in the saved notebook
            n.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
            nbf.write(n, path)
