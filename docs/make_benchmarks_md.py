"""Write docs/benchmarks.md from the tables in benchmarks/results/ (every number in it comes from those tables).

Run:  python docs/make_benchmarks_md.py
"""
import os

import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "benchmarks", "results")
import histology_align as ha

SETS = [("mouse_brain", "10x mouse brain (fresh frozen)"), ("human_pancreas", "10x human pancreas, adenocarcinoma (FFPE)"),
        ("human_pancreatic_cancer", "10x human pancreatic cancer (FFPE)"), ("human_breast_cancer", "10x human breast cancer (FFPE)")]


def f(v, n=2):
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    return f"{v:.{n}f}" if isinstance(v, float) else str(v)


def table(df, cols):
    out = ["| " + " | ".join(h for h, _, _ in cols) + " |", "|" + "---|" * len(cols)]
    for r in df.to_dict("records"):
        out.append("| " + " | ".join(f(r.get(k), n) for _, k, n in cols) + " |")
    return "\n".join(out)


L = [f"""# Benchmarks: public 10x Genomics data

Machine: MacBook Pro, Apple M3 Pro (12 cores), 36 GB, macOS; one process; images on an external SSD. histology_align
{ha.__version__}, single runs. How to rerun: [`benchmarks/README.md`](../benchmarks/README.md). Data and licences: README,
"Data and licence". This page is written by `docs/make_benchmarks_md.py` from `benchmarks/results/`.

## What was measured

- **Time**: wall time of `align_image` (reading the images and all steps). Repeated runs of the same image differed by up
  to a factor of two; read them as "seconds" or "minutes".
- **Distance to the reference**: the distance between where the tested fit and the reference transform put the same point,
  on a 9 x 9 grid over the central 80 % of the image. Same section: the reference is the alignment matrix 10x published
  with each data set (a fit made by 10x, not ground truth). Neighbouring section (breast cancer): the reference is a
  hand alignment 10x made in Xenium Explorer between the two sections (a homography).
- **Residual nuclear shift** (same section): after alignment, the shift between Xenium DAPI and the haematoxylin image in
  100 µm tiles (phase correlation at 0.5 µm/px). It is the signal the aligner optimises, so it favours this package's own
  fits; differences below about 0.5 µm should not be read.
- **Tissue overlap** and **signal overlap**: the two QC values described in [`benchmarks/README.md`](../benchmarks/README.md).

## Same section: H&E stained after the run

Each data set: the whole section, and three 1.5 mm regions cut from both images as downloaded (placed at fixed fractions
of the image and moved by up to 1 mm to the spot with most nuclei; they can overlap) and aligned from nothing.
"""]
COLS = [("what", "what", 0), ("region", "region", 0), ("time (s)", "time_s", 1), ("peak memory (GB)", "peak_ram_gb", 1),
        ("QC", "status", 0), ("reasons", "reasons", 0), ("to published 10x alignment, median (µm)", "ref_median_um", 2),
        ("max (µm)", "ref_max_um", 2), ("residual shift, crop fit (µm)", "local_median_um_crop_fit", 2),
        ("residual shift, whole-section fit (µm)", "local_median_um_whole_fit", 2),
        ("residual shift, published 10x (µm)", "local_median_um_published_10x", 2), ("tissue overlap", "tissue_overlap", 2),
        ("signal overlap", "signal_overlap_iou", 2)]
for k, title in SETS:
    d = pd.read_csv(os.path.join(res, f"public_{k}.csv"))
    w = d.iloc[0]
    L.append(f"### {title}\n\nXenium image {w.fixed_px} px ({w.image_mm2:.0f} mm²); H&E {w.moving_px} px at "
             f"{w.moving_um_per_px:.3f} µm/px, turned by {abs(w.rotation_deg):.0f}°{', mirrored' if w.reflection else ''}.\n")
    L.append(table(d, COLS) + "\n")
L.append("## Same section: IF stained after the run (DAPI channel)\n")
rows = []
for k, title, note in (("human_pancreatic_cancer_if", "pancreatic cancer", "pixel size as stated in the file"),
                       ("human_breast_cancer_if", "breast cancer", "pixel size given (0.7387 µm/px, from the 10x matrix and the image extent)"),
                       ("human_breast_cancer_if_px_from_file", "breast cancer", "pixel size as stated in the file (0.2125 µm/px, wrong)")):
    p = os.path.join(res, f"public_{k}.csv")
    if os.path.exists(p):
        r = pd.read_csv(p).iloc[0].to_dict()
        rows.append({"data": title, "note": note, **r})
L.append(table(pd.DataFrame(rows), [("data", "data", 0), ("pixel size", "note", 0), ("time (s)", "time_s", 1),
                                     ("peak memory (GB)", "peak_ram_gb", 1), ("QC", "status", 0), ("reasons", "reasons", 0),
                                     ("to published 10x alignment, median (µm)", "ref_median_um", 2), ("max (µm)", "ref_max_um", 2)]) + "\n")
L.append("""A wrong pixel size in the file makes the fit fail; it is graded FAIL. Check the pixel size of every image.

## Neighbouring section: H&E of a serial or adjacent section

The neighbouring-section H&E (made for Visium) is aligned as a whole section, from nothing, with `serial=True`; each signal
is run on its own as well as `auto`. Breast cancer: Visium CytAssist H&E of a serial section, reference = the hand
alignment 10x made (companion code of Janesick et al. 2023). Colorectal cancer P2: Visium HD H&E of an adjacent section, no
reference (judge the panels).
""")
for k, title in (("human_breast_cancer", "Breast cancer (serial section)"), ("human_colon_cancer_p2", "Colorectal cancer P2 (adjacent section)")):
    p = os.path.join(res, f"public_serial_{k}.csv")
    if os.path.exists(p):
        d = pd.read_csv(p)
        L.append(f"### {title}\n\nH&E at {d.moving_um_per_px.iloc[0]:.3f} µm/px.\n")
        L.append(table(d, [("signal asked", "signal_asked", 0), ("signal kept", "signal", 0), ("time (s)", "time_s", 0),
                           ("peak memory (GB)", "peak_ram_gb", 1), ("QC", "status", 0), ("reasons", "reasons", 0),
                           ("to hand alignment, median (µm)", "ref_median_um", 1), ("max (µm)", "ref_max_um", 1),
                           ("keypoint residual (µm)", "keypoint_rmse_um", 1), ("keypoints", "n_keypoint_inliers", 0),
                           ("tissue overlap", "tissue_overlap", 2)]) + "\n")
L.append("""On both pairs the nuclear signal found the neighbouring section and the overall-stain (`tissue`) signal did not; `auto`
kept the nuclear fit and lowered the grade to CHECK because the two fits disagree. The hand alignment is itself a fit
between two different sections, so part of the distance is the difference between the sections.

## Does the grade catch a wrong fit?

`benchmarks/run_qc_stress.py` moves the alignment 10x published on purpose and grades the moved transform as a transform
given to the package (`align_image(init_matrix=..., refine=False)`): the image checks run (tissue overlap, nuclear overlap
on a same section, scale), the keypoint checks of an automatic fit do not. Whole table: `benchmarks/results/qc_stress.csv`.
""")
d = pd.read_csv(os.path.join(res, "qc_stress.csv"))
L.append(table(d[d.scope == "whole section"], [("data", "data", 0), ("moved by", "perturbation", 0),
                                               ("true distance, median (µm)", "true_error_median_um", 0), ("QC", "status", 0),
                                               ("reasons", "reasons", 0), ("tissue overlap", "tissue_overlap", 2),
                                               ("signal overlap", "signal_overlap_iou", 2)]) + "\n")
c = d[d.scope == "1.5 mm crop"]
g = c.groupby("perturbation", sort=False).status.apply(lambda x: f"{(x == 'PASS').sum()} / {(x == 'CHECK').sum()} / {(x == 'FAIL').sum()}")
L.append(f"Crops ({c.image.nunique()} public 1.5 mm crops), PASS / CHECK / FAIL:\n\n| moved by | grades |\n|---|---|\n"
         + "\n".join(f"| {k} | {v} |" for k, v in g.items()) + "\n")
L.append("""On whole sections the image checks are weak: the nuclear-overlap measure stays high when dense tissue is shifted onto
dense tissue, and the tissue outline hardly changes for shifts below a millimetre. On crops a shift of 20 µm or more is
usually flagged. A turn about the centre of the image moves points more the further they are from it, so the distance in
the table is a median over the image.

## Panels

Same section: Xenium DAPI; post-Xenium H&E; overlay of Xenium DAPI (magenta) and H&E nuclei (green). Rows: as scanned;
after alignment; centre 300 µm after alignment. In the "before" overlay the H&E is only rescaled and centred, not turned.
Neighbouring section: Xenium DAPI and the neighbouring-section H&E; rows: placed by the reference (breast) or by this
package (colorectal), placed by this package, and the centre 300 µm.
""")
for k, _ in SETS:
    for r in (1, 2, 3):
        L.append(f"### public_{k}_r{r}\n\n![public {k.replace('_', ' ')} r{r}](img/cases/public_{k}_r{r}.jpg)\n")
for k in ("human_breast_cancer", "human_colon_cancer_p2"):
    for r in (1, 2, 3):
        p = f"img/cases/public_serial_{k}_r{r}.jpg"
        if os.path.exists(os.path.join(here, p)):
            L.append(f"### public_serial_{k}_r{r}\n\n![neighbouring section {k.replace('_', ' ')} r{r}]({p})\n")
open(os.path.join(here, "benchmarks.md"), "w").write("\n".join(L))
print("written docs/benchmarks.md")
