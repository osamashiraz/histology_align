# Benchmarks: public 10x Genomics data

Machine: MacBook Pro, Apple M3 Pro (12 cores), 36 GB, macOS; one process; images on an external SSD. histology_align
0.4.1, single runs. How to rerun: [`benchmarks/README.md`](../benchmarks/README.md). Data and licences: README,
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

### 10x mouse brain (fresh frozen)

Xenium image 34154 x 23912 px (37 mm²); H&E 17051 x 24689 px at 0.274 µm/px, turned by 90°.

| what | region | time (s) | peak memory (GB) | QC | reasons | to published 10x alignment, median (µm) | max (µm) | residual shift, crop fit (µm) | residual shift, whole-section fit (µm) | residual shift, published 10x (µm) | tissue overlap | signal overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| whole section |  | 28.4 | 11.3 | PASS |  | 0.27 | 0.50 |  |  |  | 1.00 | 0.48 |
| 1.5 mm crop | r1 | 4.5 |  | PASS |  | 0.48 | 0.63 | 0.17 | 0.25 | 0.47 | 1.00 | 0.74 |
| 1.5 mm crop | r2 | 4.6 |  | PASS |  | 0.53 | 0.54 | 0.22 | 0.28 | 0.53 | 1.00 | 0.82 |
| 1.5 mm crop | r3 | 4.6 |  | PASS |  | 0.58 | 0.66 | 0.23 | 0.27 | 0.51 | 1.00 | 0.78 |

### 10x human pancreas, adenocarcinoma (FFPE)

Xenium image 34155 x 13770 px (21 mm²); H&E 14896 x 27502 px at 0.274 µm/px, turned by 90°.

| what | region | time (s) | peak memory (GB) | QC | reasons | to published 10x alignment, median (µm) | max (µm) | residual shift, crop fit (µm) | residual shift, whole-section fit (µm) | residual shift, published 10x (µm) | tissue overlap | signal overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| whole section |  | 24.2 | 12.9 | PASS |  | 0.74 | 1.34 |  |  |  | 0.92 | 0.80 |
| 1.5 mm crop | r1 | 4.7 |  | PASS |  | 0.62 | 0.85 | 0.25 | 0.65 | 0.58 | 1.00 | 0.80 |
| 1.5 mm crop | r2 | 4.5 |  | PASS |  | 0.48 | 0.64 | 0.16 | 0.30 | 0.51 | 0.99 | 0.54 |
| 1.5 mm crop | r3 | 4.6 |  | PASS |  | 0.65 | 0.76 | 0.15 | 0.24 | 0.60 | 0.98 | 0.79 |

### 10x human pancreatic cancer (FFPE)

Xenium image 48274 x 13752 px (30 mm²); H&E 20562 x 71883 px at 0.137 µm/px, turned by 90°.

| what | region | time (s) | peak memory (GB) | QC | reasons | to published 10x alignment, median (µm) | max (µm) | residual shift, crop fit (µm) | residual shift, whole-section fit (µm) | residual shift, published 10x (µm) | tissue overlap | signal overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| whole section |  | 43.5 | 13.5 | PASS |  | 0.26 | 0.46 |  |  |  | 1.00 | 0.76 |
| 1.5 mm crop | r1 | 3.6 |  | PASS |  | 0.55 | 0.82 | 0.40 | 0.43 | 0.57 | 1.00 | 0.73 |
| 1.5 mm crop | r2 | 3.5 |  | PASS |  | 0.46 | 0.86 | 0.13 | 0.42 | 0.55 | 1.00 | 0.69 |
| 1.5 mm crop | r3 | 3.6 |  | PASS |  | 0.44 | 0.51 | 0.25 | 0.36 | 0.45 | 1.00 | 0.72 |

### 10x human breast cancer (FFPE)

Xenium image 35416 x 25778 px (41 mm²); H&E 30786 x 24241 px at 0.364 µm/px, turned by 0°, mirrored.

| what | region | time (s) | peak memory (GB) | QC | reasons | to published 10x alignment, median (µm) | max (µm) | residual shift, crop fit (µm) | residual shift, whole-section fit (µm) | residual shift, published 10x (µm) | tissue overlap | signal overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| whole section |  | 114.8 | 17.5 | PASS |  | 0.70 | 1.00 |  |  |  | 0.97 | 0.79 |
| 1.5 mm crop | r1 | 3.7 |  | PASS |  | 0.85 | 1.02 | 0.65 | 0.77 | 0.96 | 1.00 | 0.80 |
| 1.5 mm crop | r2 | 3.8 |  | PASS |  | 0.85 | 1.24 | 0.71 | 0.95 | 0.99 | 1.00 | 0.81 |
| 1.5 mm crop | r3 | 3.6 |  | PASS |  | 0.79 | 1.03 | 0.67 | 1.01 | 1.03 | 1.00 | 0.82 |

## Same section: IF stained after the run (DAPI channel)

| data | pixel size | time (s) | peak memory (GB) | QC | reasons | to published 10x alignment, median (µm) | max (µm) |
|---|---|---|---|---|---|---|---|
| pancreatic cancer | pixel size as stated in the file | 24.3 | 8.3 | PASS |  | 0.35 | 0.80 |
| breast cancer | pixel size given (0.7387 µm/px, from the 10x matrix and the image extent) | 48.0 | 11.8 | PASS |  | 0.53 | 1.08 |
| breast cancer | pixel size as stated in the file (0.2125 µm/px, wrong) | 12.3 | 7.3 | FAIL | few keypoints; nuclei of the two images do not coincide (overlap 0.17, chance is about 0.25) | 3512.79 | 7047.30 |

A wrong pixel size in the file makes the fit fail; it is graded FAIL. Check the pixel size of every image.

## Neighbouring section: H&E of a serial or adjacent section

The neighbouring-section H&E (made for Visium) is aligned as a whole section, from nothing, with `serial=True`; each signal
is run on its own as well as `auto`. Breast cancer: Visium CytAssist H&E of a serial section, reference = the hand
alignment 10x made (companion code of Janesick et al. 2023). Colorectal cancer P2: Visium HD H&E of an adjacent section, no
reference (judge the panels).

### Breast cancer (serial section)

H&E at 0.548 µm/px.

| signal asked | signal kept | time (s) | peak memory (GB) | QC | reasons | to hand alignment, median (µm) | max (µm) | keypoint residual (µm) | keypoints | tissue overlap |
|---|---|---|---|---|---|---|---|---|---|---|
| auto | auto->dapi | 379 | 4.5 | CHECK | dapi and tissue solutions disagree by 4776 µm — review | 12.9 | 52.7 | 11.0 | 16 | 0.86 |
| dapi | dapi | 224 | 4.9 | PASS |  | 12.9 | 52.7 | 11.0 | 16 | 0.86 |
| tissue | tissue | 208 | 4.9 | CHECK | few keypoints | 4879.7 | 6688.7 |  | 0 | 0.94 |

### Colorectal cancer P2 (adjacent section)

H&E at 0.274 µm/px.

| signal asked | signal kept | time (s) | peak memory (GB) | QC | reasons | to hand alignment, median (µm) | max (µm) | keypoint residual (µm) | keypoints | tissue overlap |
|---|---|---|---|---|---|---|---|---|---|---|
| auto | auto->dapi | 285 | 4.4 | CHECK | dapi and tissue solutions disagree by 4660 µm — review |  |  | 10.5 | 19 | 0.90 |
| dapi | dapi | 136 | 4.5 | PASS |  |  |  | 10.5 | 19 | 0.90 |
| tissue | tissue | 165 | 4.7 | FAIL | few keypoints; low tissue overlap |  |  |  | 0 | 0.73 |

On both pairs the nuclear signal found the neighbouring section and the overall-stain (`tissue`) signal did not; `auto`
kept the nuclear fit and lowered the grade to CHECK because the two fits disagree. The hand alignment is itself a fit
between two different sections, so part of the distance is the difference between the sections.

## Does the grade catch a wrong fit?

`benchmarks/run_qc_stress.py` moves the alignment 10x published on purpose and grades the moved transform as a transform
given to the package (`align_image(init_matrix=..., refine=False)`): the image checks run (tissue overlap, nuclear overlap
on a same section, scale), the keypoint checks of an automatic fit do not. Whole table: `benchmarks/results/qc_stress.csv`.

| data | moved by | true distance, median (µm) | QC | reasons | tissue overlap | signal overlap |
|---|---|---|---|---|---|---|
| mouse_brain | none | 0 | PASS |  | 1.00 | 0.48 |
| mouse_brain | shift 5 um | 5 | PASS |  | 1.00 | 0.47 |
| mouse_brain | shift 20 um | 20 | CHECK | nuclei of the two images do not coincide (overlap 0.30, chance is about 0.25) | 1.00 | 0.30 |
| mouse_brain | shift 50 um | 50 | CHECK | nuclei of the two images do not coincide (overlap 0.29, chance is about 0.25) | 1.00 | 0.29 |
| mouse_brain | shift 100 um | 100 | CHECK | nuclei of the two images do not coincide (overlap 0.28, chance is about 0.25) | 1.00 | 0.28 |
| mouse_brain | shift 300 um | 300 | CHECK | nuclei of the two images do not coincide (overlap 0.27, chance is about 0.25) | 0.99 | 0.27 |
| mouse_brain | shift 1000 um | 1000 | FAIL | low tissue overlap; nuclei of the two images do not coincide (overlap 0.27, chance is about 0.25) | 0.89 | 0.27 |
| mouse_brain | turn 1 deg | 38 | CHECK | nuclei of the two images do not coincide (overlap 0.30, chance is about 0.25) | 1.00 | 0.30 |
| mouse_brain | turn 3 deg | 113 | CHECK | nuclei of the two images do not coincide (overlap 0.28, chance is about 0.25) | 0.99 | 0.28 |
| mouse_brain | turn 10 deg | 376 | CHECK | nuclei of the two images do not coincide (overlap 0.26, chance is about 0.25) | 0.97 | 0.26 |
| human_pancreas | none | 0 | PASS |  | 0.92 | 0.80 |
| human_pancreas | shift 5 um | 5 | PASS |  | 0.92 | 0.72 |
| human_pancreas | shift 20 um | 20 | PASS |  | 0.91 | 0.50 |
| human_pancreas | shift 50 um | 50 | PASS |  | 0.90 | 0.45 |
| human_pancreas | shift 100 um | 100 | CHECK | low tissue overlap | 0.90 | 0.42 |
| human_pancreas | shift 300 um | 300 | FAIL | low tissue overlap; nuclei of the two images do not coincide (overlap 0.37, chance is about 0.25) | 0.89 | 0.37 |
| human_pancreas | shift 1000 um | 1000 | FAIL | low tissue overlap; nuclei of the two images do not coincide (overlap 0.31, chance is about 0.25) | 0.87 | 0.31 |
| human_pancreas | turn 1 deg | 30 | PASS |  | 0.91 | 0.48 |
| human_pancreas | turn 3 deg | 89 | PASS |  | 0.90 | 0.42 |
| human_pancreas | turn 10 deg | 296 | CHECK | nuclei of the two images do not coincide (overlap 0.36, chance is about 0.25) | 0.90 | 0.36 |
| human_pancreatic_cancer | none | 0 | PASS |  | 1.00 | 0.77 |
| human_pancreatic_cancer | shift 5 um | 5 | PASS |  | 1.00 | 0.70 |
| human_pancreatic_cancer | shift 20 um | 20 | PASS |  | 1.00 | 0.55 |
| human_pancreatic_cancer | shift 50 um | 50 | PASS |  | 1.00 | 0.52 |
| human_pancreatic_cancer | shift 100 um | 100 | PASS |  | 1.00 | 0.50 |
| human_pancreatic_cancer | shift 300 um | 300 | PASS |  | 0.98 | 0.47 |
| human_pancreatic_cancer | shift 1000 um | 1000 | PASS |  | 0.91 | 0.42 |
| human_pancreatic_cancer | turn 1 deg | 39 | PASS |  | 1.00 | 0.52 |
| human_pancreatic_cancer | turn 3 deg | 117 | PASS |  | 0.99 | 0.47 |
| human_pancreatic_cancer | turn 10 deg | 389 | PASS |  | 0.91 | 0.39 |
| human_breast_cancer | none | 0 | PASS |  | 0.97 | 0.79 |
| human_breast_cancer | shift 5 um | 5 | PASS |  | 0.97 | 0.70 |
| human_breast_cancer | shift 20 um | 20 | PASS |  | 0.97 | 0.49 |
| human_breast_cancer | shift 50 um | 50 | PASS |  | 0.96 | 0.45 |
| human_breast_cancer | shift 100 um | 100 | PASS |  | 0.95 | 0.42 |
| human_breast_cancer | shift 300 um | 300 | CHECK | nuclei of the two images do not coincide (overlap 0.37, chance is about 0.25) | 0.94 | 0.37 |
| human_breast_cancer | shift 1000 um | 1000 | CHECK | nuclei of the two images do not coincide (overlap 0.32, chance is about 0.25) | 0.91 | 0.32 |
| human_breast_cancer | turn 1 deg | 40 | PASS |  | 0.96 | 0.46 |
| human_breast_cancer | turn 3 deg | 121 | PASS |  | 0.94 | 0.41 |
| human_breast_cancer | turn 10 deg | 404 | CHECK | nuclei of the two images do not coincide (overlap 0.35, chance is about 0.25) | 0.91 | 0.35 |

Crops (12 public 1.5 mm crops), PASS / CHECK / FAIL:

| moved by | grades |
|---|---|
| none | 12 / 0 / 0 |
| shift 5 um | 12 / 0 / 0 |
| shift 20 um | 3 / 9 / 0 |
| shift 50 um | 2 / 10 / 0 |
| shift 100 um | 0 / 12 / 0 |
| shift 300 um | 0 / 12 / 0 |
| shift 1000 um | 0 / 9 / 3 |
| turn 1 deg | 9 / 3 / 0 |
| turn 3 deg | 3 / 9 / 0 |
| turn 10 deg | 1 / 11 / 0 |

On whole sections the image checks are weak: the nuclear-overlap measure stays high when dense tissue is shifted onto
dense tissue, and the tissue outline hardly changes for shifts below a millimetre. On crops a shift of 20 µm or more is
usually flagged. A turn about the centre of the image moves points more the further they are from it, so the distance in
the table is a median over the image.

## Panels

Same section: Xenium DAPI; post-Xenium H&E; overlay of Xenium DAPI (magenta) and H&E nuclei (green). Rows: as scanned;
after alignment; centre 300 µm after alignment. In the "before" overlay the H&E is only rescaled and centred, not turned.
Neighbouring section: Xenium DAPI and the neighbouring-section H&E; rows: placed by the reference (breast) or by this
package (colorectal), placed by this package, and the centre 300 µm.

### public_mouse_brain_r1

![public mouse brain r1](img/cases/public_mouse_brain_r1.jpg)

### public_mouse_brain_r2

![public mouse brain r2](img/cases/public_mouse_brain_r2.jpg)

### public_mouse_brain_r3

![public mouse brain r3](img/cases/public_mouse_brain_r3.jpg)

### public_human_pancreas_r1

![public human pancreas r1](img/cases/public_human_pancreas_r1.jpg)

### public_human_pancreas_r2

![public human pancreas r2](img/cases/public_human_pancreas_r2.jpg)

### public_human_pancreas_r3

![public human pancreas r3](img/cases/public_human_pancreas_r3.jpg)

### public_human_pancreatic_cancer_r1

![public human pancreatic cancer r1](img/cases/public_human_pancreatic_cancer_r1.jpg)

### public_human_pancreatic_cancer_r2

![public human pancreatic cancer r2](img/cases/public_human_pancreatic_cancer_r2.jpg)

### public_human_pancreatic_cancer_r3

![public human pancreatic cancer r3](img/cases/public_human_pancreatic_cancer_r3.jpg)

### public_human_breast_cancer_r1

![public human breast cancer r1](img/cases/public_human_breast_cancer_r1.jpg)

### public_human_breast_cancer_r2

![public human breast cancer r2](img/cases/public_human_breast_cancer_r2.jpg)

### public_human_breast_cancer_r3

![public human breast cancer r3](img/cases/public_human_breast_cancer_r3.jpg)

### public_serial_human_breast_cancer_r1

![neighbouring section human breast cancer r1](img/cases/public_serial_human_breast_cancer_r1.jpg)

### public_serial_human_breast_cancer_r2

![neighbouring section human breast cancer r2](img/cases/public_serial_human_breast_cancer_r2.jpg)

### public_serial_human_breast_cancer_r3

![neighbouring section human breast cancer r3](img/cases/public_serial_human_breast_cancer_r3.jpg)

### public_serial_human_colon_cancer_p2_r1

![neighbouring section human colon cancer p2 r1](img/cases/public_serial_human_colon_cancer_p2_r1.jpg)

### public_serial_human_colon_cancer_p2_r2

![neighbouring section human colon cancer p2 r2](img/cases/public_serial_human_colon_cancer_p2_r2.jpg)

### public_serial_human_colon_cancer_p2_r3

![neighbouring section human colon cancer p2 r3](img/cases/public_serial_human_colon_cancer_p2_r3.jpg)
