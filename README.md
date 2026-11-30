# histology_align: align H&E and IF images to the DAPI image of an in situ run

[![tests](https://github.com/osamashiraz/histology_align/actions/workflows/tests.yml/badge.svg)](https://github.com/osamashiraz/histology_align/actions/workflows/tests.yml)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24663559.svg)](https://doi.org/10.5281/zenodo.24663559)

`histology_align` puts stained images into the pixel grid of an in situ transcriptomics run, so that what you see or draw on
the H&E or IF lands on the measured cells. The fixed image is the run's **DAPI image**; the moving images are OME-TIFFs:

| Image                         | Same tissue section as Xenium? | Evidence in this repository (public data only)                                                                                                                                                                     |
| ----------------------------- | ------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| H&E stained after the run     | yes                            | agrees with the alignment 10x published to 0.26–0.74 µm (median), on four public sections: sub-nucleus agreement, not an error bound                                                                               |
| IF stained after the run      | yes                            | agrees with the alignment 10x published to 0.35 and 0.53 µm (median), on two public sections                                                                                                                       |
| H&E of a neighbouring section | no                             | 13 µm (median; 53 µm at most) from a hand alignment 10x made between the two sections (one public pair); a second public pair (colorectal) has no reference and is shown as panels. Tissue level: the cells differ |
| IF of a neighbouring section  | no                             | same route on the IF's DAPI channel; not benchmarked: no public data set has an in situ run with an IF of a neighbouring section                                                                                   |

The references are fits 10x made, not ground truth; for the same section both use the nuclei, so an error they share would
not show. All public fits of the same section were graded PASS and none was wrong; a separate control that moves the
published alignment on purpose shows what the grade does catch ([Does the grade catch a wrong fit?](#does-the-grade-catch-a-wrong-fit)).
Every table and figure comes from public 10x data and can be rerun ([data and download links](#data-and-licence)).

It is built and tested on **10x Xenium**. The alignment itself needs only a DAPI OME-TIFF with its pixel size, so other in situ
platforms that provide one can be used by passing that file; this route is untested (see [Other platforms](#other-platforms)).

It needs no GPU, no Java and no GUI: numpy, scipy, pandas, OpenCV, scikit-image, tifffile and matplotlib. On a laptop a public
whole section (21–41 mm² of image) took 24–115 s and 11–18 GB of memory for the H&E of the same section, 2–6 min and
under 5 GB for the H&E of a neighbouring section (aligned at 4 µm/px, two signals tried), and a 1.5 mm crop about 4 s.
Every fit gets a QC grade (PASS / CHECK / FAIL) and a QC picture, and the transform is written in the formats of
**Xenium Explorer** and **QuPath**. The last step is a person: one QuPath project per sample holds the in situ stains and
every aligned image in the same pixel grid, so each fit can be confirmed by eye, and a doubtful one corrected by hand and
re-fitted.

![Graphical abstract: same section and neighbouring section](docs/img/graphical_abstract_breast_simple.png)

*What the package does, on a 1.5 mm region of the public 10x human breast cancer data set: the in situ DAPI, the H&E
stained on the same section after the run, and the H&E of a neighbouring section, all put into one pixel grid. Longer
version with the steps of the method: [breast cancer](docs/img/graphical_abstract_breast.png); the same figure for another
public section: [human pancreatic cancer](docs/img/graphical_abstract_public_pancreatic_cancer.png). Drawn by
`docs/make_graphical_abstract.py` from public data.*

![A neighbouring-section H&E aligned to the Xenium DAPI image](docs/img/cases/public_serial_human_breast_cancer_r2.jpg)

*The H&E of a neighbouring section (public 10x breast cancer), aligned from nothing to the Xenium DAPI image. Top: placed
by the hand alignment 10x made in Xenium Explorer. Middle and bottom: placed by this package. The structures (ducts,
tumour nests, fat, vessels) fall in the same place; the cells are other cells.*

## Case studies (public data)

Click a tissue to open it. Each panel shows a 1.5 mm region cut from both images **as downloaded** and aligned from
nothing. Same section, left to right: Xenium DAPI; the H&E; the overlay of Xenium DAPI (magenta) and the H&E nuclei
(green). Rows: as scanned (only rescaled and centred); after alignment; the centre 300 µm. "Distance" is the median
distance to the alignment 10x published (a fit by 10x, not ground truth). Numbers come from
[`benchmarks/results/`](benchmarks/results); how they were measured: [Accuracy and time](#accuracy-and-time).

<details>
<summary><b>Human pancreas, adenocarcinoma</b> (FFPE): same-section H&E</summary>

Whole section: 24 s, PASS, 0.74 µm from the published alignment. Regions 1 and 3 were chosen by eye on ducts and
glands in stroma; region 2 was placed automatically.

| Region | Time | QC | Distance | Nuclear shift left: crop fit / published 10x |
|---|---|---|---|---|
| r1 | 4.7 s | PASS | 0.62 µm | 0.25 / 0.58 µm |
| r2 | 4.5 s | PASS | 0.48 µm | 0.16 / 0.51 µm |
| r3 | 4.6 s | PASS | 0.65 µm | 0.15 / 0.60 µm |

![human pancreas r1](docs/img/cases/public_human_pancreas_r1.jpg)
![human pancreas r2](docs/img/cases/public_human_pancreas_r2.jpg)
![human pancreas r3](docs/img/cases/public_human_pancreas_r3.jpg)

</details>

<details>
<summary><b>Human pancreatic cancer</b> (FFPE): same-section H&E and IF</summary>

Whole section, H&E: 44 s, PASS, 0.26 µm from the published alignment. IF stained on the same section (aligned on its
DAPI channel): 24 s, PASS, 0.35 µm. The three regions were placed automatically. Longer figure with the steps of the
method: [graphical abstract, pancreatic cancer](docs/img/graphical_abstract_public_pancreatic_cancer.png).

| Region | Time | QC | Distance | Nuclear shift left: crop fit / published 10x |
|---|---|---|---|---|
| r1 | 3.6 s | PASS | 0.55 µm | 0.40 / 0.57 µm |
| r2 | 3.5 s | PASS | 0.46 µm | 0.13 / 0.55 µm |
| r3 | 3.6 s | PASS | 0.44 µm | 0.25 / 0.45 µm |

![human pancreatic cancer r1](docs/img/cases/public_human_pancreatic_cancer_r1.jpg)
![human pancreatic cancer r2](docs/img/cases/public_human_pancreatic_cancer_r2.jpg)
![human pancreatic cancer r3](docs/img/cases/public_human_pancreatic_cancer_r3.jpg)

</details>

<details>
<summary><b>Human breast cancer</b> (FFPE): same-section H&E and IF, and the H&E of a serial section</summary>

Same section, whole section: H&E 115 s, PASS, 0.70 µm; IF (DAPI channel, pixel size corrected to 0.7387 µm/px) 48 s,
PASS, 0.53 µm. With the pixel size stated in the IF file (0.2125 µm/px, wrong) the fit is graded FAIL.

| Region | Time | QC | Distance | Nuclear shift left: crop fit / published 10x |
|---|---|---|---|---|
| r1 | 3.7 s | PASS | 0.85 µm | 0.65 / 0.96 µm |
| r2 | 3.8 s | PASS | 0.85 µm | 0.71 / 0.99 µm |
| r3 | 3.6 s | PASS | 0.79 µm | 0.67 / 1.03 µm |

![human breast cancer r1](docs/img/cases/public_human_breast_cancer_r1.jpg)
![human breast cancer r2](docs/img/cases/public_human_breast_cancer_r2.jpg)
![human breast cancer r3](docs/img/cases/public_human_breast_cancer_r3.jpg)

**Serial section** (Visium CytAssist H&E), aligned as a whole section with `signal="dapi"`: 3.7 min, PASS, 12.9 µm
(median) from the hand alignment 10x made. Rows: placed by that hand alignment; placed by this package; the centre
300 µm. The cells are other cells; compare structures.

![serial breast cancer r1](docs/img/cases/public_serial_human_breast_cancer_r1.jpg)
![serial breast cancer r3](docs/img/cases/public_serial_human_breast_cancer_r3.jpg)

</details>

<details>
<summary><b>Human colorectal cancer P2</b> (FFPE): H&E of an adjacent section (Visium HD)</summary>

Aligned as a whole section with `signal="dapi"`: 2.3 min, PASS. There is no published reference for this pair; judge
the panels. Left: Xenium DAPI; right: the adjacent-section H&E. Rows: placed by this package; the same with the zoomed
area marked; the centre 300 µm.

![colorectal cancer P2 r1](docs/img/cases/public_serial_human_colon_cancer_p2_r1.jpg)
![colorectal cancer P2 r2](docs/img/cases/public_serial_human_colon_cancer_p2_r2.jpg)
![colorectal cancer P2 r3](docs/img/cases/public_serial_human_colon_cancer_p2_r3.jpg)

</details>

<details>
<summary><b>Mouse brain</b> (fresh frozen): same-section H&E</summary>

Whole section: 28 s, PASS, 0.27 µm from the published alignment. Regions 1 and 3 were chosen by eye (region 1 on the
hippocampus); region 2 was placed automatically.

| Region | Time | QC | Distance | Nuclear shift left: crop fit / published 10x |
|---|---|---|---|---|
| r1 | 4.5 s | PASS | 0.48 µm | 0.17 / 0.47 µm |
| r2 | 4.6 s | PASS | 0.53 µm | 0.22 / 0.53 µm |
| r3 | 4.6 s | PASS | 0.58 µm | 0.23 / 0.51 µm |

![mouse brain r1](docs/img/cases/public_mouse_brain_r1.jpg)
![mouse brain r2](docs/img/cases/public_mouse_brain_r2.jpg)
![mouse brain r3](docs/img/cases/public_mouse_brain_r3.jpg)

</details>

## Why this package

I wrote this to align a cohort of whole-slide images (H&E of the Xenium section, and IF of neighbouring sections) to
their Xenium runs.
Placing keypoints by hand in Xenium Explorer has to be repeated for every image. This
package does the same job without clicking, grades its own result, and writes keypoints in the format of Xenium Explorer,
so the hand work is only needed for the fits that are flagged.

## The idea in plain words

- **Fixed and moving image**: the Xenium DAPI image stays where it is (fixed); the H&E or IF is the moving image.
- **Nuclear signal**: both images are turned into "where are the nuclei". For H&E this is the haematoxylin stain, separated
  from eosin by colour deconvolution; a grey H&E would have dark nuclei and bright DAPI would not match it.
- **Coarse to fine**: (1) try every rotation and the mirror image at low resolution, (2) match image features at medium
  resolution, (3) match up to 49 small tiles at high resolution (up to 36 for a serial section). Each matched tile gives a **keypoint** pair.
- **Transform**: one similarity transform per image (shift, rotation, one scale, optional mirror), fitted to the keypoints.
  This is the model Xenium Explorer uses. Serial sections get an affine transform.
- **Tissue signal (neighbouring sections)**: a serial section is not aligned on DAPI alone. Its nuclei are different
  cells, so at the 4 µm/px used for serial sections DAPI is only a map of nuclear density. `signal="auto"` runs two
  complete fits and keeps one:
  - `dapi`: Xenium DAPI against the DAPI channel of the IF;
  - `tissue`: the mean of all Xenium morphology channels (passed with `fixed_extra_paths`) against the mean of all
    channels of the IF, each scaled to 0–1 and smoothed at about 8 µm (tissue outline, ducts, vessels, stroma). With the
    Xenium multimodal cell segmentation stains these are DAPI, a boundary stain (ATP1A1/CD45/E-cadherin), an interior
    RNA stain (18S rRNA, cytoplasmic) and an interior protein stain (alphaSMA/vimentin); the set depends on the kit and
    software version. A bright channel, or autofluorescence (red blood cells, collagen, lipofuscin), weighs on this
    signal; it is a map of tissue architecture, not of any one stain.

  It keeps the fit with the better QC grade, then the lower keypoint residual, then the higher tissue overlap. If the two fits
  disagree by more than 50 µm (10 µm for a same-section image), a PASS is lowered to CHECK. Limits: the `tissue` signal averages the stains, it does not pair matching ones
  (for example an epithelial stain with an epithelial stain), and the keypoint residuals of the two fits are not
  strictly comparable. Without `fixed_extra_paths` the `tissue` fit sees only the Xenium DAPI.
- **QC grade**: each check that fails is a reason. The checks: too few keypoints; most matched tiles disagree with the
  fit; the tissue of one image does not lie on the tissue of the other (tissue overlap); on a same section, the nuclei of
  the two images do not coincide; the scale differs from the pixel-size ratio; an affine fit is strongly stretched or
  sheared; the moving pixel size had to be estimated; the rotation is ambiguous. No reason = PASS. Three or more reasons,
  or two reasons of which one is "few keypoints" or "low tissue overlap", = FAIL. Otherwise CHECK. Serial sections use looser limits.
  CHECK and FAIL mean "look at the QC picture"; they are warnings, not measurements of error. The record also holds
  the residual of every matched tile, including those the fit rejected (90th percentile and maximum), which shows when
  a part of the tissue is off although the grade is PASS.

## Install

```bash
pip install git+https://github.com/osamashiraz/histology_align.git
```

Python >= 3.10. A fresh environment is the safest:

```bash
conda create -n histology_align python=3.12 pip -y
conda activate histology_align
pip install git+https://github.com/osamashiraz/histology_align.git
histology-align demo demo_out          # writes a small synthetic data set and aligns it (about 10 s)
```

To work on the code or rerun the tests and examples:

```bash
git clone https://github.com/osamashiraz/histology_align.git
cd histology_align
pip install -e ".[dev,notebooks]"   # + pytest; nbconvert for the notebooks
pytest -q tests                # 32 tests on synthetic images, about 20 s
```

## Quick start

One image:

```python
import histology_align as ha

fixed, px = ha.find_xenium_dapi("path/to/xenium_output")            # DAPI image and pixel size (0.2125 µm)
res = ha.align_image(fixed, px, "post_xenium_HE.ome.tif", signal="dapi")
print(res["qc"]["status"], res["qc"]["reasons"])                    # PASS / CHECK / FAIL and why
ha.write_outputs(res, "out", "sample1_he")                          # Explorer and QuPath files + QC picture + JSON
ha.write_registered_ome_tiff(res, "out/sample1_he_registered.ome.tif")   # the H&E in the Xenium pixel grid
```

A serial-section IF, where channel "DAPI" holds the nuclei:

```python
res = ha.align_image(fixed, px, "serial_IF.ome.tif", moving_channel="DAPI", serial=True, signal="auto",
                     fixed_extra_paths=ha.find_xenium_channels("path/to/xenium_output"))
```

Many samples, from a sample sheet (`sample_id, xenium_dir, he_path, if_path, if_dapi_channel, serial_if_path,
serial_if_dapi_channel`; empty cells are skipped; an IF with an empty channel cell is read from its first channel):

```bash
histology-align align samples.csv --out alignment_out --write-registered
```

### What is written

| File                                                                         | For                                                                                                                        |
| ---------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------- |
| `<name>_imagealignment.csv`, `<name>_keypoints.csv`                          | Xenium Explorer (matrix; keypoints keep "Adjust keypoints" available)                                                      |
| `<name>_landmarks_*_qupath.geojson`, `<name>_affine_moving_to_xenium_px.txt` | QuPath                                                                                                                     |
| `<name>_transform.json`                                                      | every matrix with its units, parameters, QC values, software versions                                                      |
| `<name>_qc_overlay.png`                                                      | overlay, checkerboard and a zoom, to judge the fit by eye                                                                  |
| `<name>_registered.ome.tif` (optional)                                       | the image in the Xenium pixel grid; opens in QuPath (tested); meant for Xenium Explorer with "skip alignment" (not tested) |

**The registered image is resampled.** It is the moving image warped with bilinear interpolation into the Xenium pixel
grid (0.2125 µm/px): a 20x IF at 0.86 µm/px is upsampled about 4-fold, a finer image is downsampled, and a turn blurs a
little. The data type is kept and intensities are not rescaled, but pixel values are interpolated, and outside the moving
image a fluorescence channel is 0 (an H&E white), which cannot be told apart from a real 0. Use it to look and to annotate.
To measure intensities, areas or colocalisation, measure on the original image, carrying regions over with the saved
transform (`*_transform.json` holds it in both directions).

The Xenium Explorer matrix maps pixels of the added image to pixels of the in situ image, and keypoints are in pixels of
each image. Explorer does not document this; the matrices 10x published with the public data sets below fit this direction
(versions before 0.4.0 wrote the inverse matrix by default). `ha.calibrate_xe_conventions(matrix_csv, keypoints_csv)`
checks it on an alignment made with your own Explorer version, and stops with an error if the two files do not fit together.

### Last step: review every alignment in QuPath

The QC grade is a global check; it does not say that nuclei land on nuclei everywhere. An alignment is finished when a
person (for tissue work, ideally a pathologist) has looked at it and accepted it, or corrected it
([After a hand correction](#after-a-hand-correction)). To look, build one QuPath project per sample:

```bash
histology-align align samples.csv --out alignment_out --write-registered
histology-align qupath alignment_out                  # projects in alignment_out/qupath_projects/<sample_id>/
```

Each project holds the in situ image with all its stains and every aligned image of that sample (H&E, IF, serial-section
IF). For a Xenium output folder the in situ image opens with its stains (for the multimodal kit: DAPI, boundary, 18S,
interior protein); when the stains are separate files they are added as separate images. All of them are in the pixel
grid of the in situ DAPI image, so the same coordinates are the same place in every image, and an annotation drawn on one
can be copied to the others unchanged. The QC grade is in the image name (`he | sample1 | align PASS`), and the reasons
and keypoint residual are in the image description. Images are linked, not copied.

**A record of the review.** `qupath_projects/review_log.csv` has one row per aligned image (sample, image, grade,
reasons) and empty columns `reviewer`, `date`, `decision` (accepted / corrected / rejected) and `notes`. Running the
builder again adds rows for new images and never changes rows already there.

**A suggested check** (adapt it to your study): for each image, compare the aligned image with the in situ DAPI at 50–100
µm field width in the centre, near each edge, and around every fold, tear or gap; same-section images should put nuclei on
nuclei (within about one nucleus diameter if the work is per cell); a neighbouring section should put the same structures
(ducts, vessels, tissue border) on each other. Write the decision in the review log. If tissue regions are to be called
on the H&E without knowledge of the expression data, do the annotation before the in situ results are shown.

Fluorescence channels are named and coloured the same way in the in situ image and in every aligned IF: nuclei blue,
boundary and epithelial stains red, 18S yellow, interior protein green. The colour is chosen from the channel name (also
from common filter names such as FITC or Cy5). Colours and brightness settings are display only: they never change pixel
values. To show stain names instead of filter names, or to use other colours (for example a colour-blind-safe set):

```bash
histology-align qupath alignment_out --channels channels.json
# a triplex IF with filter names, shown as DAPI / VIM / CK19:
# {"names": {"FITC": "VIM", "R-B": "CK19"}, "colors": {"DAPI": "blue", "VIM": "green", "CK19": "magenta"}}
```

In Python: `ha.make_qupath_projects("alignment_out", channel_names={...}, channel_colors={...})`. Running it again
re-applies names and colours to existing projects and keeps their annotations.

A neighbouring section gets an affine matrix; Xenium Explorer's keypoint model is a similarity and may not reproduce it, so
review and correct such fits with the QuPath files.

It needs [QuPath](https://qupath.github.io) installed (written for 0.7; found on the PATH, in the usual install places, or
give `--qupath` / set `QUPATH`). It is safe to run again: images already in a project are kept with their annotations. Close
QuPath first. Tested on macOS with QuPath 0.7.0, on crops and on whole sections.

### After a hand correction

Edit the keypoints in Xenium Explorer (format `"xe"`) or the two point files in QuPath (format `"qupath"`), then:

```python
lm = ha.load_landmark_pairs("edited_keypoints.csv", "xe", fixed_px_um=px, moving_px_um=0.2373)
M = ha.refit_from_landmarks("edited_keypoints.csv", "xe", fixed_px_um=px, moving_px_um=0.2373)
ha.rewrite_after_refit("out/sample1_he_transform.json", M, landmarks=lm)
```

`rewrite_after_refit` writes every output again for the new matrix: the Explorer and QuPath files, the record with a QC
computed for the new fit, the QC picture, and the registered image if there was one. A similarity needs two landmark pairs
(three or more to detect a mirrored image), an affine fit three. The QuPath format is tested on files written by this
package, not on an export made in the QuPath window.

### Other platforms

Give the DAPI image itself instead of a Xenium output folder. Nothing else changes; the Xenium Explorer files are still written
but are only useful for Xenium.

```python
res = ha.align_image("run_DAPI.ome.tif", 0.12, "HE.ome.tif", signal="dapi")     # 0.12 = µm per pixel of the DAPI image
```

In a sample sheet use the columns `dapi_path`, and optionally `dapi_pixel_size_um` and `dapi_extra_paths`, in place of
`xenium_dir`. This has been run on synthetic images only, not on data from another platform. The DAPI image must be one
stitched image with its pixel size; per-field coordinate systems (for example field-of-view stitching) are not handled.

Other options: start from your own landmarks (`init_landmarks=`), align each tissue piece separately when a fragment moved
during staining (`segment_tissue_pieces`, `align_pieces`), and an optional napari viewer for picking or checking landmarks.

## What you get

- **`align_image(fixed, fixed_px_um, moving, ...)`** — one image. `signal=` `"dapi"` (nuclei), `"tissue"` (smoothed overall
  stain), `"hybrid"` or `"auto"`; `serial=True` for a neighbouring section; `moving_channel=` name or index of the nuclear
  channel of an IF; `init_landmarks=` to start from your own points. Returns the 3 x 3 matrix (moving pixels to DAPI pixels),
  the keypoints and the QC values.
- **`write_outputs`**, **`write_registered_ome_tiff`** — the files listed above.
- **`run_batch(sample_sheet, out_root)`** and the `histology-align align` command — every image of a sample sheet, with a QC
  summary table. A failure of one image or one sample is recorded and does not stop the batch; the command then exits with code 1.
- **`make_qupath_projects(out_root)`** and the `histology-align qupath` command — one QuPath project per sample with the
  in situ image and every aligned image, to check each alignment by eye, and `review_log.csv` to record the decisions.
- **`calibrate_xe_conventions`**, **`refit_from_landmarks`**, **`rewrite_after_refit`** — the round trip with Xenium Explorer.
- **`segment_tissue_pieces`**, **`align_pieces`**, **`write_registered_ome_tiff_pieces`** — one fit per tissue piece.
- **`crop_case`**, **`warp_to_fixed`**, **`local_residuals`**, **`side_by_side`** — cut a region out of two unaligned whole-slide
  images as a small test case, measure the shift left in 100 µm tiles, and draw before / after panels.
- **`make_synthetic_set`** — synthetic images with known transforms, used by the tests and the demo.

Examples as executed notebooks: [docs/examples.md](docs/examples.md).

## Accuracy and time

Measured on a MacBook Pro (Apple M3 Pro, 12 cores, 36 GB), one process, images on an external SSD, single runs. Scripts
and tables: [`benchmarks/`](benchmarks/README.md); every panel: [docs/benchmarks.md](docs/benchmarks.md). All data are
public 10x Genomics data sets (CC BY 4.0, [Data and licence](#data-and-licence)).

### Same section: four public sections

Each data set comes with a post-Xenium H&E and the alignment matrix 10x published for it; two also have an IF stained on
the same section after the run. The published matrices were not made with this package, so they are an independent
reference — but they are fits made by 10x, not ground truth.

```bash
python examples/data/download_public.py mouse_brain                # about 3 GB
python examples/data/download_public.py human_pancreas             # about 2.6 GB
python examples/data/download_public.py human_pancreatic_cancer    # about 12 GB (H&E 4 GB, IF 7.5 GB)
python examples/data/download_public.py human_breast_cancer        # about 4 GB (also the neighbouring-section H&E)
python benchmarks/run_public.py examples/data/mouse_brain
python benchmarks/run_public.py examples/data/human_pancreas --name human_pancreas
python benchmarks/run_public.py examples/data/human_pancreatic_cancer --name human_pancreatic_cancer
python benchmarks/run_public.py examples/data/human_breast_cancer --name human_breast_cancer
python benchmarks/run_public_if.py examples/data/human_pancreatic_cancer
python benchmarks/run_public_if.py examples/data/human_breast_cancer --name human_breast_cancer --moving-px-um 0.7387
```

| Data set                                             | Image area (mm²) | Align time | Peak memory | Distance to the published 10x alignment | QC grade | Three 1.5 mm crops: distance; grades |
| ---------------------------------------------------- | ---------------- | ---------- | ----------- | --------------------------------------- | -------- | ------------------------------------ |
| Mouse brain (fresh frozen; H&E)                      | 37               | 28 s       | 11 GB       | median 0.27 µm, max 0.50 µm             | PASS     | 0.48–0.58 µm; 3 PASS                 |
| Human pancreas, adenocarcinoma (FFPE; H&E)           | 21               | 24 s       | 13 GB       | median 0.74 µm, max 1.34 µm             | PASS     | 0.48–0.65 µm; 3 PASS                 |
| Human pancreatic cancer (FFPE; H&E)                  | 30               | 44 s       | 14 GB       | median 0.26 µm, max 0.46 µm             | PASS     | 0.44–0.55 µm; 3 PASS                 |
| Human breast cancer (FFPE; H&E)                      | 41               | 115 s      | 18 GB       | median 0.70 µm, max 1.00 µm             | PASS     | 0.79–0.85 µm; 3 PASS                 |
| Human pancreatic cancer (FFPE; **IF**, DAPI channel) | 30               | 24 s       | 8 GB        | median 0.35 µm, max 0.80 µm             | PASS     | not run                              |
| Human breast cancer (FFPE; **IF**, DAPI channel)     | 41               | 48 s       | 12 GB       | median 0.53 µm, max 1.08 µm             | PASS     | not run                              |

- **Distance** = median (and maximum) distance between where the two transforms put the same point, on a 9 x 9 grid over
  the central 80 % of the image (empty glass included). It measures agreement with the fit 10x made, not error.
- A 1.5 mm crop is cut from both images **as downloaded** (the H&E keeps its own rotation and pixel size) and aligned from
  nothing; a crop takes 3.5–4.7 s. Regions with clear structures (glands, ducts, the hippocampus) were chosen by eye
  on overviews of the sections (`--centers-um`); the rest were placed automatically.
- **Nuclear shift left** inside each crop, in 100 µm tiles: 0.13–0.71 µm with a fit of the crop alone, 0.24–1.01 µm with
  the whole-section fit, 0.45–1.03 µm with the published alignment. This uses the signal the aligner optimises, so it
  favours this package's own fits; it is not an independent truth, and differences below about 0.5 µm should not be read.
- **A wrong pixel size in the file.** The breast cancer IF states 0.2125 µm/px; its 10x matrix and its extent show 0.739.
  With the stated size the fit fails and is graded FAIL ("few keypoints; nuclei of the two images do not coincide"); with
  the right size (`moving_px_um=0.7387`) it is the row above. Check the pixel size of every image.
- The breast H&E (0.36 µm/px, 41 mm²) took longer than the others. Time and memory varied between runs of the same image.
- Version 0.3.0 was 0.55 µm from the published alignment on the mouse brain; the difference is the pixel-centre error
  fixed in 0.4.0 ([CHANGES](CHANGES.md)).

![Accuracy on the public sections](docs/img/accuracy.png)

![Time](docs/img/time.png)

### Neighbouring section: two public pairs

10x released two data sets in which an H&E of a **neighbouring** section (made for Visium) sits next to a Xenium run:
human breast cancer (Visium CytAssist, serial section) and human colorectal cancer P2 (Visium HD, adjacent section). For
the breast pair, 10x placed keypoints by hand in Xenium Explorer between the Xenium DAPI image and the Visium H&E and
published the matrix with the paper's code; it is the reference here. The neighbouring-section H&E is aligned as a whole
section, from nothing (`serial=True`).

```bash
python examples/data/download_public.py human_colon_cancer_p2      # about 15 GB (Visium HD H&E 11 GB)
python -c "import histology_align as ha; ha.pyramid_copy('examples/data/human_colon_cancer_p2/serial_he_image.btf', 'examples/data/human_colon_cancer_p2/serial_he_image_pyramid.ome.tif')"
python benchmarks/run_public_serial.py examples/data/human_breast_cancer
python benchmarks/run_public_serial.py examples/data/human_colon_cancer_p2 --name human_colon_cancer_p2 --moving serial_he_image_pyramid.ome.tif --no-reference --title "Public 10x human colorectal cancer P2"
```

| Pair                                   | Signal                | Time    | QC grade                                   | Distance to the hand alignment 10x made |
| -------------------------------------- | --------------------- | ------- | ------------------------------------------ | --------------------------------------- |
| Breast cancer, serial section          | `auto` (kept nuclei)  | 6.3 min | CHECK (the two signals disagree by 4.8 mm) | median 12.9 µm, max 52.7 µm             |
|                                        | `dapi` (nuclei)       | 3.7 min | PASS                                       | median 12.9 µm, max 52.7 µm             |
|                                        | `tissue` (all stains) | 3.5 min | CHECK (few keypoints)                      | median 4.9 mm (wrong)                   |
| Colorectal cancer P2, adjacent section | `auto` (kept nuclei)  | 4.7 min | CHECK (the two signals disagree by 4.7 mm) | no reference; panels                    |
|                                        | `dapi` (nuclei)       | 2.3 min | PASS                                       | no reference; panels                    |
|                                        | `tissue` (all stains) | 2.7 min | FAIL (few keypoints; low tissue overlap)   | wrong by eye                            |

- On both pairs the fit on nuclei found the neighbouring section and the fit on the overall stain (`tissue`) did not.
  `signal="auto"` kept the nuclear fit and lowered the grade to CHECK because the two fits disagree. For an H&E of a
  neighbouring section, `signal="dapi"` is the setting with evidence behind it; the `tissue` signal is meant for an IF,
  and was not tested on one here.
- 13 µm is about one to two cell diameters. The reference is itself a hand fit between two different sections, made with
  a projective transform; this package fits an affine one. Part of the 13 µm (and of the 53 µm maximum, near the edge of
  the tissue) is the difference between the sections, not an error of either fit.
- The colorectal Visium HD H&E (48,740 x 75,250 px, 11 GB) has no pyramid; `ha.pyramid_copy` writes a pyramidal copy
  first (40 s here). Panels: [docs/benchmarks.md](docs/benchmarks.md).

### Does the grade catch a wrong fit?

All public fits of the same section were right, so they cannot show whether the grade catches a wrong one.
`benchmarks/run_qc_stress.py` takes the alignment 10x published, moves it on purpose, and grades the moved transform as
the package grades a transform it is given (`align_image(init_matrix=..., refine=False)`, as after a hand correction).
This exercises the image checks (tissue overlap; on a same section, whether the nuclei coincide; scale). It does **not**
exercise the keypoint checks ("few keypoints", "most matched tiles disagree"), which protect automatic fits and are not
computed for a given transform.

| Moved by             | 12 public 1.5 mm crops: PASS / CHECK / FAIL | 4 public whole sections: PASS / CHECK / FAIL |
| -------------------- | ------------------------------------------- | -------------------------------------------- |
| nothing              | 12 / 0 / 0                                  | 4 / 0 / 0                                    |
| 5 µm                 | 12 / 0 / 0                                  | 4 / 0 / 0                                    |
| 20 µm                | 3 / 9 / 0                                   | 3 / 1 / 0                                    |
| 50 µm                | 2 / 10 / 0                                  | 3 / 1 / 0                                    |
| 100 µm               | 0 / 12 / 0                                  | 2 / 2 / 0                                    |
| 300 µm               | 0 / 12 / 0                                  | 1 / 2 / 1                                    |
| 1 mm                 | 0 / 9 / 3                                   | 1 / 1 / 2                                    |
| turned 1° / 3° / 10° | 9 / 3 / 0; 3 / 9 / 0; 1 / 11 / 0            | 3 / 1 / 0; 3 / 1 / 0; 1 / 3 / 0              |

On a 1.5 mm crop, a transform 20 µm or more off is usually flagged (CHECK), but rarely FAIL. On a whole section the image
checks are weak: a transform 1 mm off was still PASS on the pancreatic cancer section, and 100 µm off still PASS on the
breast cancer section, both with nuclei dense everywhere. So **a PASS for a given or hand-corrected transform says
little**, and a CHECK usually means "off by tens of µm or more", not "slightly off". Look at every fit.

### Using a neighbouring section

A neighbouring section holds other cells. After alignment, these carry over: tissue compartments and architecture (ducts,
lobules, stroma, vessels, necrosis, the tissue border), and the regional presence of a stain. These do not: single-cell
calls, rare cells, structures smaller than a cell or two, thin structures (capillaries, small nerves) and anything next to
a fold or gap. How far apart the sections were matters: the more sections between them, the more structures differ. Note
the distance for your data. A PASS grade on a neighbouring section says only that the fit is consistent with itself;
check it on a few structures you can recognise in both images, and record the offset you see. Align neighbouring sections
as whole sections: a small crop of one has little to hold on to ([notebook 3](docs/examples.md)).

## Before you run: known difficulties

These are expected from how the method works; most were not tested here.

- **Folds, tears, bubbles, debris, tissue lost after the run.** One transform per image is pulled toward the largest
  consistent part; folded or missing areas stay wrong. Check them in QuPath and note the area affected.
- **A fragment that moved** during staining or coverslipping: the fit follows the rest and the fragment is off, possibly
  with a PASS grade. Align each piece (`segment_tissue_pieces`, `align_pieces`); this route is not benchmarked.
- **Local stretching** of the section between the run and the later staining is not corrected; expect the largest misfit
  near the edges of the section and around tears.
- **Weak or uneven stains.** The H&E nuclear signal uses a fixed haematoxylin colour vector (Ruifrok & Johnston), with no
  estimate of the stain from the image; a pale, over-stained or unusually coloured H&E, a weak DAPI, pigment and
  autofluorescence all weaken the match. Each data set here came from one scanner.
- **Several sections or cores on one slide** (TMAs): the method expects one section per image pair. Crop each section (or
  the matching area of the in situ image) first.
- **Mirrored images** are found automatically; a mirrored H&E can also mean a scanning or export mistake upstream.
- **Memory** grows with image size and H&E resolution: 11–18 GB for the public whole H&E sections (21–41 mm²; up to 24 GB
  in another run of the same image). Plan for
  more on larger sections and run one image at a time on a 16 GB machine.
- **A wrong pixel size in the file** (it happens: see the breast cancer IF above) makes the fit fail. Check what each file
  states and pass `moving_px_um=` when it is wrong.
- **Very large images without a pyramid** (for example a Visium HD `.btf`): make a pyramidal copy with `ha.pyramid_copy`
  first; otherwise every step reads the whole image.

## Related tools

None of these was run or compared here, so this README makes no claim about how well they perform. The table records only
what each tool's README and main documentation page state (read on 2026-11-29); "not stated" means those pages do not say,
not that the tool cannot do it.

| | histology_align (this repository) | [VALIS](https://github.com/MathOnco/valis) | [wsireg](https://github.com/NHPatterson/wsireg) | [STalign](https://github.com/JEFworks-Lab/STalign) | [PHARAOH](https://github.com/yaosicong1999/PHARAOH) |
|---|---|---|---|---|---|
| Main use | H&E / IF to the Xenium DAPI image | series of whole-slide images | multi-modal whole-slide images (graph of modalities) | spatial transcriptomics sections to each other and to 3D atlases | in situ DAPI to the H&E of the same or an adjacent section |
| Input from the in situ run | the Xenium output folder (DAPI, other stains, pixel size from `experiment.xenium`) | images | images | cell x / y positions | the `morphology_focus` OME-TIFF |
| H&E to a DAPI image | yes (tested on public data) | not stated | fluorescence to brightfield example | not stated | yes |
| Neighbouring section | yes (two public pairs) | yes (serial slides) | not stated | yes | yes |
| Transform | similarity or affine, per image or per tissue piece | rigid and non-rigid | linear and non-linear | affine, then diffeomorphic (LDDMM) | affine or homography, optional local correction |
| Automatic grade per fit | PASS / CHECK / FAIL with reasons | error estimate | not stated | not stated | pass / fail quality gates, then manual alignment |
| Writes Xenium Explorer keypoints and matrix | yes (opening them in Explorer not yet tested) | not stated | not stated | not stated | writes a 3 x 3 matrix CSV; Explorer not mentioned |
| Builds QuPath review projects | yes, with a review log | outputs open in QuPath | outputs open in QuPath | not stated | not stated |
| Needs | numpy, OpenCV, scikit-image (no GPU, Java or elastix) | Java JDK and Maven; elastix optional | elastix (ITKElastix) | PyTorch; GPU optional | CPU only |
| Licence | MIT | MIT | MIT | GPL-3.0 | non-profit research only (Penn) |

**What, on that reading, only histology_align offers:**

- **The Xenium round trip.** It reads the Xenium output folder as written by the instrument (the DAPI image, the other
  morphology stains and the pixel size) and writes the result as Xenium Explorer keypoints and matrix, so a fit can be
  corrected by hand in Explorer and re-fitted. (The files follow the matrices 10x published; opening the written
  files in Explorer is not yet tested.)
- **A person-in-the-loop review step.** One QuPath project per sample with the in situ stains and every aligned image in
  the same pixel grid (tested in QuPath 0.7.0), and a `review_log.csv` that records each decision and is never
  overwritten.
- **A three-level grade with written reasons** (PASS / CHECK / FAIL: few keypoints, low tissue overlap, nuclei do not
  coincide, scale differs from the pixel-size ratio, ambiguous orientation, ...), checked on public data: it graded FAIL
  an IF whose file states a wrong pixel size, and it flagged transforms moved by 20 µm or more on 1.5 mm crops (it is
  weak on whole sections; see [Does the grade catch a wrong fit?](#does-the-grade-catch-a-wrong-fit)).
- **One package for the same section and a neighbouring one, H&E and IF**, with the evidence on public data in this
  repository: sub-micron agreement with 10x's published alignments on four same-section H&Es and two IFs, and 13 µm from
  a hand alignment on a serial-section H&E.
## Limitations

- One transform per image: local stretching, folds and tears are not corrected. Where cell-level overlay matters in a
  region, re-fit that region (a crop fit was tighter than the whole-section fit in all twelve public crops) and look at it.
- Neighbouring sections are aligned at tissue level only. Do not read single cells across them. The evidence is one public
  pair with a reference (13 µm from a hand alignment) and one without; an IF of a neighbouring section was not tested on
  real data, because no public data set has one. The `tissue` signal failed on both neighbouring-section H&Es.
- The QC grade is a heuristic. A PASS grade does not bound local error. On whole sections the image checks missed
  transforms that were moved by up to 1 mm ([the control above](#does-the-grade-catch-a-wrong-fit)); on 1.5 mm crops they
  flagged 20 µm and more. The keypoint checks that guard automatic fits were not put to the same test. Look at every
  fit in QuPath.
- The registered image is resampled (bilinear) into the in situ pixel grid; do not quantify on it.
- No independent per-nucleus measure (for example matched segmented nuclei) was made; the "nuclear shift left" uses the
  signal the aligner optimises, and no noise floor was measured.
- The public evidence is small: four sections for the same section (mouse brain, fresh frozen; human pancreas, pancreatic
  cancer and breast cancer, FFPE), twelve 1.5 mm crops chosen by hand, two same-section IFs, and two neighbouring-
  section H&Es. Each reference is a fit 10x made, not ground truth. The `hybrid` signal and the per-piece functions were
  not benchmarked.
- The matrix direction and keypoint units follow the matrices 10x published, but opening the written
  matrix, keypoints and registered image in Explorer is not tested in this repository. Serial sections get an affine matrix,
  which Explorer's keypoint model (similarity) may not reproduce.
- On images with a near-symmetric outline the rotation search can end 180° off. This happens on the synthetic serial test
  image, where it is graded CHECK ("ambiguous orientation").
- Tested on Xenium only, on macOS. Other in situ platforms were run on synthetic images only.
- Memory grows with the image: 11–24 GB for the public whole H&E sections (21–41 mm²) across runs; a large section needs more.
- The H&E nuclear signal uses one fixed pair of stain colours for every slide (the standard haematoxylin and eosin
  vectors of Ruifrok & Johnston), not colours estimated from each slide. It worked on the four H&E sources tested here;
  a pale, over-stained, faded or restained H&E may give a weaker nuclear signal, fewer matched tiles and a less reliable
  fit. Not tested.

## Future directions

Not done; listed so that users know what is missing and contributors know where help is useful.

- **Per-slide stain colours** (for example Macenko or Vahadane estimation) as an option for the H&E nuclear signal, checked
  against the fixed colours on the public sections.
- **An IF of a neighbouring section** on public data (none exists yet with an in situ run), and a measure of agreement
  on structures recognisable in both sections (for example duct or vessel outlines).
- **The `tissue` signal on an H&E of a neighbouring section**: it failed on both public pairs; find out why, or drop it
  from `auto` for H&E.
- **Keypoint checks for a given transform** (after a hand correction), so that the grade of a corrected fit does not rest on
  the image checks alone, which missed whole-section errors of up to 1 mm in the control above.
- **An independent per-nucleus measure**: nuclei segmented in both images and matched, with a measured noise floor.
- **A comparison with a general whole-slide registration tool** on the same public sections.
- **Tests of the file round trips**: opening the written files in Xenium Explorer, and reading points exported from the
  QuPath window.
- **A validity mask** with the registered image, so that "no data" can be told from a real 0.
- **Other in situ platforms** (one stitched DAPI image with its pixel size is all the method needs) on real data.

## How to cite

Shah O. S. (2026). *histology_align: alignment of H&E and IF images to the DAPI image of an in situ run* (version 0.4.1).
Zenodo. https://doi.org/10.5281/zenodo.24663559

This DOI always points to the latest version; version 0.4.1 itself is https://doi.org/10.5281/zenodo.24663560.
Code: https://github.com/osamashiraz/histology_align

GitHub shows a "Cite this repository" button from [`CITATION.cff`](CITATION.cff).

## References

Ruifrok A. C. & Johnston D. A. Quantification of histochemical staining by color deconvolution. *Anal. Quant. Cytol. Histol.*
23, 291–299 (2001) — haematoxylin separation. Umeyama S. Least-squares estimation of transformation parameters between two
point patterns. *IEEE Trans. Pattern Anal. Mach. Intell.* 13, 376–380 (1991) — similarity fit. Lowe D. G. Distinctive image
features from scale-invariant keypoints. *Int. J. Comput. Vis.* 60, 91–110 (2004) — SIFT. Fischler M. A. & Bolles R. C. Random
sample consensus. *Commun. ACM* 24, 381–395 (1981) — RANSAC.

## Data and licence

| Data set (name in the tables) | 10x page | Download |
|:--|:--|:--|
| mouse brain | [Xenium Prime 5K, fresh frozen mouse brain](https://www.10xgenomics.com/datasets/xenium-prime-fresh-frozen-mouse-brain) | `python examples/data/download_public.py mouse_brain` (about 3 GB) |
| human pancreas | [FFPE human pancreas, multimodal cell segmentation](https://www.10xgenomics.com/datasets/ffpe-human-pancreas-with-xenium-multimodal-cell-segmentation-1-standard) | `python examples/data/download_public.py human_pancreas` (about 2.6 GB) |
| human pancreatic cancer | [Pancreatic cancer, multi-tissue and cancer panel](https://www.10xgenomics.com/datasets/pancreatic-cancer-with-xenium-human-multi-tissue-and-cancer-panel-1-standard) | `python examples/data/download_public.py human_pancreatic_cancer` (about 12 GB) |
| human breast cancer | [FFPE human breast cancer](https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast) | `python examples/data/download_public.py human_breast_cancer` (about 4 GB) |
| human colorectal cancer P2 | [Xenium files](https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/), [Visium HD files](https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_P2/) | `python examples/data/download_public.py human_colon_cancer_p2` (about 15 GB) |

The script is [`examples/data/download_public.py`](examples/data/download_public.py); it writes to `examples/data/<name>/`.

The code is MIT licensed, see [LICENSE](LICENSE). Every figure and table is made from 10x Genomics data sets released
under CC BY 4.0 ("mouse brain", "human pancreas", "human pancreatic cancer", "human breast cancer", "human colorectal
cancer P2" in the tables):

- *Xenium Prime 5K, fresh frozen mouse brain* — https://www.10xgenomics.com/datasets/xenium-prime-fresh-frozen-mouse-brain
- *FFPE human pancreas with Xenium multimodal cell segmentation* —
  https://www.10xgenomics.com/datasets/ffpe-human-pancreas-with-xenium-multimodal-cell-segmentation-1-standard
- *Pancreatic cancer with Xenium human multi-tissue and cancer panel* —
  https://www.10xgenomics.com/datasets/pancreatic-cancer-with-xenium-human-multi-tissue-and-cancer-panel-1-standard
- *FFPE human breast cancer* (Xenium replicate 1, post-Xenium H&E and IF, and the Visium CytAssist H&E of a serial section;
  Janesick et al., Nat. Commun. 2023, https://doi.org/10.1038/s41467-023-43458-x) —
  https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast. The hand alignment between the Xenium
  image and the serial-section H&E is from https://github.com/10XGenomics/janesick_nature_comms_2023_companion (MIT
  licence, Copyright (c) 2020 10x Genomics).
- *Human colorectal cancer P2* (Xenium, and the Visium HD H&E of an adjacent section) — files under
  https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/ and
  https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_P2/
