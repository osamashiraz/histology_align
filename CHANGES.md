# Changes

## 0.4.3 (2026-11-29)

Figures only; no change to the code or outputs.

- The top graphical abstract now shows a tumour region of public 10x human pancreatic cancer (PDA): the post-Xenium H&E
  aligned into the Xenium DAPI grid, with the method steps and the QC grade. The earlier schematic was removed and the
  title line dropped from the figure.
- The pancreatic-cancer case study uses a tumour region annotated in QuPath (a GeoJSON of two polygons) as region 1, so the
  example shows PDA rather than only acini; regions 2 and 3 stay automatic.

## 0.4.2 (2026-11-29)

Documentation and figures only; the geometry, alignment and outputs are unchanged.

- The concept DOI is now in the README "How to cite" and in `CITATION.cff`.
- A table of the public 10x data sets, with their pages and one download command each.
- New schematic graphical abstract (illustrative; no data). The two-row data figure and the neighbouring-section panel were
  removed from the top of the README; the real worked examples stay in the case studies.
- Wording: "Every table and figure comes from public 10x data"; the QC-grade and reference claims were matched to what was
  tested; the title uses a colon. The wording is first person or neutral throughout.

## 0.4.1 (2026-11-29)

Fixes from an independent code review of 0.4.0 and from the new public benchmarks; each has a test (32 tests). Geometry and alignment are unchanged; every
public benchmark was re-run with this version.

- `crop_case` failed for RGB images with current tifffile versions (JPEG quality passed the old way). Fixed; the tests
  pass with the oldest and the newest supported libraries.
- Sample sheets: every cell is read as text, so a `sample_id` such as `007` keeps its zeros; duplicate `sample_id` rows
  are an error; a channel cell read as `1.0` means channel 1; `.CSV` and `.tsv` are recognised (`read_sample_sheet`).
- Two QC reasons contained "; ", the separator the `auto` signal splits on, so a grade could be counted from one reason
  too many (CHECK became FAIL). Fixed, with a test that no reason contains the separator.
- `align_image(signal="auto", init_matrix=...)` ignored the matrix. Fixed.
- In a multi-file OME set (one file per stain), each file now gets its own channel name, not the first one of the set.
- Pixel-size units: pm, Å and m are read; an unknown unit is no longer read as µm (the size is then estimated and flagged).
- JSON outputs are strict (NaN written as null) and every file is closed.
- Figures are drawn without pyplot, so the package no longer changes the matplotlib backend of a notebook.
- The piecewise registered image is white outside the image for H&E (as the main writer) and keeps channel names; its
  docstring no longer claims streaming memory use.
- QuPath: channel-colour keys match at the start of a word (`sma` no longer matches `plasma`); the image description
  says the registered image is resampled; `review_log.csv` records each review (reviewer, date, decision, notes) and is
  never overwritten.
- Command line: `--version`. Panels have scale bars.
- New benchmark `run_qc_stress.py`: moves the published alignment on purpose and records the grade (README).
- Every benchmark, figure and example uses public 10x Genomics data only: four same-section data sets (human breast cancer
  added: H&E and IF) and two NEIGHBOURING-section pairs (breast cancer, with a hand alignment 10x made as reference;
  colorectal cancer P2). New `benchmarks/run_public_serial.py`, `benchmarks/make_public_example.py`,
  `docs/make_benchmarks_md.py`; `download_public.py` gets `human_breast_cancer` and `human_colon_cancer_p2`.
- A wrong pixel size in the moving file (the breast cancer IF states 0.2125 µm/px instead of 0.739) made the feature step
  accept a degenerate correction and crash ("singular matrix"); such a correction is now refused and the fit is graded
  FAIL. Test added.
- `apply` maps points through a homography correctly (a reference exported from Xenium Explorer can be one).
- New `pyramid_copy`: a pyramidal copy of a large image that has none (Visium HD `.btf`), written strip by strip.
- `side_by_side(row_labels=...)`.

## 0.4.0 (2026-11-28)

Fixes from a code review of 0.3.0. Each fix has a test in `tests/`. Every benchmark was re-run with this version.

Results can differ from 0.3.0:

- **Xenium Explorer matrix direction.** The default matrix now maps pixels of the added image to pixels of the in situ
  image, as in the matrices 10x published with the public data sets. Version 0.3.0 wrote the inverse by default.
  Files written with a calibrated conventions file (`calibrate_xe_conventions`) were already correct.
- **Pixel-centre error.** Coordinates of a down-sampled level were converted to full resolution by a factor alone. A
  pixel of such a level is centred at `f * (x + 0.5) - 0.5`, so keypoints were shifted by `(f - 1) / 2` pixels in each
  image's own frame: about 0.1 µm at 0.5 µm/px (same section) and about 1.9 µm at 4 µm/px (neighbouring section). The
  two shifts cancel when the images have the same orientation and add when one is rotated by 180°. Rounding of level
  sizes is now taken into account as well.
- **Coarse search.** The shift found by cross-correlation was unwrapped wrongly when the two images differed in size and
  the tissue lay far from the centre.
- **QC grade.**
  - The rule "keypoint RMSE above 8 / 60 µm" could never fire (the RMSE is taken over RANSAC inliers, which lie within
    6 / 60 µm). Removed. New rule: fewer than half of the matched tiles agree with the fit.
  - The shear rule was applied only to similarity fits, where it is always 1. It is now applied to affine fits.
  - "Tissue overlap" was the overlap of the brightest 40 % of each image, which is a measure of how alike the two
    images look, not of tissue extent. It is kept as `signal_overlap_iou` and used, for same-section fits only, as
    "nuclei of the two images do not coincide" (below 0.38; unrelated images give about 0.25). `tissue_overlap` is
    now the share of the smaller tissue area that lies on the other one (0.92-1.00 on the three public whole sections).
    It only detects gross misplacement (millimetres).
  - Low tissue overlap alone gives CHECK. FAIL needs three reasons, or two of which one is "few keypoints" or "low
    tissue overlap".
  - New reasons: moving pixel size estimated; one of the two `auto` signals failed to run.
  - New values in the record: `keypoint_inlier_fraction`, `tile_residual_p90_um`, `tile_residual_max_um` (residual of
    every matched tile, including those the fit rejected).
- **Two-point fits.** A similarity fitted to exactly two landmark pairs came back mirrored about half the time. It is now
  never mirrored (three or more pairs are needed to detect a mirrored image).

Behaviour:

- `rewrite_after_refit` writes every output again (QC, keypoints, QuPath points, QC picture, registered image). Before,
  only the matrix files changed and the rest described the old fit.
- A sample sheet cell `*_refine = false` was read as true. Fixed.
- A sample whose in situ image cannot be found is recorded as ERROR and the batch continues. The command line exits
  with code 1 when any image ended in ERROR.
- Landmarks in µm without a moving pixel size raise an error (before: 1 µm/px was assumed silently).
- `find_xenium_dapi` reads the pixel size from `experiment.xenium`, then from the OME header, and warns before it
  assumes 0.2125 µm/px.
- `calibrate_xe_conventions` stops with an error when keypoints and matrix do not fit under any convention.
- The registered OME-TIFF keeps the channel names; a registered H&E is white, not black, outside the image.
- The QuPath project builder renames an image whose grade changed instead of adding it a second time.
- New: `load_qupath_points` and landmark format `qupath`; `align_image(init_matrix=...)`; `crop_case` can leave out
  channels; `openpyxl` is a dependency (Excel sample sheets).
- `PyramidImage.read` returns a 3 x 3 level-to-full-resolution matrix as its third value (before: one factor).
- Removed: Fiji BigWarp files.

