# histology_align documentation

`histology_align` aligns H&E and IF images (same section or a neighbouring section) to the DAPI image of an in situ run.
Install and quick start are in the [README](../README.md).

- [README](../README.md): what it is, install, quick start, summary of accuracy and time.
- [Benchmarks](benchmarks.md): every table and the before / after panels (public 10x data: four same-section data sets, two neighbouring-section pairs).
- [Examples](examples.md): three executed notebooks (synthetic; a public Xenium section; same and neighbouring section on public breast cancer).
- [`examples/data/README.md`](../examples/data/README.md): the public data and the layout of a crop folder.
- [`benchmarks/README.md`](../benchmarks/README.md): how the benchmarks were run.

## How the pieces fit

```
DAPI image of the run (fixed)          H&E or IF, as scanned (moving)
        │                                      │  nuclear signal: haematoxylin (H&E) or the DAPI channel (IF); serial: also all stains, smoothed
        └──────────────┬───────────────────────┘
   1  coarse search    every rotation x mirror at about 8 µm/px
   2  features         SIFT matches + RANSAC at 2-4 µm/px
   3  tile keypoints   up to 49 tiles by phase correlation at 0.5 µm/px (up to 36 at 4 µm/px for a neighbouring section)
   4  fit              one similarity (same section) or affine (neighbouring section) transform
   5  QC               PASS / CHECK / FAIL with reasons, QC picture
        ▼
transform + keypoints
   ├─ write_outputs               Xenium Explorer, QuPath, JSON
   ├─ write_registered_ome_tiff   the image in the DAPI pixel grid
   └─ local_residuals             shift left in 100 µm tiles
        ▼
   6  review by a person          make_qupath_projects: one project per sample, in situ stains and every aligned
                                  image in one pixel grid, grade and reasons on each image
        ├─ accepted               done
        └─ a part is off          move keypoints -> refit_from_landmarks -> rewrite_after_refit (all files written again)
```

## Functions most users need

| Function | What it does |
| --- | --- |
| `find_xenium_dapi(xenium_dir)` | DAPI image and pixel size of a Xenium output folder |
| `align_image(fixed, px, moving, ...)` | align one image; returns the transform, keypoints and QC |
| `write_outputs(res, out_dir, name)` | Xenium Explorer and QuPath files, JSON record, QC picture |
| `write_registered_ome_tiff(res, path)` | the moving image in the Xenium pixel grid (pyramidal OME-TIFF) |
| `run_batch(sample_sheet, out_root)` | all images of a sample sheet, with a QC summary table |
| `make_qupath_projects(out_root, channel_colors=, channel_names=)` | one QuPath project per sample for the review; channel names and colours can be set |
| `calibrate_xe_conventions(matrix_csv, keypoints_csv)` | check Xenium Explorer's matrix direction on one hand alignment (default: added image -> in situ image, as in 41 hand alignments) |
| `load_landmark_pairs`, `refit_from_landmarks`, `rewrite_after_refit` | re-fit after keypoints were edited by hand (Explorer or QuPath); every output is written again with a QC of the new fit |
| `segment_tissue_pieces`, `align_pieces` | one fit per tissue piece |
| `crop_case`, `warp_to_fixed`, `local_residuals`, `side_by_side` | cut test crops, check a fit locally, draw before / after panels |
| `pyramid_copy` | a pyramidal OME-TIFF copy of a large image that has none (for example a Visium HD `.btf`) |

Conventions: points are (x, y) = (column, row); matrices are 3 x 3 and map moving full-resolution pixels to Xenium DAPI
full-resolution pixels; µm in the Xenium frame = DAPI pixels x pixel size.

Figures on these pages are drawn by `python docs/make_figures.py` and by the benchmark scripts from the tables in `benchmarks/results/`.

## Reviews

Versions 0.3.0 and 0.4.0 were checked by AI review agents (code; documentation against the result tables; tissue
imaging; spatial transcriptomics use). Versions 0.4.0 and 0.4.1 fix the code errors those reviews found (each with a test)
and re-run every benchmark; the list is in [CHANGES](../CHANGES.md). Version 0.4.1 itself has not been reviewed again. No
human other than the author has reviewed the package.
