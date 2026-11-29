# histology_align benchmarks

Results, tables and panels: [`docs/benchmarks.md`](../docs/benchmarks.md) (written from `results/` by
`docs/make_benchmarks_md.py`). Every benchmark uses public 10x Genomics data (CC BY 4.0) and can be rerun by anyone.

| Script | Needs (`examples/data/download_public.py <name>`) | What it does | Output |
| --- | --- | --- | --- |
| `run_public.py <data_dir> [--name ...]` | `mouse_brain`, `human_pancreas`, `human_pancreatic_cancer`, `human_breast_cancer` | aligns the same-section H&E, compares with the alignment 10x published, cuts and aligns three 1.5 mm regions | `results/public_<name>.csv`, `docs/img/cases/public_<name>_r*.jpg` |
| `run_public_if.py <data_dir> [--name ...] [--moving-px-um ...]` | `human_pancreatic_cancer`, `human_breast_cancer` | aligns the same-section IF on its DAPI channel, compares with the alignment 10x published | `results/public_<name>_if.csv` |
| `run_public_serial.py <data_dir> [--no-reference ...]` | `human_breast_cancer` (reference: a hand alignment 10x made), `human_colon_cancer_p2` (no reference) | aligns the H&E of a neighbouring section as a whole section with each signal | `results/public_serial_<name>.csv`, `..._fit.json`, `docs/img/cases/public_serial_<name>_r*.jpg` |
| `run_qc_stress.py <dirs...>` | the same-section data sets and their crops (run `run_public.py` first) | moves the published alignment by 5 µm to 1 mm or turns it by 1–10° and grades the moved transform as a given transform (image checks only) | `results/qc_stress.csv` |
| `make_public_example.py <breast_dir> <out_dir>` | `human_breast_cancer`, after `run_public_serial.py` | cuts the 1.5 mm example region (Xenium stains, same-section H&E, neighbouring-section H&E) used by the graphical abstract and notebook 3 | a crop folder |
| `run_crops.py <cases_dir>` | crop folders written by `histology_align.crops.crop_case` | aligns every crop from nothing, scores it against the reference in its `reference.json`, draws panels | `results/crop_results.csv`, `results/local_residuals.csv` (none stored) |
| `../docs/make_figures.py`, `../docs/make_benchmarks_md.py` | the result tables | summary figures; the benchmark page | `docs/img/accuracy.png`, `docs/img/time.png`, `docs/benchmarks.md` |
| `../docs/make_graphical_abstract.py --case <crop>` | one crop folder and the result tables | graphical abstract (aligns the crop again, so its printed time is that run's) | `docs/img/graphical_abstract_<name>.png/.pdf` |

Region centres used for the stored panels (Xenium µm; chosen by eye for clear structures, `auto` = automatic):
mouse brain `--centers-um 5000,1200 auto 6100,1600`; human pancreas `1300,800 auto 3500,1900`; human pancreatic cancer
automatic; human breast cancer `auto auto 6500,4400`; neighbouring section (`run_public_serial.py`) breast cancer
`auto 2600,2900 4300,3300`, colorectal P2 `auto auto 4300,2700`.

The colorectal Visium HD H&E has no pyramid: make a pyramidal copy first with
`histology_align.pyramid_copy(<...>/serial_he_image.btf, <...>/serial_he_image_pyramid.ome.tif)` and pass
`--moving serial_he_image_pyramid.ome.tif`.

The public scripts accept two folder layouts (`histology_align.crops.public_dataset_paths`): the one written by
`download_public.py` (`he_image.ome.tif`, `he_imagealignment.csv`, `xenium/`, `crops/`) and an archive layout
(`images/<10x prefix>he_image.ome.tif`, `images/xenium/`, crops in `derived/histology_align_crops/`). The stored tables
were checked by re-running the public scripts from a second copy of the data: identical grades and distances.

## Scores and what they do not show

- The same-section references are the alignments 10x published with each data set: fits, not ground truth. The
  neighbouring-section reference (breast cancer) is a hand alignment 10x made in Xenium Explorer between two different
  sections; part of the distance to it is the difference between the sections.
- The residual nuclear shift uses the signal the aligner optimises. It shows the tightness of the local fit; it cannot
  detect an error that the nuclear signal itself would not show. Tiles with a weak match or a shift above a third of the
  tile are left out, so gross local errors are under-counted, and no noise floor was measured.
- Four same-section data sets, twelve crops chosen by the author, two same-section IFs, two neighbouring-section pairs;
  one scanner per data set. Times are from single runs.
- Columns: `tissue_overlap` (share of the smaller tissue area that lies on the other one), `signal_overlap_iou` (overlap of
  the brightest 40 % of each image), `keypoint_inlier_fraction`, and the residual of every matched tile including rejected
  ones (`tile_residual_p90_um`, `tile_residual_max_um`).
- Three QC settings were chosen on the author's own whole sections (unpublished, not part of this repository) by moving
  correct fits on purpose: the tissue level of `tissue_mask` (15 % of the 95th percentile after 16 µm smoothing), the
  limit on `tissue_overlap` (0.9; 0.8 for a neighbouring section) and the same-section limit on `signal_overlap_iou`
  (0.38). The public control (`qc_stress.csv`) shows what they catch on public data.
- The QC control grades transforms given to the package (`refine=False`): it tests the tissue and nuclear overlap checks
  and the scale check, not the keypoint checks of an automatic fit.
- The results of earlier versions are not kept in the repository; the changes between versions are in `CHANGES.md`.
