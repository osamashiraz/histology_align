# Example data

Nothing here is in the git history; `download_public.py` downloads it (10x Genomics, CC BY 4.0). The Xenium morphology
images are taken out of the Xenium output archives by HTTP range requests, so the transcripts are not downloaded.

| `python examples/data/download_public.py <name>` | What | Size |
| --- | --- | --- |
| `mouse_brain` | Xenium Prime 5K, fresh frozen mouse brain; post-Xenium H&E and its 10x alignment | about 3 GB |
| `human_pancreas` | FFPE human pancreas (adenocarcinoma); post-Xenium H&E and its 10x alignment | about 2.6 GB |
| `human_pancreatic_cancer` | FFPE human pancreatic cancer; post-Xenium H&E and IF, each with its 10x alignment | about 12 GB |
| `human_breast_cancer` | FFPE human breast cancer, replicate 1; post-Xenium H&E and IF with their 10x alignments, and the Visium CytAssist H&E of a **serial section** (`serial_he_image.tif`) and its scale factors | about 4 GB |
| `human_colon_cancer_p2` | FFPE human colorectal cancer P2; the Visium HD H&E of an **adjacent section** (`serial_he_image.btf`, 11 GB, no pyramid: make a copy with `histology_align.pyramid_copy`) | about 15 GB |

If the data sets are kept elsewhere, pass that folder to the scripts; both the download layout and an archive layout
(`images/`, `derived/`) are found (`histology_align.crops.public_dataset_paths`).

Notes on the files:

- The breast cancer IF states a pixel size of 0.2125 µm/px; its 10x alignment matrix and its extent show 0.739 µm/px. Pass
  `moving_px_um=0.7387` (as `benchmarks/run_public_if.py --moving-px-um 0.7387` does).
- The serial-section reference for the breast cancer pair (a hand alignment 10x made in Xenium Explorer) is written into
  `benchmarks/run_public_serial.py`, with its source.

## Crop folders

`histology_align.crops.crop_case` cuts a region out of an in situ run and its images **as scanned** and writes a crop
folder that `benchmarks/run_crops.py`, `examples/align_one_case.py`, notebook 3 and `docs/make_graphical_abstract.py` read.
`benchmarks/make_public_example.py` makes the public one used in this repository.

| File | What |
|---|---|
| `xenium/morphology_focus/ch000*.ome.tif` | in situ morphology images of the region (DAPI + other stains), lossless |
| `xenium/experiment.xenium` | pixel size only |
| `he.ome.tif` | H&E of the same section, as scanned (own rotation and pixel size), with a margin |
| `serial_he.ome.tif` or `serial_if.ome.tif` (optional) | H&E or IF of a neighbouring section, as scanned |
| `reference.json` | reference transform of each image and where it comes from |
