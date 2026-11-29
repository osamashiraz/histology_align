# Examples

The notebooks are built and executed by `python examples/build_examples.py --execute` (set `HISTOLOGY_ALIGN_DATA` to the data
folder if it is not `examples/data`, and `HISTOLOGY_ALIGN_KERNEL` to your Jupyter kernel). The saved outputs are from
histology_align 0.4.1.

## 1. Synthetic images with a known answer — [`examples/01_synthetic.ipynb`](../examples/01_synthetic.ipynb)

No data needed. A fake DAPI image and three moving images with known transforms.

- **Same section, H&E** (rotated 23°, mirrored, other pixel size): PASS in 2.1 s, 0.01 µm from the true transform (0.53 µm with version 0.3.0, before the pixel-centre fix).
- **Same section, IF** (rotated 90°, nuclear channel given by name): 0.02 µm.
- **Neighbouring section** (other nuclei, near-symmetric outline): the fit ends 180° off (510 µm) and is graded CHECK with the
  reasons "ambiguous orientation" and "dapi and tissue solutions disagree". The example is kept because it shows what a flagged fit looks like.

Synthetic images show that the code and the geometry are right. They say nothing about real tissue.

## 2. A public Xenium section — [`examples/02_public_mouse_brain.ipynb`](../examples/02_public_mouse_brain.ipynb)

10x Genomics mouse brain (fresh frozen) with its post-Xenium H&E. Needs `python examples/data/download_public.py mouse_brain` (3 GB). If the data set is stored elsewhere, set `HISTOLOGY_ALIGN_MOUSE_BRAIN` to its folder.

- Whole section aligned in 27 s, graded PASS; 0.27 µm (median) from the alignment 10x published.
- `crop_case` cuts a 1.5 mm region from both images as downloaded; the crop aligns in 4.6 s, 0.46 µm from the published alignment.
- `local_residuals` on the region: 0.18 µm left by the crop fit, 0.44 µm by the published alignment.

```python
import histology_align as ha
fixed, px = ha.find_xenium_dapi("examples/data/mouse_brain/xenium")
res = ha.align_image(fixed, px, "examples/data/mouse_brain/he_image.ome.tif", signal="dapi")
ha.write_outputs(res, "out", "mouse_brain_he")
```

## 3. Same section and neighbouring section, public breast cancer — [`examples/03_public_same_and_neighbouring_section.ipynb`](../examples/03_public_same_and_neighbouring_section.ipynb)

A 1.5 mm region of the public 10x human breast cancer data set, cut as scanned from three images: the Xenium stains, the
post-Xenium H&E (same section) and the Visium CytAssist H&E of a serial section. Needs
`python examples/data/download_public.py human_breast_cancer`, then `benchmarks/run_public_serial.py` and
`benchmarks/make_public_example.py`; set `HISTOLOGY_ALIGN_EXAMPLE` to the crop folder.

- H&E of the Xenium section: PASS in 4.0 s, 0.85 µm from the alignment 10x published.
- H&E of the neighbouring section, crop aligned on its own: graded CHECK (the nuclear and tissue fits disagree) and 7 µm
  from the package's fit of the whole serial section, which is itself 13 µm from a hand alignment 10x made. Align
  neighbouring sections whole.
- Panel: Xenium DAPI and both H&Es side by side, before and after.

A script version of the first steps: [`examples/align_one_case.py`](../examples/align_one_case.py).
