"""Graphical abstract of histology_align, drawn from one real 1.5 mm crop and the public benchmark tables.

Every image in the figure is real: the crop is aligned from nothing when the script runs.
Every summary number is read from benchmarks/results/public_*.csv (nothing is typed in by hand); the numbers of the
example region come from this run and from the crop's reference.json.

Run:  python docs/make_graphical_abstract.py --case <crop folder> --name <name> [--simple] [--label "..."]
      (a crop folder as written by histology_align.crops.crop_case: xenium/, he.ome.tif, optional serial_if.ome.tif,
      reference.json)
Out:  docs/img/graphical_abstract_<name>.png (300 PPI) and .pdf
Style: Arial; scale bars carry no text (lengths are in the caption line), following the lab figure rules.
"""
import argparse
import json
import os
import time

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K

here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--case", required=True, help="one crop folder made by histology_align.crops.crop_case")
ap.add_argument("--zoom-um", type=float, default=200.0)
ap.add_argument("--name", default=None, help="file name ending (default: the crop folder name)")
ap.add_argument("--center-um", type=float, nargs=2, default=None, help="x y of the zoom window in the crop (default: centre)")
ap.add_argument("--simple", action="store_true", help="also write the one-row version (<name>_simple)")
ap.add_argument("--label", default="mouse pancreas", help="words for the example line")
a = ap.parse_args()
C.VERBOSE = False
plt.rcParams.update({"font.family": "Arial", "font.size": 10, "pdf.fonttype": 42})
INK, MUTED, RULE, ACCENT = "#1a1a1a", "#555555", "#bdbdbd", "#2b6cb0"
IF_COLORS = {"DAPI": (0.25, 0.35, 1.0), "FITC": (0, 1, 0), "R-B": (1, 0, 0)}   # display only: DAPI, VIM, CK19
IF_HIDE = set()                                     # channel names not to draw

# ---- 1. numbers, from the public benchmark tables (reference = the alignment 10x published with each data set) -----
res = os.path.join(here, "..", "benchmarks", "results")
pub = pd.concat([pd.read_csv(os.path.join(res, f"public_{n}.csv")).assign(data=n)
                 for n in ("mouse_brain", "human_pancreas", "human_pancreatic_cancer", "human_breast_cancer")])
pub_if = pd.concat([pd.read_csv(os.path.join(res, f"public_{n}_if.csv")) for n in ("human_pancreatic_cancer", "human_breast_cancer")])
ser = pd.read_csv(os.path.join(res, "public_serial_human_breast_cancer.csv"))
ser = ser[ser.signal_asked == "auto"].iloc[0]
pw, pc = pub[pub.what == "whole section"], pub[pub.what != "whole section"]
N = {"n_pub": len(pw), "pub_s": (pw.time_s.min(), pw.time_s.max()), "pub_mm2": (pw.image_mm2.min(), pw.image_mm2.max()),
     "pub_ref": (pw.ref_median_um.min(), pw.ref_median_um.max()), "n_crops": len(pc), "crop_s": pc.time_s.median(),
     "if_ref": (pub_if.ref_median_um.min(), pub_if.ref_median_um.max()), "ser_ref": ser.ref_median_um}

# ---- 2. images: align one crop from nothing --------------------------------------------------------------------
ref = json.load(open(os.path.join(a.case, "reference.json")))
xen = os.path.join(a.case, "xenium")
fixed, fpx = C.find_xenium_dapi(xen)
Hf, Wf = ref["fixed_shape_px"]
dapi = K._read_full(fixed)
he_path, if_path = os.path.join(a.case, "he.ome.tif"), os.path.join(a.case, "serial_if.ome.tif")
t0 = time.time()
fit = ha.align_image(fixed, fpx, he_path, fixed_extra_paths=C.find_xenium_channels(xen), serial=False, signal="dapi", tag="abstract")
fit_s = time.time() - t0
M, q = fit["M_mov2fix_px"], fit["qc"]
err = K.grid_error_um(M, np.array(ref["moving"]["he"]["M_reference_moving_px_to_xenium_px"]), (Hf, Wf), fpx)
print(f"this crop: {fit_s:.1f} s, {q['status']}, {err['median_um']:.2f} um from the hand reference, "
      f"rotation {q['rotation_deg']:.0f} deg, mirrored {q['reflection']}")

he_raw = K._read_full(he_path)
he_px = ref["moving"]["he"]["pixel_size_um"]
he_reg = K.warp_to_fixed(he_path, M, (Hf, Wf))
s = he_px / fpx                                    # 'before': pixel sizes matched, centres together, nothing else
Mn = C.T(Wf / 2, Hf / 2) @ C.S(s) @ C.T(-he_raw.shape[1] / 2, -he_raw.shape[0] / 2)
he_naive = cv2.warpAffine(he_raw, Mn[:2], (Wf, Hf), flags=cv2.INTER_LINEAR)
nuc_raw = C.nuclear_signal(he_raw, "rgb")

# the neighbouring-section image: an H&E (serial_he.ome.tif) or an IF (serial_if.ome.tif)
nb_he = os.path.join(a.case, "serial_he.ome.tif")
NB = "serial_he" if ("serial_he" in ref["moving"] and os.path.exists(nb_he)) else "serial_if"
if NB == "serial_he":
    if_path = nb_he
has_if = NB in ref["moving"] and os.path.exists(if_path)
NB_NAME = "H&E" if NB == "serial_he" else "IF"
if has_if and NB == "serial_he":
    M_if = np.array(ref["moving"][NB]["M_reference_moving_px_to_xenium_px"])               # whole-section fit
    if_px = ref["moving"][NB]["pixel_size_um"]
    if_raw = K._read_full(if_path)
    if_reg = K.warp_to_fixed(if_path, M_if, (Hf, Wf))
    if_mirrored = bool(np.linalg.det(M_if[:2, :2]) < 0)
    if_show = [0, 1, 2]
elif has_if:
    M_if = np.array(ref["moving"]["serial_if"]["M_reference_moving_px_to_xenium_px"])     # whole-section fit
    if_px = ref["moving"]["serial_if"]["pixel_size_um"]
    names = K._channel_names(if_path)
    if_show = [i for i, n in enumerate(names) if n not in IF_HIDE]
    colr = [IF_COLORS.get(names[i], (1, 1, 1)) for i in if_show]
    if_raw = K.composite([K._read_full(if_path, i) for i in if_show], colr)
    if_reg = K.composite([K.warp_to_fixed(if_path, M_if, (Hf, Wf), channel=i) for i in if_show], colr)
    if_mirrored = bool(np.linalg.det(M_if[:2, :2]) < 0)


def overlay(d, nuc):                               # in situ DAPI magenta, H&E nuclei green, white = both
    dd = K._stretch(d, 1, 99.0)
    return np.dstack([dd, K._stretch(nuc), dd])


h = int(a.zoom_um / fpx / 2)
cx, cy = (int(a.center_um[0] / fpx), int(a.center_um[1] / fpx)) if a.center_um else (Wf // 2, Hf // 2)
win = (slice(cy - h, cy + h), slice(cx - h, cx + h))
ov_before = overlay(dapi[win], C.nuclear_signal(he_naive, "rgb")[win])
ov_after = overlay(dapi[win], C.nuclear_signal(he_reg, "rgb")[win])
# the in situ stains in the same window, in the default colours of the QuPath projects (step 4)
stain_files = C.find_xenium_channels(xen)
STAIN_COLORS = [(0.25, 0.35, 1.0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]      # DAPI, membrane, 18S, interior protein
stains = K.composite([K._read_full(f)[win] for f in stain_files], STAIN_COLORS[:len(stain_files)])

# ---- 3. drawing --------------------------------------------------------------------------------------------------
FW, FH = 16.9, 7.5
YOFF = 0.0                                         # inches added below y = 0 (used by the one-row version)
fig = plt.figure(figsize=(FW, FH))
bg = fig.add_axes([0, 0, 1, 1])
bg.set_xlim(0, FW)
bg.set_ylim(0, FH)
bg.axis("off")


def show(img, x, y, w, um_per_px=None, bar_um=None, frame=None):
    """Place a square image with its lower-left corner at (x, y) inches; optional scale bar without text."""
    n = int(w * 300)
    im = img if max(img.shape[:2]) <= n else cv2.resize(img, (n, int(n * img.shape[0] / img.shape[1])), interpolation=cv2.INTER_AREA)
    hh = w * img.shape[0] / img.shape[1]
    ax = fig.add_axes([x / FW, (y + YOFF) / FH, w / FW, hh / FH])
    ax.imshow(np.clip(im, 0, 1) if im.dtype != np.uint8 else im, cmap="gray", interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color(frame or RULE)
        sp.set_linewidth(1.6 if frame else 0.6)
    if bar_um:
        L = bar_um / um_per_px * im.shape[1] / img.shape[1]
        x1, yb = im.shape[1] * 0.94, im.shape[0] * 0.93
        ax.plot([x1 - L, x1], [yb, yb], color="black", lw=4.2, solid_capstyle="butt")
        ax.plot([x1 - L, x1], [yb, yb], color="white", lw=2.6, solid_capstyle="butt")
    return ax


def text(x, y, s_, size=10, **kw):
    kw.setdefault("color", INK)
    kw.setdefault("va", "top")
    bg.text(x, y, s_, fontsize=size, **kw)


def arrow(x0, y0, x1, y1):
    bg.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=16, lw=1.6, color=MUTED))


text(0.3, 7.25, "histology_align", 20, weight="bold")
text(2.75, 7.17, "puts H&E and IF images onto the DAPI image of an in situ run, automatically", 14, color=MUTED)
COLS = [(0.3, "1   Images as scanned"), (4.55, "2   Align on nuclei or tissue"), (8.55, "3   Same pixel grid as the run"),
        (12.95, "4   A person reviews it in QuPath")]
for x, t in COLS:
    text(x, 6.62, t, 13, weight="bold")
bg.plot([0.3, FW - 0.3], [6.3, 6.3], color=RULE, lw=0.8)

# column 1: inputs
T = 1.36


def bright(x):                                     # gamma for small dark thumbnails; display only
    return K._stretch(x, 1, 99.5) ** 0.55


rows1 = [(bright(dapi), fpx, "In situ DAPI", f"the fixed image\n{fpx:.2f} µm per pixel"),
         (he_raw, he_px, "H&E, same section", f"stained after the run\nrotated {abs(q['rotation_deg']):.0f}°, {he_px:.2f} µm per pixel"),
         ]
if has_if:
    rows1.append((if_raw, if_px, f"{NB_NAME}, neighbouring section", ("mirrored, " if if_mirrored else "") + f"{if_px:.2f} µm per pixel"
                  + ("" if NB == "serial_he" else f"\n{len(if_show)} channels shown")))
for i, (img, px, t1, t2) in enumerate(rows1):
    y = 4.8 - i * (T + 0.2)
    show(img, 0.3, y, T, px, 500)
    text(0.3 + T + 0.15, y + T - 0.05, t1, 11, weight="bold")
    text(0.3 + T + 0.15, y + T - 0.32, t2, 10, color=MUTED, linespacing=1.35)
arrow(3.95, 3.9, 4.4, 3.9)

# column 2: method
S2 = 0.98
grid_img = np.dstack([bright(dapi)] * 3)
small8 = cv2.resize(bright(dapi), None, fx=fpx / 8, fy=fpx / 8, interpolation=cv2.INTER_AREA)
steps = [(bright(nuc_raw), "Nuclear signal", "Haematoxylin from the H&E, DAPI\nfrom the IF; serial: also all stains."),
         (small8, "Coarse search", "Every rotation, with and without\nmirroring, at 8 µm per pixel."),
         (grid_img, "Keypoints", "Feature matches, then the shift of\nthe nuclei in up to 49 tiles."),
         (None, "One transform, graded", "Rotation, scale and shift (same section)\nor affine (neighbouring section).")]
for i, (img, t1, t2) in enumerate(steps):
    y = 5.16 - i * (S2 + 0.17)
    if img is not None:
        ax = show(img, 4.55, y, S2)
        if t1 == "Keypoints":
            n = ax.get_images()[0].get_array().shape[0]
            for k in range(1, 7):
                ax.axhline(n * k / 7, color="#ffd400", lw=0.5)
                ax.axvline(n * k / 7, color="#ffd400", lw=0.5)
    else:
        for k, (lab, col) in enumerate((("PASS", "#2f7d32"), ("CHECK", "#b7791f"), ("FAIL", "#b02a2a"))):
            yy = y + S2 - 0.3 - k * 0.33
            bg.add_patch(FancyBboxPatch((4.6, yy), 0.88, 0.24, boxstyle="round,pad=0.02,rounding_size=0.06", fc="white", ec=col, lw=1.3))
            bg.text(5.04, yy + 0.12, lab, fontsize=9, color=col, weight="bold", ha="center", va="center")
    text(4.55 + S2 + 0.15, y + S2 - 0.04, t1, 11, weight="bold")
    text(4.55 + S2 + 0.15, y + S2 - 0.31, t2, 10, color=MUTED, linespacing=1.35)
arrow(8.0, 3.9, 8.42, 3.9)

# column 3: result (all four at the same 200 µm window in the centre of the crop)
P = 1.9
gx, gy = 8.55, 1.75
cells = [(ov_before, "Before", "pixel sizes matched only", 0, 1, None), (ov_after, "After", f"aligned in {fit_s:.0f} s", 1, 1, ACCENT),
         (he_reg[win], "H&E, registered", "", 0, 0, None),
         (if_reg[win], "Next section, registered", "", 1, 0, None) if has_if else (K._stretch(dapi[win]), "In situ DAPI", "same window", 1, 0, None)]
for img, t1, t2, cxi, cyi, fr in cells:
    x, y = gx + cxi * (P + 0.2), gy + cyi * (P + 0.38)
    show(img, x, y, P, fpx, 50, frame=fr)
    bg.text(x, y + P + 0.05, t1, fontsize=11, weight="bold", color=INK, va="bottom")
    if t2:
        bg.text(x + P, y + P + 0.05, t2, fontsize=9, color=MUTED, va="bottom", ha="right")
text(gx, gy - 0.07, "Overlays: in situ DAPI magenta, H&E nuclei green; white = the two agree.", 9, color=MUTED)

# column 4: review. The grade is a check of global consistency; whether the fit is good enough is decided by eye.
arrow(12.58, 3.9, 12.88, 3.9)
gx4 = 12.95
show(stains, gx4, gy + P + 0.38, P, fpx, 50)
bg.text(gx4, gy + 2 * P + 0.43, "In situ stains", fontsize=11, weight="bold", color=INK, va="bottom")
for k, (lab, col) in enumerate((("nuclei", STAIN_COLORS[0]), ("membrane", STAIN_COLORS[1]), ("18S", STAIN_COLORS[2]), ("protein", STAIN_COLORS[3]))[:len(stain_files)]):
    yy = gy + 2 * P + 0.2 - k * 0.24
    bg.add_patch(FancyBboxPatch((gx4 + P + 0.15, yy - 0.07), 0.14, 0.14, boxstyle="square,pad=0", fc=col, ec=RULE, lw=0.5))
    bg.text(gx4 + P + 0.36, yy, lab, fontsize=9, color=MUTED, va="center")
text(gx4, gy + P + 0.2, "One QuPath project per sample", 11, weight="bold")
for k, (nm, c_) in enumerate((("in situ stains", MUTED), ("H&E  |  align PASS", "#2f7d32"), ("IF  |  align CHECK", "#b7791f"))):
    yy = gy + P - 0.12 - k * 0.3
    bg.add_patch(FancyBboxPatch((gx4, yy - 0.24), 2.3, 0.24, boxstyle="round,pad=0.01,rounding_size=0.04", fc="white", ec=RULE, lw=0.8))
    bg.text(gx4 + 0.1, yy - 0.12, nm, fontsize=9, color=c_, va="center", weight="bold" if k else "normal")
text(gx4, gy + P - 1.08, "Every image is in the same pixel grid, with\nthe grade and its reasons. A person confirms\n"
     "each fit by eye. If a part is off: move the\nkeypoints and re-fit; all files are rewritten.", 9.5, color=MUTED, linespacing=1.35)

# bottom: what was measured
bg.plot([0.3, FW - 0.3], [1.45, 1.45], color=RULE, lw=0.8)
tiles = [(f"{N['crop_s']:.0f} s", f"per 1.5 mm region, H&E\n(median of {N['n_crops']} public crops)"),
         (f"{N['pub_s'][0]:.0f}–{N['pub_s'][1]:.0f} s", f"per whole section, H&E, 12-core laptop\n({N['n_pub']} public sections, {N['pub_mm2'][0]:.0f}–{N['pub_mm2'][1]:.0f} mm²)"),
         (f"{N['pub_ref'][0]:.2f}–{N['pub_ref'][1]:.2f} µm", f"median agreement with the alignment 10x\npublished, H&E ({N['n_pub']} public sections)"),
         (f"{N['if_ref'][0]:.2f}–{N['if_ref'][1]:.2f} µm", "the same for an IF of the\nsame section (2 public sections)"),
         (f"{N['ser_ref']:.0f} µm", "H&E of a neighbouring section, from\na hand alignment by 10x (1 section)")]
tw = (FW - 0.6) / len(tiles)
for i, (big, small) in enumerate(tiles):
    x = 0.3 + i * tw
    text(x, 1.3, big, 20, weight="bold", color=ACCENT)
    text(x, 0.88, small, 9, color=MUTED, linespacing=1.35)
text(0.3, 0.33, "Limits: one transform per section, so local stretching is not corrected. A neighbouring section holds "
     "other cells: use it for regions, not single cells. A PASS grade does not bound local error.", 9, color=INK)
text(0.3, 0.14, f"Example: {a.label}. Scale bars: 500 µm (column 1), 50 µm (column 3). "
     "Writes transforms for Xenium Explorer and QuPath, and a registered OME-TIFF.", 9, color=MUTED)

out = os.path.join(here, "img", "graphical_abstract_" + (a.name or os.path.basename(os.path.normpath(a.case))))
fig.savefig(out + ".png", dpi=300)
fig.savefig(out + ".pdf", dpi=300)
print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in N.items()})
print("written", out + ".png")

# ---- 4. the one-row version (asked for by the reviewers: fewer panels, fewer numbers, the limits in large text) ----
if a.simple:
    YOFF = 0.62                                                        # room below for the review step
    FW, FH = 12.0, 5.9 + YOFF
    fig = plt.figure(figsize=(FW, FH))
    bg = fig.add_axes([0, 0, 1, 1])
    bg.set_xlim(0, FW)
    bg.set_ylim(-YOFF, FH - YOFF)
    bg.axis("off")
    text(0.3, 5.68, "histology_align", 20, weight="bold")
    text(2.75, 5.6, "H&E and IF images in the pixel grid of an in situ run", 14, color=MUTED)
    A = 1.5                                                            # inputs, as scanned
    show(bright(dapi), 0.3, 3.35, A, fpx, 500)
    show(he_raw, 0.3, 1.6, A, he_px, 500)
    bg.text(0.3, 3.35 + A + 0.05, "In situ DAPI", fontsize=11, weight="bold", va="bottom")
    bg.text(0.3, 1.6 + A + 0.05, "H&E as scanned", fontsize=11, weight="bold", va="bottom")
    arrow(2.0, 3.25, 2.45, 3.25)
    B = 3.25                                                           # the result: linear display, no clipping of DAPI
    dd, nn = K._stretch(dapi[win], 1, 99.5), K._stretch(C.nuclear_signal(he_reg, "rgb")[win], 1, 99.5)   # same range rule for both
    show(np.dstack([dd, nn, dd]), 2.6, 1.6, B, fpx, 50, frame=ACCENT)
    bg.text(2.6, 1.6 + B + 0.05, "Aligned", fontsize=11, weight="bold", va="bottom")
    bg.text(2.6 + B, 1.6 + B + 0.05, "DAPI magenta, H&E nuclei green; pale = both", fontsize=9, color=MUTED, va="bottom", ha="right")
    Cw = 2.55
    show(he_reg[win], 6.1, 1.6 + B - Cw, Cw, fpx, 50)
    bg.text(6.1, 1.6 + B + 0.05, "H&E, same grid", fontsize=11, weight="bold", va="bottom")
    if has_if:
        show(if_reg[win], 6.1 + Cw + 0.25, 1.6 + B - Cw, Cw, fpx, 50)
        bg.text(6.1 + Cw + 0.25, 1.6 + B + 0.05, f"{NB_NAME} of the next section, same grid", fontsize=11, weight="bold", va="bottom")
        if NB == "serial_if":
            bg.text(6.1 + Cw + 0.25, 1.6 + B - Cw - 0.1, "DAPI blue, VIM green, CK19 red\n(display stretch)", fontsize=9,
                    color=MUTED, va="top", linespacing=1.3)
    text(6.1, 1.6 + B - Cw - 0.1, (f"Same {a.zoom_um:.0f} µm window in all three.\nThe next section shows other cells\nof the same structures: tissue level only."
          if has_if else f"The same {a.zoom_um:.0f} µm window as the overlay."),
         9.5, color=MUTED, linespacing=1.35)
    bg.plot([0.3, FW - 0.3], [1.3, 1.3], color=RULE, lw=0.8)
    items = [("Same section", f"agrees with the alignment 10x published to {N['pub_ref'][0]:.2f}–{N['pub_ref'][1]:.2f} µm\n"
                              f"({N['n_pub']} public sections); this region: {err['median_um']:.1f} µm from its reference"),
             ("One transform per section", "local stretching is not corrected.\nThe QC grade does not bound local error: look."),
             ("Next section", f"{N['ser_ref']:.0f} µm from a hand alignment by 10x (1 public\nsection): for regions, not single cells.")]
    for i, (h1, h2) in enumerate(items):
        x = 0.3 + i * (FW - 0.6) / 3
        text(x, 1.12, h1, 13, weight="bold", color=ACCENT if i == 0 else INK)
        text(x, 0.82, h2, 10, color=MUTED, linespacing=1.35)
    bg.plot([0.3, FW - 0.3], [0.22, 0.22], color=RULE, lw=0.8)
    text(0.3, 0.08, "Last step: a person reviews it", 13, weight="bold")
    text(4.3, 0.06, "One QuPath project per sample holds the in situ stains and every aligned image in one pixel grid.\n"
         "If a part is off, move the keypoints and re-fit; every output file is written again.", 10, color=MUTED, linespacing=1.35)
    text(0.3, -0.42, f"Example: {a.label}. Scale bars: 500 µm (left), 50 µm (others).", 8.5, color=MUTED)
    fig.savefig(out + "_simple.png", dpi=300)
    fig.savefig(out + "_simple.pdf", dpi=300)
    print("written", out + "_simple.png")
