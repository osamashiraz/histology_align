"""
histology_align.core — fast, automated, approximate alignment of histology images (H&E or IF of the same section, or
of an adjacent serial section) to the DAPI image of an in situ run.

Built and tested on 10x Xenium (the "Xenium DAPI" below). The alignment itself only needs the DAPI image as a
(pyramidal) OME-TIFF and its pixel size, so any in situ platform that gives one can be used by passing that file
(align_image, or the dapi_path column of the sample sheet); that route is untested on other platforms. The
Xenium-specific parts are find_xenium_dapi / find_xenium_channels and the Xenium Explorer output files.

Back end: pure Python image processing (numpy / OpenCV / scikit-image / tifffile) — no napari, no
GUI, so it runs headless and in batch. napari is OPTIONAL and only used by pick_landmarks_napari()
and review_in_napari() for clicking or checking landmarks interactively.

Alignment signal (choose per image):
  "dapi"   — nuclei: Xenium DAPI vs haematoxylin (H&E) or the IF DAPI channel. Most precise for the
             SAME section (post-Xenium H&E / IF).
  "tissue" — tissue landscape: smoothed overall stain / optical density (all IF channels, all Xenium
             morphology channels, H&E optical density) capturing tissue outline, ducts, vessels,
             stroma. Robust when nuclei differ (adjacent serial sections) or nuclear stain is weak.
  "hybrid" — coarse + feature steps on tissue landscape, keypoint tiles on DAPI.
  "auto"   — runs "dapi" and "tissue", keeps the better by QC (status, then RMSE, then overlap).
Initialization: automatic rotation/mirror search, OR user landmarks (CSV from napari / QuPath /
Xenium Explorer / QuPath) used as the starting transform (refine=True) or as the final one.

Designed to run on a laptop / workstation (tested logic on CPU; Apple-silicon friendly):
numpy, scipy, opencv-python-headless, scikit-image, tifffile (+imagecodecs), pandas, matplotlib.
No Java, elastix, libvips or GPU needed.

What it does per moving image (coarse -> fine, all on pyramid levels, never on full resolution
unless the file has no pyramid):
  1. Read the Xenium DAPI image (reference, 0.2125 µm/px) and the moving image at low resolution.
     Moving images are converted to a "nuclear" signal: H&E -> haematoxylin (colour
     deconvolution, Ruifrok & Johnston 2001); IF -> DAPI channel.
  2. Coarse search (≈8 µm/px): all rotations (5° steps, then 1°) × optional mirror ×
     FFT cross-correlation of tissue/nuclear density -> initial transform. Handles arbitrary slide
     orientation and flips.
  3. Feature refinement (≈2 µm/px same section, ≈4 µm/px serial): SIFT features + ratio test +
     RANSAC similarity fit.
  4. Keypoint refinement: tiles spread over the tissue are matched by sub-pixel phase correlation
     (≈0.5 µm/px same section, ≈4 µm/px serial). Each accepted tile becomes a keypoint pair; a final
     least-squares similarity (Umeyama 1991 / Horn 1987 — the model Xenium Explorer uses) or affine
     is fitted with RANSAC.
  5. Outputs for correction / exploration:
       * Xenium Explorer: <name>_imagealignment.csv (3×3 matrix) and <name>_keypoints.csv
         (fixedX,fixedY,alignmentX,alignmentY) — upload the keypoints file to keep the
         "Adjust keypoints" option in Xenium Explorer.
       * QuPath: landmark points as GeoJSON (one file per image), the 2×3 affine as text, and an
         optional registered pyramidal OME-TIFF in the Xenium DAPI pixel grid (opens directly in
         QuPath, and in Xenium Explorer with "Yes, skip alignment").
       * <name>_transform.json: every matrix and unit, parameters, QC metrics, software versions.
       * QC overlay PNG and a per-sample QC table (PASS / CHECK / FAIL with reasons).
  6. refit_from_landmarks(): after manual edits in Xenium Explorer / QuPath, re-fit and
     re-write all outputs from the edited landmark file.

Accuracy expectations: same-section post-Xenium H&E / IF — near-nuclear (a few µm) where tissue is
intact; adjacent serial sections — tissue-level only (tens of µm), because the cells differ between
sections and a global similarity/affine cannot model local stretching. Use the QC table and overlays.

CONVENTIONS (read before importing elsewhere)
---------------------------------------------
* Points are (x, y) = (column, row). Matrices are 3×3 homogeneous, row-major.
* Internal transform: M_mov2fix_px maps moving full-resolution pixels -> Xenium DAPI full-resolution
  pixels. µm in the Xenium frame = DAPI px × pixel_size (0.2125 µm by default, read from
  experiment.xenium).
* Xenium Explorer documents the matrix as 3×3 row-major, in pixels, but does not state its
  direction explicitly. The default here (XE_DEFAULT_CONVENTIONS) is moving (added image) px ->
  Xenium DAPI px, i.e. M_mov2fix_px itself, with keypoints in pixels of each image: this is what 41
  alignments made by hand in Xenium Explorer showed (versions before 0.4.0 wrote the inverse).
  calibrate_xe_conventions() re-checks it on an alignment made by hand with your Explorer version
  (download both the matrix and the keypoints CSV) and stores the result; all writers then follow it.
"""
from __future__ import annotations

import glob
import json
import re
import math
import os
import platform
import time
import warnings
from dataclasses import asdict, dataclass, field
from typing import Optional, Sequence

import cv2
import numpy as np
import pandas as pd
import tifffile

import logging
logging.getLogger("tifffile").setLevel(logging.ERROR)   # multi-file OME pyramids are handled in PyramidImage

__version__ = "0.4.3"   # 0.2.1: Xenium Explorer CSV format fix; 0.2.2: piecewise alignment (one fit per tissue piece);
                        # 0.3.0: packaged as histology_align; multi-file OME pyramids read with any tifffile version
VERBOSE = True


def log(msg: str, tag: str = "") -> None:
    if VERBOSE:
        print(f"[{time.strftime('%H:%M:%S')}] {('[' + tag + '] ') if tag else ''}{msg}", flush=True)


# =============================================================================================
# 0. Configuration
# =============================================================================================

@dataclass
class AlignParams:
    """All tunable parameters. Defaults: same-section values; serial-section overrides below."""
    coarse_um: float = 8.0               # µm/px for rotation/flip search
    coarse_angle_step: float = 5.0
    allow_flip: bool = True
    feature_um: float = 2.0              # µm/px for SIFT refinement
    sift_ratio: float = 0.75
    min_feature_inliers: int = 12
    tile_um: float = 0.5                 # µm/px for tile phase correlation (keypoints)
    tile_size_px: int = 256              # tile edge at tile_um
    n_tiles_grid: int = 7                # candidate grid (n × n) over the tissue
    min_tile_quality: float = 0.25       # minimum normalized correlation of an accepted tile
    model: str = "similarity"            # "similarity" (Xenium Explorer model) or "affine"
    ransac_thresh_um: float = 6.0
    ransac_iters: int = 3000
    max_keypoints_out: int = 30          # keypoints written for Xenium Explorer (25–30 recommended)
    seed: int = 0


SERIAL_OVERRIDES = dict(feature_um=4.0, tile_um=4.0, tile_size_px=128, n_tiles_grid=6,
                        min_tile_quality=0.15, model="affine", ransac_thresh_um=60.0)

# Xenium Explorer conventions. Default = what 41 of 41 alignments made by hand in Xenium Explorer showed (2026-11-28,
# calibrate_xe_conventions on each matrix.csv + keypoints.csv pair): the matrix maps the added image's pixels to the
# in situ image's pixels, and keypoints are in pixels of each image. Up to v0.3.0 the default was the inverse matrix.
# calibrate_xe_conventions() re-checks this on your own Explorer version.
XE_DEFAULT_CONVENTIONS = {"matrix_direction": "moving_to_fixed", "keypoint_units": "px",
                          "calibrated": False}


# =============================================================================================
# 1. Image reading (pyramid-aware, never loads more than needed)
# =============================================================================================

def _ome_pixel_size(tf: tifffile.TiffFile) -> Optional[float]:
    try:
        meta = tifffile.xml2dict(tf.ome_metadata)["OME"]["Image"]
        meta = meta[0] if isinstance(meta, list) else meta
        px = meta["Pixels"].get("PhysicalSizeX")
        unit = str(meta["Pixels"].get("PhysicalSizeXUnit", "µm")).strip()
        if px is None:
            return None
        to_um = {"µm": 1.0, "um": 1.0, "μm": 1.0, "micron": 1.0, "micrometer": 1.0, "nm": 1e-3, "pm": 1e-6,
                 "Å": 1e-4, "mm": 1e3, "cm": 1e4, "m": 1e6}
        if unit not in to_um:
            log(f"pixel size unit '{unit}' not understood; the pixel size will be estimated")
            return None
        return float(px) * to_um[unit]
    except Exception:
        return None


def _ome_channel_names(tf: tifffile.TiffFile) -> list:
    try:
        meta = tifffile.xml2dict(tf.ome_metadata)["OME"]["Image"]
        meta = meta[0] if isinstance(meta, list) else meta
        ch = meta["Pixels"].get("Channel", [])
        ch = ch if isinstance(ch, list) else [ch]
        return [str(c.get("Name", f"ch{i}")) for i, c in enumerate(ch)]
    except Exception:
        return []


def _own_channel_name(tf, path: str, names: list) -> list:
    """In a multi-file OME set every file carries the header of the whole set. Return the one name that belongs to
    THIS file: by the file's position among the FileName entries of the header, else by a 'chNNNN' prefix of the file
    name (Xenium: ch0000_dapi.ome.tif, ...), else the first name."""
    base = os.path.basename(path)
    try:
        xml = tifffile.TiffFile(path).ome_metadata or ""
        files = list(dict.fromkeys(re.findall(r'FileName="([^"]+)"', xml)))
        if base in files and files.index(base) < len(names):
            return [names[files.index(base)]]
    except Exception:
        pass
    m = re.match(r"ch(\d{4})", base)
    if m and int(m.group(1)) < len(names):
        return [names[int(m.group(1))]]
    return names[:1]


class PyramidImage:
    """Lazy access to the pyramid levels of an (OME-)TIFF; reads the level closest to (and not
    coarser than) a requested resolution, then resizes. Axes are normalized to (Y, X) or (Y, X, C)."""

    def __init__(self, path: str, pixel_size_um: Optional[float] = None, kind: str = "auto",
                 channel: Optional[object] = None):
        self.path = path
        self.tf = tifffile.TiffFile(path)
        s = self.tf.series[0]
        self.levels = s.levels if hasattr(s, "levels") else [s]
        self.channel_names = _ome_channel_names(self.tf)
        self.pixel_size = pixel_size_um or _ome_pixel_size(self.tf)
        # WHY: Xenium writes morphology_focus as a multi-file OME set (one file per channel, each with its own
        # pyramid). Some tifffile versions then return the whole set as one series WITHOUT pyramid levels
        # ("OME series cannot read multi-file pyramids"), so every read would load the full-resolution image.
        # Re-opening the file as a plain TIFF gives this file's own channel with its pyramid; pixel size and channel
        # names were already taken from the OME header above.
        try:
            has_sub = bool(self.tf.pages[0].subifds)
        except Exception:
            has_sub = False
        if len(self.levels) == 1 and has_sub:
            tf2 = tifffile.TiffFile(path, is_ome=False)
            s2 = tf2.series[0]
            lv2 = s2.levels if hasattr(s2, "levels") else [s2]
            if len(lv2) > 1:
                self.tf.close()
                self.tf, s, self.levels = tf2, s2, lv2
                self.channel_names = _own_channel_name(tf2, path, self.channel_names)
            else:
                tf2.close()
        self.axes = s.axes
        self.shape0 = s.shape
        self.kind = kind
        self.channel = channel
        ya, xa = self.axes.index("Y"), self.axes.index("X")
        self.H, self.W = self.shape0[ya], self.shape0[xa]
        if self.kind == "auto":
            self.kind = "rgb" if ("S" in self.axes and self.shape0[self.axes.index("S")] in (3, 4)) else "fluor"

    def _channel_index(self) -> Optional[int]:
        if self.channel is None:
            return 0 if "C" in self.axes else None
        if isinstance(self.channel, int):
            return self.channel
        names = [n.lower() for n in self.channel_names]
        for i, n in enumerate(names):
            if str(self.channel).lower() in n:
                return i
        raise KeyError(f"channel '{self.channel}' not in {self.channel_names}")

    def read(self, target_um: float) -> tuple:
        """Return (2-D or RGB array, effective µm/px, L) where L is the 3 x 3 matrix that maps pixel indices of the
        returned array to pixel indices of the full-resolution image.
        WHY a matrix and not one factor: a resized pixel covers several full-resolution pixels, so its centre lies at
        full = f * (x + 0.5) - 0.5, not at f * x, and rounding the new size makes f differ slightly in x and y. Using
        f * x alone (as up to v0.3.0) shifts every keypoint by (f - 1) / 2 pixels: about 0.1 µm at 0.5 µm/px and
        about 1.9 µm at 4 µm/px, in each image's own frame, so the two shifts add when the images are rotated against
        each other."""
        if self.pixel_size is None:
            raise ValueError(f"{self.path}: pixel size unknown — pass pixel_size_um")
        best = 0
        for i, lv in enumerate(self.levels):
            f = self.W / lv.shape[lv.axes.index("X")]
            if self.pixel_size * f <= target_um * 1.001:
                best = i
        lv = self.levels[best]
        arr = lv.asarray()
        axes = lv.axes
        if "C" in axes and self.kind != "rgb":
            if self.channel == "all":           # tissue landscape: mean of per-channel normalized images
                arr = np.mean([_norm01(c) for c in np.moveaxis(arr, axes.index("C"), 0)], axis=0)
            else:
                arr = np.take(arr, self._channel_index(), axis=axes.index("C"))
            axes = axes.replace("C", "")
        for a in [a for a in axes if a not in "YXS"]:
            arr = np.take(arr, 0, axis=axes.index(a))
            axes = axes.replace(a, "")
        if axes.startswith("S"):                         # (S, Y, X) -> (Y, X, S)
            arr = np.moveaxis(arr, 0, -1)
        f_level = self.W / arr.shape[1]
        cur_um = self.pixel_size * f_level
        scale = cur_um / target_um
        if abs(scale - 1) > 1e-3:
            new = (max(1, int(round(arr.shape[1] * scale))), max(1, int(round(arr.shape[0] * scale))))
            arr = cv2.resize(arr, new, interpolation=cv2.INTER_AREA)
        return arr, target_um, level_map(self.W / arr.shape[1], self.H / arr.shape[0])

    def close(self):
        self.tf.close()


def level_map(fx: float, fy: Optional[float] = None) -> np.ndarray:
    """Pixel indices of a down-sampled level -> pixel indices of the full-resolution image (pixel-centre exact)."""
    fy = fx if fy is None else fy
    return np.array([[fx, 0.0, (fx - 1.0) / 2.0], [0.0, fy, (fy - 1.0) / 2.0], [0.0, 0.0, 1.0]])


def find_xenium_channels(xenium_dir: str) -> list:
    """All morphology_focus channel files (XOA ≥ 2.0: DAPI, boundary, interior RNA, interior protein);
    used by the 'tissue' signal. XOA 1.x bundles return only the DAPI file."""
    files = sorted(glob.glob(os.path.join(xenium_dir, "morphology_focus", "*.ome.tif")))
    return files or [find_xenium_dapi(xenium_dir)[0]]


def find_xenium_dapi(xenium_dir: str) -> tuple:
    """Locate the DAPI morphology image and pixel size in a Xenium output bundle.
    XOA ≥ 2.0: morphology_focus/morphology_focus_0000.ome.tif (DAPI); XOA 1.x: morphology_focus.ome.tif.
    Pixel size from experiment.xenium ('pixel_size'), default 0.2125 µm."""
    cands = (sorted(glob.glob(os.path.join(xenium_dir, "morphology_focus", "*0000*.ome.tif"))) +
             glob.glob(os.path.join(xenium_dir, "morphology_focus.ome.tif")) +
             glob.glob(os.path.join(xenium_dir, "morphology_mip.ome.tif")) +
             glob.glob(os.path.join(xenium_dir, "morphology.ome.tif")))
    if not cands:
        raise FileNotFoundError(f"no morphology image found in {xenium_dir}")
    px = None
    exp = os.path.join(xenium_dir, "experiment.xenium")
    if os.path.exists(exp):
        try:
            px = float(read_json(exp)["pixel_size"])
        except Exception:
            px = None
    if px is None:                                   # next best: the OME header of the image itself
        try:
            with tifffile.TiffFile(cands[0]) as tf_:
                px = _ome_pixel_size(tf_)
        except Exception:
            px = None
    if px is None:
        px = 0.2125
        warnings.warn(f"{xenium_dir}: pixel size not found in experiment.xenium or the OME header; "
                      "assuming 0.2125 µm/px (the Xenium value)")
    return cands[0], px


# =============================================================================================
# 2. Pre-processing to a common "nuclear" signal
# =============================================================================================

def _norm01(x: np.ndarray, lo: float = 1.0, hi: float = 99.8) -> np.ndarray:
    x = x.astype(np.float32)
    a, b = np.percentile(x, [lo, hi])
    return np.clip((x - a) / max(b - a, 1e-6), 0, 1)


def nuclear_signal(arr: np.ndarray, kind: str) -> np.ndarray:
    """DAPI / IF channel -> normalized intensity; H&E RGB -> haematoxylin optical density."""
    if kind == "rgb":
        from skimage.color import rgb2hed
        rgb = arr[..., :3]
        if rgb.dtype != np.uint8:
            rgb = (_norm01(rgb, 0.1, 99.9) * 255).astype(np.uint8)
        hema = rgb2hed(rgb)[..., 0]
        return _norm01(hema)
    return _norm01(arr)


def landscape_signal(arr: np.ndarray, kind: str, um_per_px: float, smooth_um: float = 8.0) -> np.ndarray:
    """Tissue landscape: H&E -> total optical density (all stains, not only haematoxylin);
    fluorescence -> intensity (callers pass the mean of all channels). Smoothed at ~8 µm so single
    nuclei vanish and tissue architecture (outline, ducts, vessels, stroma) dominates."""
    if kind == "rgb":
        rgb = arr[..., :3].astype(np.float32)
        if arr.dtype != np.uint8:
            rgb = _norm01(rgb, 0.1, 99.9) * 255
        base = _norm01(-np.log((rgb + 1.0) / 256.0).sum(-1))
    else:
        base = _norm01(arr)
    return _norm01(cv2.GaussianBlur(base, (0, 0), max(smooth_um / um_per_px, 0.5)), 1, 99.5)


def prep_signal(arr: np.ndarray, kind: str, signal: str, um_per_px: float) -> np.ndarray:
    return nuclear_signal(arr, kind) if signal == "dapi" else landscape_signal(arr, kind, um_per_px)


def tissue_density(sig: np.ndarray, sigma_px: float = 2.0) -> np.ndarray:
    """Smoothed signal with background removed — robust to modality differences at coarse scale."""
    g = cv2.GaussianBlur(sig, (0, 0), sigma_px)
    t = np.percentile(g, 60)
    return np.clip(g - t, 0, None)


TISSUE_MASK = dict(smooth_um=16.0, frac=0.15)      # HEURISTIC, set on the test regions (see benchmarks/README.md)


def tissue_mask(sig: np.ndarray, um_per_px: float, smooth_um: Optional[float] = None,
                frac: Optional[float] = None) -> np.ndarray:
    """Where the image holds tissue: the signal smoothed over ~16 µm is above 15 % of its own 95th percentile.
    WHY not a percentile of the image (as up to v0.3.0, where 'tissue' was the brightest 40 % of each image): that
    marks 40 % of ANY image, so the overlap of two such masks measured how alike the texture of two images is, not
    whether the tissue of one lies on the tissue of the other. It gave four false FAIL grades in 28 good fits. A
    level relative to the bright part of the image keeps the whole frame when the frame is all tissue."""
    smooth_um = TISSUE_MASK["smooth_um"] if smooth_um is None else smooth_um
    frac = TISSUE_MASK["frac"] if frac is None else frac
    g = cv2.GaussianBlur(sig.astype(np.float32), (0, 0), max(smooth_um / um_per_px, 0.5))
    hi = float(np.percentile(g, 95))
    return g > frac * hi if hi > 0 else np.zeros(g.shape, bool)


def to_u8_clahe(sig: np.ndarray) -> np.ndarray:
    u8 = (np.clip(sig, 0, 1) * 255).astype(np.uint8)
    return cv2.createCLAHE(clipLimit=2.0, tileGridSize=(8, 8)).apply(u8)


# =============================================================================================
# 3. Geometry helpers
# =============================================================================================

def S(k: float) -> np.ndarray:
    return np.diag([k, k, 1.0])


def T(tx: float, ty: float) -> np.ndarray:
    m = np.eye(3)
    m[0, 2], m[1, 2] = tx, ty
    return m


def R(deg: float, cx: float = 0.0, cy: float = 0.0) -> np.ndarray:
    a = math.radians(deg)
    r = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1.0]])
    return T(cx, cy) @ r @ T(-cx, -cy)


def F_x(cx: float = 0.0) -> np.ndarray:
    """Mirror across the vertical line x = cx."""
    return T(cx, 0) @ np.diag([-1.0, 1.0, 1.0]) @ T(-cx, 0)


def apply(M: np.ndarray, pts: np.ndarray) -> np.ndarray:
    """Map (x, y) points with a 3 x 3 matrix. An affine matrix has the bottom row 0 0 1; a homography (for example a
    reference exported from Xenium Explorer) is divided by its third coordinate."""
    p = np.c_[np.asarray(pts, float), np.ones(len(pts))]
    q = p @ np.asarray(M, float).T
    return q[:, :2] / q[:, 2:3]


def fit_similarity(src: np.ndarray, dst: np.ndarray, allow_reflection: bool = True) -> np.ndarray:
    """Least-squares similarity (rotation, uniform scale, translation, optional reflection)
    mapping src -> dst — Umeyama (1991); equivalent in 2-D to the Horn (1987) solution used by
    Xenium Explorer."""
    src, dst = np.asarray(src, float), np.asarray(dst, float)
    mu_s, mu_d = src.mean(0), dst.mean(0)
    xs, xd = src - mu_s, dst - mu_d
    cov = xd.T @ xs / len(src)
    U, D, Vt = np.linalg.svd(cov)
    Sd = np.eye(2)
    # Two points, or points on one line, do not say whether the image is mirrored (the second singular value is 0 and
    # the SVD then returns a mirrored or an unmirrored fit at random). In that case the unmirrored fit is returned.
    collinear = D[1] <= 1e-9 * max(D[0], 1e-30)
    if (collinear or not allow_reflection) and np.linalg.det(U) * np.linalg.det(Vt) < 0:
        Sd[1, 1] = -1
    Rm = U @ Sd @ Vt
    var_s = (xs ** 2).sum() / len(src)
    scale = np.trace(np.diag(D) @ Sd) / max(var_s, 1e-12)
    M = np.eye(3)
    M[:2, :2] = scale * Rm
    M[:2, 2] = mu_d - scale * Rm @ mu_s
    return M


def fit_affine(src: np.ndarray, dst: np.ndarray) -> np.ndarray:
    A = np.c_[np.asarray(src, float), np.ones(len(src))]
    sol, *_ = np.linalg.lstsq(A, np.asarray(dst, float), rcond=None)
    M = np.eye(3)
    M[:2, :] = sol.T
    return M


def ransac_fit(src: np.ndarray, dst: np.ndarray, model: str, thresh: float, iters: int = 2000,
               seed: int = 0) -> tuple:
    """RANSAC around fit_similarity / fit_affine. Returns (M, inlier mask)."""
    rng = np.random.default_rng(seed)
    n = len(src)
    k = 2 if model == "similarity" else 3
    fit = (lambda a, b: fit_similarity(a, b)) if model == "similarity" else fit_affine
    if n < k:
        raise ValueError(f"need ≥ {k} correspondences, got {n}")
    best_inl = np.zeros(n, bool)
    FLIP = np.diag([1.0, -1.0, 1.0])
    for _ in range(iters if n > k else 1):
        idx = rng.choice(n, k, replace=False)
        try:
            if model == "similarity":   # two points fit both an unmirrored and a mirrored similarity: try both
                cands = [fit_similarity(src[idx], dst[idx], allow_reflection=False),
                         fit_similarity(apply(FLIP, src[idx]), dst[idx], allow_reflection=False) @ FLIP]
            else:
                cands = [fit(src[idx], dst[idx])]
        except np.linalg.LinAlgError:
            continue
        for M in cands:
            inl = np.linalg.norm(apply(M, src) - dst, axis=1) < thresh
            if inl.sum() > best_inl.sum():
                best_inl = inl
    if best_inl.sum() < k:
        best_inl[:] = True
    M = fit(src[best_inl], dst[best_inl])
    inl = np.linalg.norm(apply(M, src) - dst, axis=1) < thresh
    if inl.sum() >= k:
        M = fit(src[inl], dst[inl])
    return M, inl


def decompose(M: np.ndarray) -> dict:
    A = M[:2, :2]
    det = np.linalg.det(A)
    rot = math.degrees(math.atan2(A[1, 0], A[0, 0]))
    sv = np.linalg.svd(A, compute_uv=False)          # anisotropy = largest / smallest stretch (1 for a similarity)
    return {"scale": float(math.sqrt(abs(det))), "rotation_deg": rot, "reflection": bool(det < 0),
            "tx": float(M[0, 2]), "ty": float(M[1, 2]), "anisotropy": float(sv[0] / max(sv[-1], 1e-12))}


def warp(img: np.ndarray, M: np.ndarray, shape_hw: tuple) -> np.ndarray:
    """Warp img with M (img coords -> output coords) into an output of shape (H, W)."""
    return cv2.warpAffine(img, M[:2].astype(np.float64), (int(shape_hw[1]), int(shape_hw[0])),
                          flags=cv2.INTER_LINEAR, borderValue=0)


def ncc(a: np.ndarray, b: np.ndarray, mask: Optional[np.ndarray] = None) -> float:
    m = (a > 0) | (b > 0) if mask is None else mask
    if m.sum() < 50:
        return 0.0
    x, y = a[m].astype(float), b[m].astype(float)
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / (math.sqrt((x * x).sum() * (y * y).sum()) + 1e-12))


# =============================================================================================
# 4. Registration stages
# =============================================================================================

def _xcorr_shift(fixed: np.ndarray, moving: np.ndarray) -> tuple:
    """Translation maximizing cross-correlation of zero-mean images (FFT). Returns (dx, dy, score)
    where moving shifted by (dx, dy) best overlaps fixed."""
    H = fixed.shape[0] + moving.shape[0]
    W = fixed.shape[1] + moving.shape[1]
    f = np.zeros((H, W), np.float32)
    m = np.zeros((H, W), np.float32)
    f[:fixed.shape[0], :fixed.shape[1]] = fixed - fixed.mean()
    m[:moving.shape[0], :moving.shape[1]] = moving - moving.mean()
    Ff, Fm = np.fft.rfft2(f), np.fft.rfft2(m)
    cc = np.fft.irfft2(Ff * np.conj(Fm), s=(H, W))
    iy, ix = np.unravel_index(np.argmax(cc), cc.shape)
    # index d < fixed size means "moving shifted by +d"; larger indices are the negative shifts (d - padded size).
    # (Up to v0.3.0 the split was at half the padded size, which is right only when both images have the same size.)
    dy = iy if iy < fixed.shape[0] else iy - H
    dx = ix if ix < fixed.shape[1] else ix - W
    norm = math.sqrt(float((fixed - fixed.mean()) .__pow__(2).sum()) * float((moving - moving.mean()).__pow__(2).sum())) + 1e-12
    return dx, dy, float(cc.max() / norm)


def coarse_search(fix_d: np.ndarray, mov_d: np.ndarray, angle_step: float = 5.0,
                  allow_flip: bool = True, accept=None) -> tuple:
    """Exhaustive rotation (+ mirror) search with FFT translation at coarse resolution.
    Both images are at the SAME µm/px. Returns (M_mov2fix in coarse px, score, table).
    accept: optional callable(M_coarse) -> bool restricting which orientations may win (piecewise prior)."""
    h, w = mov_d.shape
    cx, cy = w / 2, h / 2
    diag = int(math.ceil(math.hypot(h, w)))
    canvas_off = T((diag - w) / 2, (diag - h) / 2)
    rows = []

    def evaluate(angle, flip):
        M = R(angle, diag / 2, diag / 2) @ canvas_off @ (F_x(cx) if flip else np.eye(3))
        rot = warp(mov_d, M, (diag, diag))
        dx, dy, sc = _xcorr_shift(fix_d, rot)
        return T(dx, dy) @ M, sc

    best = (None, -1, 0, False)
    flips = (False, True) if allow_flip else (False,)
    for flip in flips:
        for a in np.arange(0, 360, angle_step):
            M, sc = evaluate(a, flip)
            ok = accept is None or accept(M)
            if ok:
                rows.append({"angle": a, "flip": flip, "score": sc})
            if ok and sc > best[1]:
                best = (M, sc, a, flip)
    if best[0] is None:
        raise RuntimeError("coarse search: no orientation passed the prior")
    a0, f0 = best[2], best[3]
    for a in np.arange(a0 - angle_step, a0 + angle_step + 1e-9, 1.0):
        M, sc = evaluate(a, f0)
        if sc > best[1] and (accept is None or accept(M)):
            best = (M, sc, a, f0)
    return best[0], best[1], pd.DataFrame(rows)


def orientation_ambiguity(ctab: pd.DataFrame, min_sep_deg: float = 20.0) -> float:
    """Score of the best DISTINCT orientation (≥ min_sep_deg away, or opposite mirror state) divided by
    the best score. Values near 1 mean the tissue looks alike in two orientations (near-symmetric
    shape, smooth landscape) — the automatic answer may be a wrong rotation / flip."""
    b = ctab.loc[ctab["score"].idxmax()]
    d = (ctab["angle"] - b["angle"]).abs() % 360
    d = np.minimum(d, 360 - d)
    other = ctab[(d >= min_sep_deg) | (ctab["flip"] != b["flip"])]
    return float(other["score"].max() / b["score"]) if len(other) and b["score"] > 0 else np.nan


def edge_signal(x: np.ndarray, sigma_px: float = 1.0) -> np.ndarray:
    """Gradient magnitude — sharpens tissue boundaries, duct and vessel walls so tile matching on the
    tissue landscape is position-specific rather than matching smooth, self-similar intensity."""
    g = cv2.GaussianBlur(x.astype(np.float32), (0, 0), sigma_px)
    return _norm01(cv2.magnitude(cv2.Sobel(g, cv2.CV_32F, 1, 0), cv2.Sobel(g, cv2.CV_32F, 0, 1)))


def sift_refine(fix_s: np.ndarray, mov_warped_s: np.ndarray, ratio: float, thresh_px: float,
                seed: int = 0) -> tuple:
    """SIFT + ratio test + RANSAC similarity between fixed and (already roughly) warped moving
    image at the same resolution. Returns (correction M in that frame, n_inliers)."""
    sift = cv2.SIFT_create(nfeatures=8000)
    k1, d1 = sift.detectAndCompute(to_u8_clahe(fix_s), None)
    k2, d2 = sift.detectAndCompute(to_u8_clahe(mov_warped_s), None)
    if d1 is None or d2 is None or len(k1) < 10 or len(k2) < 10:
        return np.eye(3), 0
    matches = cv2.BFMatcher(cv2.NORM_L2).knnMatch(d2, d1, k=2)
    good = [m for m, n in (p for p in matches if len(p) == 2) if m.distance < ratio * n.distance]
    if len(good) < 6:
        return np.eye(3), 0
    src = np.float32([k2[m.queryIdx].pt for m in good])
    dst = np.float32([k1[m.trainIdx].pt for m in good])
    near = np.linalg.norm(src - dst, axis=1) < max(fix_s.shape) * 0.15   # coarse step already close
    if near.sum() >= 6:
        src, dst = src[near], dst[near]
    M, inl = ransac_fit(src, dst, "similarity", thresh_px, iters=2000, seed=seed)
    return M, int(inl.sum())


def _plausible_correction(M, max_scale_change: float = 2.0) -> bool:
    """A feature-match correction on top of the coarse fit should be a small change: finite, invertible, and not
    changing the scale by more than a factor of max_scale_change. WHY: with a wrong moving pixel size, features can
    match in a degenerate way (scale near 0), which made the next step fail with a singular matrix."""
    M = np.asarray(M, float)
    if M.shape != (3, 3) or not np.all(np.isfinite(M)) or abs(np.linalg.det(M[:2, :2])) < 1e-9:
        return False
    s = decompose(M)["scale"]
    return 1 / max_scale_change < s < max_scale_change


def tile_keypoints(fsig: np.ndarray, ffac: np.ndarray, msig: np.ndarray, mfac: np.ndarray, M_full: np.ndarray,
                   p: AlignParams, tag: str = "") -> pd.DataFrame:
    """Phase-correlate tiles spread over the tissue (images already at p.tile_um and pre-processed
    with the chosen signal). Returns keypoint pairs in FULL-resolution pixels of each image
    (fixed_x, fixed_y, moving_x, moving_y, quality)."""
    from skimage.registration import phase_cross_correlation
    # moving tile-level px -> fixed tile-level px
    M_lv = np.linalg.inv(ffac) @ M_full @ mfac          # ffac, mfac: level px -> full-resolution px (level_map)
    dens = tissue_density(cv2.resize(fsig, None, fx=0.1, fy=0.1, interpolation=cv2.INTER_AREA), 2)
    H, W = fsig.shape
    ts = p.tile_size_px
    rows = []
    gx = np.linspace(ts, W - ts, p.n_tiles_grid)
    gy = np.linspace(ts, H - ts, p.n_tiles_grid)
    Minv = np.linalg.inv(M_lv)
    for cy in gy:
        for cx in gx:
            if dens[min(int(cy * 0.1), dens.shape[0] - 1), min(int(cx * 0.1), dens.shape[1] - 1)] <= 0:
                continue
            x0, y0 = int(cx - ts / 2), int(cy - ts / 2)
            ftile = fsig[y0:y0 + ts, x0:x0 + ts]
            if ftile.shape != (ts, ts) or ftile.std() < 0.02:
                continue
            # warp only the needed moving crop into the tile frame
            corners = apply(Minv, np.array([[x0, y0], [x0 + ts, y0], [x0, y0 + ts], [x0 + ts, y0 + ts]]))
            mx0, my0 = np.floor(corners.min(0)).astype(int) - 8
            mx1, my1 = np.ceil(corners.max(0)).astype(int) + 8
            if mx1 <= 0 or my1 <= 0 or mx0 >= msig.shape[1] or my0 >= msig.shape[0]:
                continue
            crop = msig[max(my0, 0):my1, max(mx0, 0):mx1]
            Mt = T(-x0, -y0) @ M_lv @ T(max(mx0, 0), max(my0, 0))
            mtile = warp(crop, Mt, (ts, ts))
            if mtile.std() < 0.02:
                continue
            shift, err, _ = phase_cross_correlation(ftile, mtile, upsample_factor=10, normalization=None)
            dy, dx = shift
            if abs(dx) > ts / 3 or abs(dy) > ts / 3:
                continue
            q = ncc(ftile, np.roll(np.roll(mtile, int(round(dy)), 0), int(round(dx)), 1), np.ones_like(ftile, bool))
            if q < p.min_tile_quality:
                continue
            fpt = np.array([[cx, cy]])
            mpt = apply(Minv, fpt - np.array([[dx, dy]]))
            f_full, m_full = apply(ffac, fpt)[0], apply(mfac, mpt)[0]
            rows.append({"fixed_x": f_full[0], "fixed_y": f_full[1],
                         "moving_x": m_full[0], "moving_y": m_full[1], "quality": q})
    log(f"tile keypoints: {len(rows)} accepted of {p.n_tiles_grid ** 2} candidates", tag)
    return pd.DataFrame(rows)


# =============================================================================================
# 5. One moving image end to end
# =============================================================================================

SIGNAL_STAGES = {  # signal used at (coarse, feature, tiles)
    "dapi": ("dapi", "dapi", "dapi"),
    "tissue": ("tissue", "tissue", "tissue"),
    "hybrid": ("tissue", "tissue", "dapi"),
}
TISSUE_OVERRIDES = dict(feature_um=4.0, tile_um=4.0, tile_size_px=128, n_tiles_grid=6, min_tile_quality=0.15)


def align_image(fixed_path: str, fixed_px_um: float, moving_path: str, moving_kind: str = "auto",
                moving_channel: Optional[object] = None, moving_px_um: Optional[float] = None,
                serial: bool = False, params: Optional[AlignParams] = None, tag: str = "",
                signal: str = "dapi", fixed_extra_paths: Sequence[str] = (),
                init_landmarks: Optional[pd.DataFrame] = None, refine: bool = True,
                fixed_mask: Optional[dict] = None, orientation_prior: Optional[dict] = None,
                init_matrix: Optional[np.ndarray] = None) -> dict:
    """Align one moving image to the Xenium DAPI image.

    init_matrix: a 3 x 3 matrix (moving px -> Xenium px) to start from instead of the rotation search or
    init_landmarks. With refine=False it is the final transform and only the QC is computed for it (used by
    rewrite_after_refit after a hand correction); init_landmarks, if also given, are then kept as the keypoints.

    orientation_prior: {'M': moving->Xenium px matrix (e.g. the global fit), 'range_deg': 30, 'max_shift_um': 500}.
    The coarse search then keeps only orientations with the prior's mirror state and rotation within ±range_deg; with
    fixed_mask, the MOVING image is also restricted to where the prior puts this piece (+ max_shift_um), so a
    similar-looking neighbouring piece cannot be matched instead (HEURISTIC 500 µm). WHY: a single tissue piece
    is often near-symmetric (ellipse-like), so on its own a 180° turn or mirror scores as well as the truth; the
    whole section's fit fixes the slide orientation, and pieces move only modestly relative to it (HEURISTIC 30°).

    fixed_mask: one tissue piece from segment_tissue_pieces() ({'mask', 'um', 'dilate_um', 'bbox_px', ...}).
    The Xenium image is zeroed outside the (dilated) piece at every resolution, so the fit is driven by that
    piece only; the moving image is NOT masked, so the search finds wherever that piece lies on the moving slide.

    signal: 'dapi' | 'tissue' | 'hybrid' | 'auto' (see module docstring). fixed_extra_paths: other
    Xenium morphology channels for the 'tissue' landscape (find_xenium_channels).
    init_landmarks: DataFrame (fixed_x, fixed_y, moving_x, moving_y; full-res px) from
    load_landmark_pairs(). With refine=True it replaces the automatic rotation search and the
    feature / tile steps refine it; with refine=False it is the final transform.
    Returns a dict with M_mov2fix_px, keypoints, QC metrics, images for plotting."""
    if signal == "auto":
        return align_image_auto(fixed_path, fixed_px_um, moving_path, moving_kind, moving_channel, moving_px_um,
                                serial, params, tag, fixed_extra_paths, init_landmarks, refine, fixed_mask=fixed_mask,
                                orientation_prior=orientation_prior, init_matrix=init_matrix)
    if signal not in SIGNAL_STAGES:
        raise ValueError("signal must be 'dapi', 'tissue', 'hybrid' or 'auto'")
    p = params or AlignParams()
    if params is None:
        if serial:
            p = AlignParams(**{**asdict(p), **SERIAL_OVERRIDES})
        if signal in ("tissue", "hybrid"):
            ov = dict(TISSUE_OVERRIDES)
            if signal == "hybrid":                       # tiles stay on nuclei at fine resolution
                ov = {"feature_um": TISSUE_OVERRIDES["feature_um"]}
            p = AlignParams(**{**asdict(p), **ov,
                               "ransac_thresh_um": max(p.ransac_thresh_um, 30.0 if signal == "tissue" else p.ransac_thresh_um)})
    st_coarse, st_feat, st_tile = SIGNAL_STAGES[signal]
    t0 = time.time()
    fixed = PyramidImage(fixed_path, fixed_px_um, kind="fluor")
    extras = [PyramidImage(f, fixed_px_um, kind="fluor") for f in fixed_extra_paths if f != fixed_path]
    moving = PyramidImage(moving_path, moving_px_um, kind=moving_kind, channel=moving_channel)
    mk = moving.kind
    moving_all = PyramidImage(moving_path, moving_px_um, kind=mk, channel="all") if mk != "rgb" else moving

    def rd_fixed(um, sig):
        arr, _, fac = fixed.read(um)
        if sig == "tissue" and extras:
            stack = [_norm01(arr)] + [_norm01(cv2.resize(e.read(um)[0], (arr.shape[1], arr.shape[0]))) for e in extras]
            arr = np.mean(stack, axis=0)
        out = prep_signal(arr, "fluor", sig, um)
        if fixed_mask is not None:                     # piecewise: keep only this tissue piece (+ margin)
            out = out * _piece_mask_at(fixed_mask, out.shape)
        return out, fac

    def rd_moving(um, sig):
        arr, _, fac = (moving_all if sig == "tissue" else moving).read(um)
        out = prep_signal(arr, mk, sig, um)
        if fixed_mask is not None and orientation_prior is not None:   # where the prior puts this piece (+ max shift)
            out = out * _moving_piece_mask(fixed_mask, orientation_prior, fixed_px_um, fac, out.shape)
        return out, fac

    est_px = moving.pixel_size is None
    fd_sig, ffac_c = rd_fixed(p.coarse_um, st_coarse)
    fd = tissue_density(fd_sig)
    if est_px:                       # unknown pixel size: estimate from tissue-area ratio
        a0 = max(1.0, p.coarse_um / 4)
        moving.pixel_size = moving_all.pixel_size = 1.0
        md0 = tissue_density(rd_moving(a0, st_coarse)[0])
        ratio = math.sqrt((fd > 0).sum() * p.coarse_um ** 2 / max((md0 > 0).sum(), 1)) / a0
        moving.pixel_size = moving_all.pixel_size = ratio
        log(f"moving pixel size unknown -> estimated {ratio:.3f} µm/px from tissue area", tag)
    md_sig, mfac_c = rd_moving(p.coarse_um, st_coarse)
    md = tissue_density(md_sig)
    ambiguity = np.nan
    M_init = None
    have_lm = init_landmarks is not None and len(init_landmarks) >= 2
    if init_landmarks is not None and not have_lm and init_matrix is None:
        warnings.warn(f"{len(init_landmarks)} landmark pair(s) given; at least 2 are needed, so they are ignored")
    if init_matrix is not None or have_lm:
        if have_lm:
            src = init_landmarks[["moving_x", "moving_y"]].to_numpy(float)
            dst = init_landmarks[["fixed_x", "fixed_y"]].to_numpy(float)
        else:
            src = dst = np.zeros((0, 2))
        if init_matrix is not None:
            M_full = np.asarray(init_matrix, float).copy()
        else:
            M_full = fit_similarity(src, dst) if (len(src) < 3 or p.model == "similarity") else fit_affine(src, dst)
        M_init = M_full.copy()
        ncc_coarse = ncc(fd, warp(md, np.linalg.inv(ffac_c) @ M_full @ mfac_c, fd.shape))
        log(f"initialized from {'a given matrix' if init_matrix is not None else f'{len(src)} user landmarks'} "
            f"(refine={refine}), NCC {ncc_coarse:.3f}", tag)
    else:
        accept = None
        if orientation_prior is not None:
            d_pr = decompose(orientation_prior["M"])
            rng_deg = float(orientation_prior.get("range_deg", 30.0))

            def accept(Mc_, d_pr=d_pr, rng_deg=rng_deg):
                d_ = decompose(ffac_c @ Mc_ @ np.linalg.inv(mfac_c))
                dd = abs((d_["rotation_deg"] - d_pr["rotation_deg"] + 180) % 360 - 180)
                return d_["reflection"] == d_pr["reflection"] and dd <= rng_deg
        Mc, cscore, ctab = coarse_search(fd, md, p.coarse_angle_step, p.allow_flip, accept=accept)
        ambiguity = orientation_ambiguity(ctab)
        M_full = ffac_c @ Mc @ np.linalg.inv(mfac_c)
        ncc_coarse = ncc(fd, warp(md, Mc, fd.shape))
        d0 = decompose(M_full)
        log(f"coarse [{st_coarse}]: score {cscore:.3f}, NCC {ncc_coarse:.3f}, {d0['rotation_deg']:.1f}°, "
            f"flip={d0['reflection']}", tag)
    fs, ffac_f = rd_fixed(p.feature_um, st_feat)
    ms, mfac_f = rd_moving(p.feature_um, st_feat)
    n_inl, n_kp_inl, rmse_um = 0, 0, np.nan
    if M_init is not None and not refine:
        kp = (init_landmarks[["fixed_x", "fixed_y", "moving_x", "moving_y"]].copy() if have_lm else
              pd.DataFrame(columns=["fixed_x", "fixed_y", "moving_x", "moving_y"], dtype=float))
        kp["quality"] = 1.0
        kp["inlier"] = True
        if len(kp):
            res_ = np.linalg.norm(apply(M_full, kp[["moving_x", "moving_y"]].to_numpy()) - kp[["fixed_x", "fixed_y"]].to_numpy(), axis=1)
            n_kp_inl, rmse_um = len(kp), float(np.sqrt((res_ ** 2).mean()) * fixed_px_um)
    else:
        M_lv = np.linalg.inv(ffac_f) @ M_full @ mfac_f
        Mcorr, n_inl = sift_refine(fs, warp(ms, M_lv, fs.shape), p.sift_ratio, p.ransac_thresh_um / p.feature_um, p.seed)
        ok = n_inl >= p.min_feature_inliers and _plausible_correction(Mcorr)
        if ok:
            M_full = ffac_f @ Mcorr @ M_lv @ np.linalg.inv(mfac_f)
        log(f"SIFT [{st_feat}]: {n_inl} inliers{'' if ok else ' (kept previous)'}", tag)
        if st_tile == st_feat and abs(p.tile_um - p.feature_um) < 1e-9:
            ft, ffac_t, mt, mfac_t = fs, ffac_f, ms, mfac_f
        else:
            ft, ffac_t = rd_fixed(p.tile_um, st_tile)
            mt, mfac_t = rd_moving(p.tile_um, st_tile)
        if st_tile == "tissue":
            ft, mt = edge_signal(ft), edge_signal(mt)
        kp = tile_keypoints(ft, ffac_t, mt, mfac_t, M_full, p, tag)
        need = (3 if p.model == "affine" else 2) + 2
        if len(kp) >= need:
            src = kp[["moving_x", "moving_y"]].to_numpy()
            dst = kp[["fixed_x", "fixed_y"]].to_numpy()
            thr_px = p.ransac_thresh_um / fixed_px_um
            Mf, inl = ransac_fit(src, dst, p.model, thr_px, p.ransac_iters, p.seed)
            if p.model == "similarity" and decompose(Mf)["reflection"] != decompose(M_full)["reflection"]:
                Mf, inl = M_full, np.linalg.norm(apply(M_full, src) - dst, axis=1) < thr_px
            n_kp_inl = int(inl.sum())
            if n_kp_inl >= need:
                M_full = Mf
                res_ = np.linalg.norm(apply(M_full, src[inl]) - dst[inl], axis=1) * fixed_px_um
                rmse_um = float(np.sqrt((res_ ** 2).mean()))
            kp["inlier"] = inl
        else:
            kp["inlier"] = False
    # ---- guard: refinement must not move the user's landmarks away
    lm_dev = np.nan
    reverted = False
    if M_init is not None and refine and have_lm:
        lsrc = init_landmarks[["moving_x", "moving_y"]].to_numpy(float)
        ldst = init_landmarks[["fixed_x", "fixed_y"]].to_numpy(float)
        dev_init = float(np.median(np.linalg.norm(apply(M_init, lsrc) - ldst, axis=1)) * fixed_px_um)
        lm_dev = float(np.median(np.linalg.norm(apply(M_full, lsrc) - ldst, axis=1)) * fixed_px_um)
        tol = max(3 * dev_init, 50.0 if (serial or signal == "tissue") else 15.0)
        if lm_dev > tol:
            log(f"refinement moved user landmarks by {lm_dev:.0f} µm (> {tol:.0f}) — reverting to landmark fit", tag)
            M_full, reverted = M_init, True
            kp = init_landmarks[["fixed_x", "fixed_y", "moving_x", "moving_y"]].copy()
            kp["quality"], kp["inlier"] = 1.0, True
            r_ = np.linalg.norm(apply(M_full, lsrc) - ldst, axis=1)
            n_kp_inl, rmse_um = len(kp), float(np.sqrt((r_ ** 2).mean()) * fixed_px_um)
    if M_init is not None and have_lm and not np.isfinite(rmse_um):      # report landmark residual when tiles were too few
        lsrc = init_landmarks[["moving_x", "moving_y"]].to_numpy(float)
        ldst = init_landmarks[["fixed_x", "fixed_y"]].to_numpy(float)
        rmse_um = float(np.sqrt((np.linalg.norm(apply(M_full, lsrc) - ldst, axis=1) ** 2).mean()) * fixed_px_um)
    # ---- QC on the feature-level images
    M_lv = np.linalg.inv(ffac_f) @ M_full @ mfac_f
    mw = warp(ms, M_lv, fs.shape)
    if fixed_mask is not None:
        # overlap judged inside this piece's region only, on UNMASKED images (a masked image has no meaningful
        # background level for tissue_density)
        fs_un = prep_signal(fixed.read(p.feature_um)[0], "fluor", st_feat, p.feature_um)
        mw_un = warp(prep_signal(moving_all.read(p.feature_um)[0] if st_feat == "tissue" else moving.read(p.feature_um)[0],
                                 mk, st_feat, p.feature_um), M_lv, fs.shape)
        pm = _piece_mask_at(fixed_mask, fs.shape)
        fd_f, md_f = tissue_density(fs_un, 1.5) * pm, tissue_density(mw_un, 1.5) * pm
        tm_f, tm_m = tissue_mask(fs_un, p.feature_um) & (pm > 0), tissue_mask(mw_un, p.feature_um) & (pm > 0)
        mw = mw_un
    else:
        fd_f, md_f = tissue_density(fs, 1.5), tissue_density(mw, 1.5)
        tm_f, tm_m = tissue_mask(fs, p.feature_um), tissue_mask(mw, p.feature_um)
    # tissue_overlap: does the tissue of one image lie on the tissue of the other (tissue_mask); signal_overlap_iou: the pre-0.4.0 number
    # (overlap of the brightest 40 % of each image), kept for comparison and not used by any rule
    # = share of the SMALLER tissue area that lies on the other one (not intersection / union: an H&E usually shows
    # more tissue than the in situ DAPI image, which covers only the scanned region; on five whole sections with a
    # correct fit intersection / union was 0.50-0.91, this value 0.99-1.00; moved by 3 mm it was 0.42-0.74)
    overlap = float((tm_f & tm_m).sum() / max(min(tm_f.sum(), tm_m.sum()), 1))
    sig_overlap = float(((fd_f > 0) & (md_f > 0)).sum() / max(((fd_f > 0) | (md_f > 0)).sum(), 1))
    # residual of EVERY matched tile under the final fit, also those RANSAC rejected: a fit can pass with a part of
    # the tissue off, and only these numbers show it
    res_all = np.array([])
    if len(kp):
        res_all = np.linalg.norm(apply(M_full, kp[["moving_x", "moving_y"]].to_numpy(float))
                                 - kp[["fixed_x", "fixed_y"]].to_numpy(float), axis=1) * fixed_px_um
        kp["residual_um"] = res_all
    dec = decompose(M_full)
    qc = {"signal": signal, "init": "matrix" if init_matrix is not None else ("landmarks" if have_lm else "search"),
          "refine": refine,
          "ncc_coarse": ncc_coarse, "ncc_final": ncc(fd_f, md_f), "tissue_overlap": overlap,
          "signal_overlap_iou": sig_overlap,
          "sift_inliers": n_inl, "n_keypoints": len(kp), "n_keypoint_inliers": n_kp_inl,
          "keypoint_rmse_um": rmse_um,
          "keypoint_inlier_fraction": (n_kp_inl / len(kp)) if len(kp) else np.nan,
          "tile_residual_p90_um": float(np.percentile(res_all, 90)) if len(res_all) else np.nan,
          "tile_residual_max_um": float(res_all.max()) if len(res_all) else np.nan,
          "orientation_ambiguity": ambiguity,
          "landmark_deviation_um": lm_dev, "refinement_reverted": reverted,
          "expected_scale": (moving.pixel_size / fixed_px_um) if not est_px else np.nan, **dec,
          "model": p.model, "serial": serial, "pixel_size_estimated": est_px,
          "runtime_s": round(time.time() - t0, 1)}
    qc["status"], qc["reasons"] = _qc_status(qc, serial, coarse_tiles=serial or signal == "tissue")
    log(f"done [{signal}]: {qc['status']} ({qc['reasons'] or 'ok'}), RMSE {rmse_um:.1f} µm, {qc['runtime_s']} s", tag)
    out = {"M_mov2fix_px": M_full, "fixed_px_um": fixed_px_um, "moving_px_um": moving.pixel_size,
           "keypoints": kp, "qc": qc, "params": asdict(p), "fixed_path": fixed_path,
           "moving_path": moving_path, "moving_kind": mk, "moving_channel": moving_channel, "serial": serial,
           "fixed_extra_paths": [f for f in fixed_extra_paths if f != fixed_path],
           "qc_images": {"fixed": fs, "moving_warped": mw, "um_per_px": p.feature_um},
           "fixed_shape_px": (fixed.H, fixed.W), "moving_shape_px": (moving.H, moving.W)}
    for im in [fixed, moving, moving_all] + extras:
        try:
            im.close()
        except Exception:
            pass
    return out


def align_image_auto(fixed_path, fixed_px_um, moving_path, moving_kind="auto", moving_channel=None,
                     moving_px_um=None, serial=False, params=None, tag="", fixed_extra_paths=(),
                     init_landmarks=None, refine=True, candidates=("dapi", "tissue"), fixed_mask=None,
                     orientation_prior=None, init_matrix=None) -> dict:
    """Run several signals and keep the best: QC status (PASS > CHECK > FAIL), then lower keypoint
    RMSE (µm), then higher tissue overlap. All candidates' QC is kept in qc['signal_candidates']."""
    rank = {"PASS": 0, "CHECK": 1, "FAIL": 2}
    results, failed = [], []
    for sig in candidates:
        try:
            results.append(align_image(fixed_path, fixed_px_um, moving_path, moving_kind, moving_channel, moving_px_um,
                                       serial, params, f"{tag}|{sig}", sig, fixed_extra_paths, init_landmarks, refine,
                                       fixed_mask=fixed_mask, orientation_prior=orientation_prior,
                                       init_matrix=init_matrix))
        except Exception as e:
            log(f"signal '{sig}' failed: {e}", tag)
            failed.append(f"{sig}: ERROR ({e})")
    if not results:
        raise RuntimeError("all signals failed: " + "; ".join(failed))

    def key(r):
        q = r["qc"]
        rm = q["keypoint_rmse_um"] if np.isfinite(q["keypoint_rmse_um"]) else 1e9
        return (rank.get(q["status"], 3), rm, -q["tissue_overlap"])
    best = sorted(results, key=key)[0]
    # disagreement between candidate transforms over the tissue (µm in the Xenium frame)
    H, W = best["fixed_shape_px"]
    x0, y0, x1, y1 = fixed_mask["bbox_px"] if fixed_mask is not None else (0, 0, W, H)
    g = np.stack(np.meshgrid(np.linspace(x0 + 0.2 * (x1 - x0), x0 + 0.8 * (x1 - x0), 7),
                             np.linspace(y0 + 0.2 * (y1 - y0), y0 + 0.8 * (y1 - y0), 7)), -1).reshape(-1, 2)
    gm = apply(np.linalg.inv(best["M_mov2fix_px"]), g)
    dis = max([float(np.median(np.linalg.norm(apply(r["M_mov2fix_px"], gm) - g, axis=1)) * fixed_px_um)
               for r in results if r is not best] or [0.0])
    best["qc"]["signal_disagreement_um"] = dis
    tol = 50.0 if serial else 10.0
    if dis > tol:
        best["qc"]["reasons"] = "; ".join([x for x in [best["qc"]["reasons"],
                                           f"dapi and tissue solutions disagree by {dis:.0f} µm — review"] if x])
        best["qc"]["status"] = _grade(best["qc"]["reasons"].split("; "))
    best["qc"]["signal_candidates"] = "; ".join(
        f"{r['qc']['signal']}: {r['qc']['status']}, RMSE {r['qc']['keypoint_rmse_um']:.1f} µm, tissue overlap {r['qc']['tissue_overlap']:.2f}"
        for r in results)
    if failed:      # a candidate that crashed is reported, and the fit that is left was not cross-checked
        best["qc"]["signal_candidates"] += "; " + "; ".join(failed)
        best["qc"]["reasons"] = "; ".join([x for x in [best["qc"]["reasons"], "one signal failed to run — not cross-checked"] if x])
        best["qc"]["status"] = _grade(best["qc"]["reasons"].split("; "))
    best["qc"]["signal"] = f"auto->{best['qc']['signal']}"
    log(f"auto selected {best['qc']['signal']} ({best['qc']['signal_candidates']})", tag)
    return best


# =============================================================================================
# 5b. Piecewise alignment: one fit per tissue piece
# =============================================================================================
# WHY: a section can hold several tissue pieces (e.g. pancreas + adjacent organ fragments) that move independently
# between the Xenium run and post-Xenium staining (tears, floating fragments). One global similarity can then fit only
# one piece (seen on one section: lower piece aligned, upper piece rejected, tissue IoU 0.48 -> FAIL). Fitting each piece
# separately restores a rigid fit per piece. Each piece gets its own Xenium Explorer files (Explorer applies ONE
# transform per image, so load the image once per piece, or use the combined registered OME-TIFF).

PIECE_DEFAULTS = dict(um=16.0, close_um=200.0, min_frac=0.05, dilate_um=150.0)   # HEURISTIC


def _piece_mask_at(piece: dict, shape_hw: tuple) -> np.ndarray:
    """Dilated piece mask resized (nearest) to an image level of shape (H, W) covering the full Xenium frame."""
    m = piece["mask_dilated"].astype(np.uint8)
    return cv2.resize(m, (shape_hw[1], shape_hw[0]), interpolation=cv2.INTER_NEAREST).astype(np.float32)


def _moving_piece_mask(piece: dict, prior: dict, fixed_px_um: float, mfac: np.ndarray, shape_hw: tuple) -> np.ndarray:
    """Piece mask projected into a moving-image level through the prior transform, dilated by max_shift_um."""
    um_p = piece["um"]
    grow = max(int(round(2 * float(prior.get("max_shift_um", 500.0)) / um_p)), 1) | 1
    m = cv2.dilate(piece["mask_dilated"].astype(np.uint8), cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (grow, grow)))
    M_lvl2mask = S(fixed_px_um / um_p) @ prior["M"] @ mfac        # moving level px -> mask px
    out = cv2.warpAffine(m, M_lvl2mask[:2], (shape_hw[1], shape_hw[0]), flags=cv2.INTER_NEAREST | cv2.WARP_INVERSE_MAP)
    return out.astype(np.float32)


def _position_name(cx: float, cy: float) -> str:
    """Position of a piece centroid within the tissue bounding box (fractions 0–1) -> 'top', 'bottom-left', 'centre'."""
    v = "top" if cy < 0.4 else ("bottom" if cy > 0.6 else "")
    h = "left" if cx < 0.4 else ("right" if cx > 0.6 else "")
    return "-".join([x for x in (v, h) if x]) or "centre"


def segment_tissue_pieces(fixed_path: str, fixed_px_um: float, fixed_extra_paths: Sequence[str] = (),
                          um: float = PIECE_DEFAULTS["um"], close_um: float = PIECE_DEFAULTS["close_um"],
                          min_frac: float = PIECE_DEFAULTS["min_frac"],
                          dilate_um: float = PIECE_DEFAULTS["dilate_um"]) -> list:
    """Separate tissue pieces in the Xenium image (DAPI + other morphology channels) at `um` µm/px.
    Tissue = Otsu on log DAPI intensity (smoothed ~30 µm); gaps narrower than close_um are bridged (cracks inside one piece);
    pieces smaller than min_frac of total tissue are dropped (debris). HEURISTIC values in PIECE_DEFAULTS.
    Returns pieces in reading order (top->bottom, left->right), each {'name', 'index', 'mask', 'mask_dilated',
    'um', 'area_frac', 'bbox_px' (full-res Xenium px), 'centroid_px'}."""
    # Tissue mask from DAPI only, on LOG intensity: nuclei-poor tissue (acinar, stroma) is dim next to lymph nodes /
    # gut epithelium, and a linear Otsu keeps only the bright structures (seen on one section). fixed_extra_paths is
    # accepted for API symmetry but not used (bright interior stains have the same problem).
    fixed = PyramidImage(fixed_path, fixed_px_um, kind="fluor")
    raw = fixed.read(um)[0].astype(np.float32)
    fac = um / fixed_px_um
    fixed.close()
    g = cv2.GaussianBlur(raw, (0, 0), max(30.0 / um, 0.5))
    u8 = (_norm01(np.log1p(g), 0.5, 99.5) * 255).astype(np.uint8)
    _, tis = cv2.threshold(u8, 0, 1, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    k = max(int(round(close_um / um)), 1) | 1
    tis = cv2.morphologyEx(tis, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (k, k)))
    n, lab, stats, cents = cv2.connectedComponentsWithStats(tis.astype(np.uint8), connectivity=8)
    total = float(stats[1:, cv2.CC_STAT_AREA].sum()) if n > 1 else 0.0
    keep = [i for i in range(1, n) if total and stats[i, cv2.CC_STAT_AREA] / total >= min_frac]
    if not keep:
        return []
    ys, xs = np.nonzero(np.isin(lab, keep))
    bx0, bx1, by0, by1 = xs.min(), xs.max() + 1, ys.min(), ys.max() + 1
    kd = max(int(round(2 * dilate_um / um)), 1) | 1
    ker = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (kd, kd))
    pieces = []
    for i in keep:
        cx, cy = cents[i]
        m = lab == i
        x, y, w, h = stats[i, :4]
        pieces.append({"mask": m, "mask_dilated": cv2.dilate(m.astype(np.uint8), ker).astype(bool), "um": um,
                       "area_frac": float(stats[i, cv2.CC_STAT_AREA] / total),
                       "bbox_px": (float(x * fac), float(y * fac), float((x + w) * fac), float((y + h) * fac)),
                       "centroid_px": (float(cx * fac), float(cy * fac)),
                       "_pos": ((cx - bx0) / max(bx1 - bx0, 1), (cy - by0) / max(by1 - by0, 1))})
    # reading order: rows of pieces (centroid y bands of 1/3 tissue height), then x
    pieces.sort(key=lambda p: (round(p["_pos"][1] * 3), p["_pos"][0]))
    for j, p in enumerate(pieces, 1):
        p["index"] = j
        p["name"] = f"piece{j}_{_position_name(*p.pop('_pos'))}"
    return pieces


def align_pieces(fixed_path: str, fixed_px_um: float, moving_path: str, pieces: Optional[list] = None,
                 tag: str = "", fixed_extra_paths: Sequence[str] = (), global_M: Optional[np.ndarray] = None,
                 range_deg: float = 30.0, max_shift_um: float = 500.0, **align_kw) -> list:
    """Align the moving image separately to every tissue piece (segment_tissue_pieces). Returns
    [(piece, result)] with result as align_image(); result['qc'] gains 'piece', 'piece_area_frac'.
    global_M: the whole-section fit (moving -> Xenium px); used as orientation prior (same mirror, rotation
    within ±range_deg) — strongly recommended, single pieces are often near-symmetric. Without it, full search.
    The caller decides when to use it: e.g. when the global fit fails on low tissue overlap and ≥ 2 pieces exist."""
    if pieces is None:
        pieces = segment_tissue_pieces(fixed_path, fixed_px_um, fixed_extra_paths)
    out = []
    for pc in pieces:
        prior = {"M": global_M, "range_deg": range_deg, "max_shift_um": max_shift_um} if global_M is not None else None
        r = align_image(fixed_path, fixed_px_um, moving_path, tag=f"{tag}@{pc['name']}",
                        fixed_extra_paths=fixed_extra_paths, fixed_mask=pc, orientation_prior=prior, **align_kw)
        r["qc"]["piece"], r["qc"]["piece_area_frac"] = pc["name"], pc["area_frac"]
        r["piece"] = pc
        out.append((pc, r))
    return out


def piece_label_map(pieces: list) -> np.ndarray:
    """Label image (at the pieces' µm/px, 1..n) assigning EVERY Xenium pixel to its nearest piece (Voronoi on
    piece masks) — used to composite one registered image from several piece transforms."""
    from scipy import ndimage
    lab = np.zeros(pieces[0]["mask"].shape, np.int32)
    for p in pieces:
        lab[p["mask"]] = p["index"]
    if (lab == 0).any():
        _, (iy, ix) = ndimage.distance_transform_edt(lab == 0, return_indices=True)
        lab = lab[iy, ix]
    return lab


def write_registered_ome_tiff_pieces(piece_results: list, path: str, tile: int = 512, levels: int = 5,
                                     max_tile_px: int = 8192) -> None:
    """One registered OME-TIFF in the Xenium DAPI pixel grid where every Xenium pixel is filled from the moving
    image through the transform of the tissue piece it belongs to (nearest piece). Opens in QuPath directly and in
    Xenium Explorer with 'Yes, skip alignment' (not tested). Not streamed: it holds the whole full-resolution source and
    the whole output in memory, so it needs more memory than write_registered_ome_tiff. Outside the moving image an
    H&E is white and fluorescence 0, as in write_registered_ome_tiff; channel names are kept."""
    pieces = [pc for pc, _ in piece_results]
    Ms = {pc["index"]: r["M_mov2fix_px"] for pc, r in piece_results}
    res0 = piece_results[0][1]
    lab = piece_label_map(pieces)
    lab_um = pieces[0]["um"]
    H, W = res0["fixed_shape_px"]
    fpx = res0["fixed_px_um"]
    img = PyramidImage(res0["moving_path"], res0["moving_px_um"], kind=res0["moving_kind"], channel=None)
    src = img.levels[0].asarray()
    axes = img.levels[0].axes
    for a in [a for a in axes if a not in "YXSC"]:
        src = np.take(src, 0, axis=axes.index(a))
        axes = axes.replace(a, "")
    if axes.startswith(("S", "C")):
        src = np.moveaxis(src, 0, -1)
    nch = 1 if src.ndim == 2 else src.shape[2]
    rgb = res0["moving_kind"] == "rgb"
    fill = (np.iinfo(src.dtype).max if np.issubdtype(src.dtype, np.integer) else 1.0) if rgb else 0
    out = np.full((H, W) if nch == 1 else (H, W, nch), fill, dtype=src.dtype)
    names = list(img.channel_names)
    sc = fpx / lab_um                                  # full-res px -> label px
    for y0 in range(0, H, max_tile_px):
        for x0 in range(0, W, max_tile_px):
            h, w = min(max_tile_px, H - y0), min(max_tile_px, W - x0)
            lb = lab[int(y0 * sc):int(np.ceil((y0 + h) * sc)) + 1, int(x0 * sc):int(np.ceil((x0 + w) * sc)) + 1]
            lb = cv2.resize(lb.astype(np.float32), None, fx=1 / sc, fy=1 / sc, interpolation=cv2.INTER_NEAREST)
            lb = np.pad(lb, ((0, max(0, h - lb.shape[0])), (0, max(0, w - lb.shape[1]))), mode="edge")[:h, :w].astype(int)
            for k in np.unique(lb):
                M = Ms[int(k)]
                corners = apply(np.linalg.inv(M), np.array([[x0, y0], [x0 + w, y0], [x0, y0 + h], [x0 + w, y0 + h]]))
                sx0, sy0 = np.maximum(np.floor(corners.min(0)).astype(int) - 2, 0)
                sx1, sy1 = np.ceil(corners.max(0)).astype(int) + 2
                sx1, sy1 = min(sx1, src.shape[1]), min(sy1, src.shape[0])
                if sx1 <= sx0 or sy1 <= sy0:
                    continue
                crop = src[sy0:sy1, sx0:sx1]
                Mt = T(-x0, -y0) @ M @ T(sx0, sy0)
                chans = [crop] if (nch == 1 or crop.shape[2] <= 4) else [crop[..., c] for c in range(nch)]
                warped = [cv2.warpAffine(np.ascontiguousarray(c), Mt[:2], (w, h), flags=cv2.INTER_LINEAR,
                                         borderMode=cv2.BORDER_CONSTANT,
                                         borderValue=(fill,) * (c.shape[2] if c.ndim == 3 else 1)) for c in chans]
                block = warped[0] if len(warped) == 1 else np.dstack(warped)
                sel = lb == k
                out[y0:y0 + h, x0:x0 + w][sel] = block[sel]
    img.close()
    data = out if (rgb or nch == 1) else np.moveaxis(out, -1, 0)
    meta = {"axes": "YXS" if rgb else ("YX" if nch == 1 else "CYX"), "PhysicalSizeX": fpx,
            "PhysicalSizeY": fpx, "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"}
    if not rgb and len(names) == nch:
        meta["Channel"] = {"Name": names}
    with tifffile.TiffWriter(path, bigtiff=True) as tw:
        opts = dict(tile=(tile, tile), compression="zlib", photometric="rgb" if rgb else "minisblack")
        tw.write(data, subifds=levels - 1, metadata=meta, **opts)
        lvl = data
        for _ in range(levels - 1):
            if rgb or nch == 1:
                lvl = cv2.resize(lvl, (max(1, lvl.shape[1] // 2), max(1, lvl.shape[0] // 2)), interpolation=cv2.INTER_AREA)
            else:
                lvl = np.stack([cv2.resize(c, (max(1, c.shape[1] // 2), max(1, c.shape[0] // 2)),
                                           interpolation=cv2.INTER_AREA) for c in lvl])
            tw.write(lvl, subfiletype=1, **opts)
    log(f"registered OME-TIFF (piecewise, {len(pieces)} pieces) written: {path}")


def plot_pieces(fixed_path: str, fixed_px_um: float, piece_results: list, path: str, title: str = "") -> None:
    """Overview: Xenium tissue with piece outlines + names, and the per-piece overlays from each fit."""
    from matplotlib.figure import Figure          # no pyplot: never touches the user's backend or open figures
    from matplotlib.patches import Rectangle
    n = len(piece_results)
    fig = Figure(figsize=(6 * (n + 1), 6.5))
    ax = fig.subplots(1, n + 1)
    lab = piece_label_map([pc for pc, _ in piece_results])
    base = _norm01(PyramidImage(fixed_path, fixed_px_um, kind="fluor").read(piece_results[0][0]["um"])[0])
    base = cv2.resize(base, (lab.shape[1], lab.shape[0]))
    ax[0].imshow(base, cmap="gray")
    for pc, r in piece_results:
        ax[0].contour(pc["mask"], levels=[0.5], colors=["yellow"], linewidths=1.5)
        cy, cx = np.argwhere(pc["mask"]).mean(0)
        q = r["qc"]
        ax[0].text(cx, cy, f"{pc['name']}\n{q['status']}", color="yellow", ha="center", fontsize=10, weight="bold")
    ax[0].set_title("Xenium tissue pieces")
    for a, (pc, r) in zip(ax[1:], piece_results):
        f, m = r["qc_images"]["fixed"], r["qc_images"]["moving_warped"]
        msk = _piece_mask_at(pc, f.shape) > 0
        rgb = np.dstack([np.clip(f * 1.4, 0, 1), np.clip(m * 1.4, 0, 1) * msk, np.clip(f * 1.4, 0, 1)])
        ys, xs = np.nonzero(msk)
        a.imshow(rgb[ys.min():ys.max() + 1, xs.min():xs.max() + 1])
        q = r["qc"]
        a.set_title(f"{pc['name']}: {q['status']} {q['reasons']}\nRMSE {q['keypoint_rmse_um']:.1f} µm, IoU {q['tissue_overlap']:.2f}",
                    fontsize=10)
    for a in ax:
        a.axis("off")
    fig.suptitle(title + "   (magenta = Xenium DAPI, green = aligned image, per piece)", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=100)


QC_LIMITS = {   # HEURISTIC starting points; (same section, neighbouring section)
    "min_keypoints": (8, 6), "min_inlier_fraction": (0.5, 0.5), "min_tissue_overlap": (0.9, 0.8),
    "max_scale_dev": (0.05, 0.15), "max_anisotropy": (1.08, 1.15), "max_ambiguity": (0.97, 0.97),
    # overlap of the brightest 40 % of each image's nuclear signal, same section only. Two unrelated images give about
    # 0.25. On the ten test regions a correct H&E fit gave 0.44-0.83 and a fit moved by 150 µm or more gave <= 0.33
    # (in-sample: the limit was set on these regions). Neighbouring sections give 0.27-0.43 when correct, so no rule.
    "min_signal_overlap": 0.38}


def _qc_status(qc: dict, serial: bool, coarse_tiles: Optional[bool] = None) -> tuple:
    """Heuristic PASS / CHECK / FAIL. PASS = no reason found; it is a check of global consistency, not a bound on
    local error. FAIL = three or more reasons, or two reasons of which one is 'few keypoints' or 'low tissue overlap'; else CHECK.
    serial: use the limits for a neighbouring section. coarse_tiles: the keypoints came from the coarse tile grid
    (neighbouring section, or the tissue-landscape signal), so fewer of them are required.
    Changed in v0.4.0: (1) removed the rule 'keypoint RMSE above 8 / 60 µm': the RMSE is taken over RANSAC inliers,
    which lie within 6 / 60 µm by construction, so it could never fire; replaced by the fraction of matched tiles
    that RANSAC kept. (2) The anisotropy rule was applied only to similarity fits, where it is always 1; it is now
    applied to affine fits (stretch / shear). (3) Low tissue overlap alone gives CHECK, not FAIL."""
    i = 1 if serial else 0
    coarse_tiles = serial if coarse_tiles is None else coarse_tiles
    L = QC_LIMITS
    reasons = []
    hand_fit = qc.get("init") in ("landmarks", "matrix") and not qc.get("refine", True)
    if not hand_fit:
        if qc["n_keypoint_inliers"] < L["min_keypoints"][1 if coarse_tiles else 0]:
            reasons.append("few keypoints")
        elif qc["n_keypoints"] and qc["n_keypoint_inliers"] / qc["n_keypoints"] < L["min_inlier_fraction"][i]:
            reasons.append("most matched tiles disagree with the fit")
    if qc["tissue_overlap"] < L["min_tissue_overlap"][i]:
        reasons.append("low tissue overlap")
    so = qc.get("signal_overlap_iou", np.nan)
    if not serial and qc.get("signal") == "dapi" and np.isfinite(so) and so < L["min_signal_overlap"]:
        reasons.append(f"nuclei of the two images do not coincide (overlap {so:.2f}, chance is about 0.25)")
    if np.isfinite(qc.get("expected_scale", np.nan)) and abs(qc["scale"] / qc["expected_scale"] - 1) > L["max_scale_dev"][i]:
        reasons.append("scale differs from pixel-size ratio")
    if qc.get("model") == "affine" and qc["anisotropy"] > L["max_anisotropy"][i]:
        reasons.append(f"strong stretch / shear ({qc['anisotropy']:.2f})")
    if qc.get("pixel_size_estimated"):
        reasons.append("moving pixel size unknown: estimated from tissue area")
    amb = qc.get("orientation_ambiguity", np.nan)
    if np.isfinite(amb) and amb > L["max_ambiguity"][i]:
        reasons.append(f"ambiguous orientation ({amb:.2f}) — verify rotation/flip")
    if qc.get("refinement_reverted"):
        reasons.append("automatic refinement rejected, landmark fit kept")
    return _grade(reasons), "; ".join(reasons)


def _grade(reasons: Sequence[str]) -> str:
    """PASS: no reason. FAIL: three or more reasons, or two reasons of which one is 'few keypoints' (the fit rests on
    the coarse steps only) or 'low tissue overlap' (the tissue is not on the tissue). Otherwise CHECK."""
    reasons = [r for r in reasons if r]
    hard = any(r.startswith(("few keypoints", "low tissue overlap")) for r in reasons)
    return "PASS" if not reasons else ("FAIL" if len(reasons) >= 3 or (hard and len(reasons) >= 2) else "CHECK")


# =============================================================================================
# 6. Writers (Xenium Explorer, QuPath, JSON, QC plot, registered OME-TIFF)
# =============================================================================================

def load_conventions(path: Optional[str]) -> dict:
    if path and os.path.exists(path):
        return read_json(path)
    return dict(XE_DEFAULT_CONVENTIONS)


def calibrate_xe_conventions(matrix_csv: str, keypoints_csv: str, fixed_px_um: float = 0.2125,
                             moving_px_um: Optional[float] = None, out_json: Optional[str] = None) -> dict:
    """Determine Xenium Explorer's matrix direction and keypoint units from ONE alignment made by
    hand in Xenium Explorer (download both 'transformation matrix' and 'keypoints' files).
    Tests every combination (matrix fixed->moving or moving->fixed; keypoints in px or µm) and keeps
    the one under which the keypoints agree with the matrix."""
    M = np.loadtxt(matrix_csv, delimiter=",")
    kp = pd.read_csv(keypoints_csv)
    f = kp[["fixedX", "fixedY"]].to_numpy(float)
    a = kp[["alignmentX", "alignmentY"]].to_numpy(float)
    mpx = moving_px_um or 1.0
    trials = []
    for units in ("px", "um"):
        fp = f / fixed_px_um if units == "um" else f
        ap = a / mpx if units == "um" else a
        for direction, src, dst in (("fixed_to_moving", fp, ap), ("moving_to_fixed", ap, fp)):
            err = np.median(np.linalg.norm(apply(M, src) - dst, axis=1))
            trials.append({"matrix_direction": direction, "keypoint_units": units, "median_err_px": err})
    t = pd.DataFrame(trials).sort_values("median_err_px")
    best = t.iloc[0].to_dict()
    print(t.to_string(index=False))
    # hand keypoints sit within a few tens of pixels of the matrix (3-34 px in 41 hand alignments); if even the best
    # convention is further off than 2 % of the keypoint spread, the two files do not belong together
    extent = float(np.ptp(f, axis=0).max()) if len(f) > 1 else 0.0
    if not np.isfinite(best["median_err_px"]) or best["median_err_px"] > max(0.02 * extent, 50.0):
        raise ValueError(f"keypoints do not agree with the matrix under any convention (best median error "
                         f"{best['median_err_px']:.0f} px): are both files from the same alignment?")
    conv = {"matrix_direction": best["matrix_direction"], "keypoint_units": best["keypoint_units"],
            "calibrated": True, "calibration_median_err_px": float(best["median_err_px"]),
            "calibration_files": [matrix_csv, keypoints_csv]}
    if moving_px_um is None and best["keypoint_units"] == "um":
        warnings.warn("keypoints appear to be in µm but moving pixel size was not given; re-run with moving_px_um")
    if out_json:
        write_json(conv, out_json, indent=2)
    return conv


def _xe_num(v) -> str:
    """Number as Xenium Explorer writes it: exact 0 / 1 as integers, otherwise full repr precision."""
    v = float(v)
    return "0" if v == 0 else ("1" if v == 1 else repr(v))


def _write_xe_csv(path: str, rows: list) -> None:
    """Write a CSV byte-for-byte in Xenium Explorer's own export format: CRLF line endings and NO trailing
    newline. WHY: Explorer rejected LF files ending in a newline ('Alignment or keypoints file failed to import',
    2026-11-13); the same values in this format imported correctly (checked by importing into Xenium Explorer)."""
    with open(path, "w", newline="") as fh:
        fh.write("\r\n".join(rows))


def write_outputs(res: dict, out_dir: str, name: str, conventions: Optional[dict] = None,
                  write_registered: bool = False) -> dict:
    """Write every output for one aligned image; returns {kind: path}."""
    os.makedirs(out_dir, exist_ok=True)
    conv = conventions or dict(XE_DEFAULT_CONVENTIONS)
    M = res["M_mov2fix_px"]
    fpx, mpx = res["fixed_px_um"], res["moving_px_um"]
    paths = {}
    # Xenium Explorer matrix
    Mxe = np.linalg.inv(M) if conv["matrix_direction"] == "fixed_to_moving" else M
    paths["xe_matrix"] = os.path.join(out_dir, f"{name}_imagealignment.csv")
    _write_xe_csv(paths["xe_matrix"], [",".join(_xe_num(v) for v in r) for r in Mxe])
    # keypoints: best inliers, spread out, ≤ max_keypoints_out
    kp = res["keypoints"]
    kpi = kp[kp.get("inlier", False)] if len(kp) else kp
    if len(kpi) > res["params"]["max_keypoints_out"]:
        kpi = kpi.sort_values("quality", ascending=False).head(res["params"]["max_keypoints_out"])
    if len(kpi):
        # keypoints rewritten so fixed = M(moving): consistent with the fitted transform
        mov = kpi[["moving_x", "moving_y"]].to_numpy()
        fix = apply(M, mov)
        kf = 1.0 if conv["keypoint_units"] == "px" else fpx
        km = 1.0 if conv["keypoint_units"] == "px" else mpx
        xe_kp = pd.DataFrame({"fixedX": fix[:, 0] * kf, "fixedY": fix[:, 1] * kf,
                              "alignmentX": mov[:, 0] * km, "alignmentY": mov[:, 1] * km})
        paths["xe_keypoints"] = os.path.join(out_dir, f"{name}_keypoints.csv")
        _write_xe_csv(paths["xe_keypoints"], [",".join(xe_kp.columns)] +
                      [",".join(repr(float(v)) for v in r) for r in xe_kp.to_numpy()])
        # QuPath GeoJSON points (pixel coordinates of each image)
        for which, pts in (("moving", mov), ("fixed", fix)):
            feats = [{"type": "Feature", "geometry": {"type": "Point", "coordinates": [float(x), float(y)]},
                      "properties": {"objectType": "annotation", "name": f"KP{i}",
                                     "classification": {"name": "Landmark", "color": [255, 0, 255]}}}
                     for i, (x, y) in enumerate(pts)]
            p_ = os.path.join(out_dir, f"{name}_landmarks_{which}_qupath.geojson")
            write_json({"type": "FeatureCollection", "features": feats}, p_)
            paths[f"qupath_points_{which}"] = p_
    # QuPath / generic 2x3 affine (moving px -> fixed px)
    paths["affine_2x3"] = os.path.join(out_dir, f"{name}_affine_moving_to_xenium_px.txt")
    with open(paths["affine_2x3"], "w") as fh:
        fh.write("# 2x3 affine, moving image pixels -> Xenium DAPI pixels; rows: [m00 m01 m02], [m10 m11 m12]\n")
        np.savetxt(fh, M[:2], fmt="%.10g")
    # full JSON record
    rec = {"name": name, "module_version": __version__, "created": time.strftime("%Y-%m-%d %H:%M:%S"),
           "fixed_path": res["fixed_path"], "moving_path": res["moving_path"],
           "moving_kind": res["moving_kind"], "moving_channel": str(res["moving_channel"]),
           "moving_channel_is_index": isinstance(res["moving_channel"], (int, np.integer)),
           "serial": bool(res.get("serial", res["qc"].get("serial", False))),
           "fixed_extra_paths": list(res.get("fixed_extra_paths", [])),
           "fixed_pixel_size_um": fpx, "moving_pixel_size_um": mpx,
           "M_moving_px_to_xenium_px": M.tolist(),
           "M_moving_px_to_xenium_um": (S(fpx) @ M).tolist(),
           "M_xenium_um_to_moving_px": np.linalg.inv(S(fpx) @ M).tolist(),
           "xe_conventions": conv, "qc": {k: (v if not isinstance(v, (np.floating, np.integer)) else float(v))
                                          for k, v in res["qc"].items()},
           "params": res["params"], "software": software_versions()}
    paths["json"] = os.path.join(out_dir, f"{name}_transform.json")
    write_json(rec, paths["json"], indent=2)
    paths["qc_png"] = os.path.join(out_dir, f"{name}_qc_overlay.png")
    plot_qc(res, paths["qc_png"], title=f"{name}: {res['qc']['status']} {res['qc']['reasons']}")
    if write_registered:
        paths["registered_ome_tif"] = os.path.join(out_dir, f"{name}_registered.ome.tif")
        write_registered_ome_tiff(res, paths["registered_ome_tif"])
    return paths


def plot_qc(res: dict, path: str, title: str = "") -> None:
    from matplotlib.figure import Figure          # no pyplot: never touches the user's backend or open figures
    from matplotlib.patches import Rectangle
    f, m = res["qc_images"]["fixed"], res["qc_images"]["moving_warped"]
    rgb = np.dstack([np.clip(f * 1.4, 0, 1), np.clip(m * 1.4, 0, 1), np.clip(f * 1.4, 0, 1)])
    H, W = f.shape
    tiles = 8
    cb = ((np.indices((H, W)) // np.array([max(H // tiles, 1), max(W // tiles, 1)])[:, None, None]).sum(0) % 2).astype(bool)
    chk = np.where(cb, f, m)
    fig = Figure(figsize=(18, 6.5))
    ax = fig.subplots(1, 3)
    ax[0].imshow(rgb)
    ax[0].set_title("magenta = Xenium DAPI, green = aligned image")
    ax[1].imshow(chk, cmap="gray")
    ax[1].set_title("checkerboard")
    kp = res["keypoints"]
    if len(kp):
        s = res["fixed_px_um"] / res["qc_images"]["um_per_px"]
        inl = kp.get("inlier", pd.Series(False, index=kp.index)).astype(bool)
        ax[0].scatter(kp.fixed_x[inl] * s, kp.fixed_y[inl] * s, s=30, facecolors="none", edgecolors="yellow")
        ax[0].scatter(kp.fixed_x[~inl] * s, kp.fixed_y[~inl] * s, s=30, marker="x", c="red")
    cy, cx = H // 2, W // 2
    z = max(min(H, W) // 8, 50)
    ax[2].imshow(rgb[cy - z:cy + z, cx - z:cx + z])
    ax[2].set_title("centre zoom")
    for a in ax:
        a.axis("off")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def write_registered_ome_tiff(res: dict, path: str, tile: int = 512, levels: int = 5,
                              strip_px: int = 4096) -> None:
    """Resample the moving image into the Xenium DAPI pixel grid (full resolution) and write a tiled, pyramidal
    OME-TIFF with µm calibration and the channel names of the source. Opens in QuPath directly and is meant for Xenium
    Explorer with 'Yes, skip alignment'.
    The output is written strip by strip (strip_px rows at a time) and never held in memory as a whole, so the memory
    needed is about the size of the SOURCE image plus one strip (up to v0.3.0 the whole output was held: 30-70 GB for
    a 4-channel IF on a large section). Each pyramid level is resampled from the source reduced by the same factor,
    with pixel-centre exact matrices. Outside the moving image the fill is white for a brightfield image, 0 for
    fluorescence."""
    M = res["M_mov2fix_px"]
    H, W = res["fixed_shape_px"]
    img = PyramidImage(res["moving_path"], res["moving_px_um"], kind=res["moving_kind"], channel=None)
    src = img.levels[0].asarray()
    axes = img.levels[0].axes
    for a in [a for a in axes if a not in "YXSC"]:
        src = np.take(src, 0, axis=axes.index(a))
        axes = axes.replace(a, "")
    if axes.startswith(("S", "C")):
        src = np.moveaxis(src, 0, -1)
    names = list(img.channel_names)
    img.close()
    nch = 1 if src.ndim == 2 else src.shape[2]
    rgb = res["moving_kind"] == "rgb"
    fill = (np.iinfo(src.dtype).max if np.issubdtype(src.dtype, np.integer) else 1.0) if rgb else 0
    px = res["fixed_px_um"]
    strip_px = max(tile, (strip_px // tile) * tile)                  # whole tiles per strip
    sh, sw = src.shape[:2]

    def tiles_of(src_k, M_k, Hk, Wk):
        """Tiles of one level, in the order tifffile stores them: RGB as (tile, tile, 3) row by row; fluorescence one
        channel after the other, each (tile, tile)."""
        Minv = np.linalg.inv(M_k)
        planes = [None] if (rgb or nch == 1) else list(range(nch))
        for c in planes:
            for y0 in range(0, Hk, strip_px):
                h = min(strip_px, Hk - y0)
                strip = np.full((h, Wk) + ((src_k.shape[2],) if (c is None and src_k.ndim == 3) else ()), fill, src_k.dtype)
                for x0 in range(0, Wk, 8192):                        # OpenCV warps at most 32,767 px wide
                    w = min(8192, Wk - x0)
                    cor = apply(Minv, np.array([[x0, y0], [x0 + w, y0], [x0, y0 + h], [x0 + w, y0 + h]]))
                    sx0, sy0 = np.maximum(np.floor(cor.min(0)).astype(int) - 2, 0)
                    sx1, sy1 = np.ceil(cor.max(0)).astype(int) + 2
                    sx1, sy1 = min(sx1, src_k.shape[1]), min(sy1, src_k.shape[0])
                    if sx1 <= sx0 or sy1 <= sy0:
                        continue
                    crop = src_k[sy0:sy1, sx0:sx1] if c is None else src_k[sy0:sy1, sx0:sx1, c]
                    Mt = T(-x0, -y0) @ M_k @ T(sx0, sy0)
                    strip[:, x0:x0 + w] = cv2.warpAffine(np.ascontiguousarray(crop), Mt[:2], (w, h), flags=cv2.INTER_LINEAR,
                                                         borderMode=cv2.BORDER_CONSTANT, borderValue=(fill,) * 4)
                for ty in range(0, h, tile):
                    for tx in range(0, Wk, tile):
                        t = strip[ty:ty + tile, tx:tx + tile]
                        if t.shape[0] != tile or t.shape[1] != tile:  # edge tiles are padded to full size
                            full = np.zeros((tile, tile) + t.shape[2:], t.dtype)
                            full[:t.shape[0], :t.shape[1]] = t
                            t = full
                        yield t

    meta = {"axes": "YXS" if rgb else ("YX" if nch == 1 else "CYX"), "PhysicalSizeX": px,
            "PhysicalSizeY": px, "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"}
    if not rgb and len(names) == nch:                # keep the channel names of the source image
        meta["Channel"] = {"Name": names}
    with tifffile.TiffWriter(path, bigtiff=True) as tw:
        opts = dict(tile=(tile, tile), compression="zlib", photometric="rgb" if rgb else "minisblack", dtype=src.dtype)
        src_k, Hk, Wk = src, H, W
        for k in range(levels):
            if k:                                    # this level: output and source both reduced by 2 ** k
                Hk, Wk = max(1, Hk // 2), max(1, Wk // 2)
                src_k = cv2.resize(src_k, (max(1, src_k.shape[1] // 2), max(1, src_k.shape[0] // 2)), interpolation=cv2.INTER_AREA)
            M_k = np.linalg.inv(level_map(W / Wk, H / Hk)) @ M @ level_map(sw / src_k.shape[1], sh / src_k.shape[0])
            shape = (Hk, Wk, 3) if rgb else ((Hk, Wk) if nch == 1 else (nch, Hk, Wk))
            if rgb and src_k.ndim == 3 and src_k.shape[2] > 3:
                src_k = src_k[..., :3]
            extra = dict(subifds=levels - 1, metadata=meta) if k == 0 else dict(subfiletype=1)
            tw.write(tiles_of(src_k, M_k, Hk, Wk), shape=shape, **opts, **extra)
    log(f"registered OME-TIFF written: {path}")


# =============================================================================================
# 7. Re-fit after manual correction
# =============================================================================================

def load_landmark_pairs(path: str, fmt: str = "pairs_px", fixed_px_um: float = 0.2125,
                        moving_px_um: Optional[float] = None, conventions: Optional[dict] = None) -> pd.DataFrame:
    """Read landmark pairs into full-resolution pixels (fixed_x, fixed_y, moving_x, moving_y).
    fmt: 'pairs_px' / 'pairs_um' (columns fixed_x, fixed_y, moving_x, moving_y — e.g. from
    pick_landmarks_napari), 'xe' (Xenium Explorer keypoints CSV), 'qupath' (the *_landmarks_moving_qupath.geojson
    written by write_outputs, after its points were moved in QuPath and exported again; the matching
    *_landmarks_fixed_qupath.geojson must lie next to it, see load_qupath_points)."""
    conv = conventions or dict(XE_DEFAULT_CONVENTIONS)
    in_um = fmt == "pairs_um" or (fmt == "xe" and conv["keypoint_units"] != "px")
    if in_um and not moving_px_um:
        raise ValueError(f"{path}: landmarks are in µm, so the moving pixel size is needed (moving_px_um / "
                         "*_pixel_size_um in the sample sheet)")
    mpx = moving_px_um or 1.0
    if fmt == "qupath":
        return load_qupath_points(path)
    if fmt in ("pairs_px", "pairs_um"):
        d = pd.read_csv(path)
        fix, mov = d[["fixed_x", "fixed_y"]].to_numpy(float), d[["moving_x", "moving_y"]].to_numpy(float)
        if fmt == "pairs_um":
            fix, mov = fix / fixed_px_um, mov / mpx
    elif fmt == "xe":
        kp = pd.read_csv(path)
        kf = 1.0 if conv["keypoint_units"] == "px" else 1 / fixed_px_um
        km = 1.0 if conv["keypoint_units"] == "px" else 1 / mpx
        fix = kp[["fixedX", "fixedY"]].to_numpy(float) * kf
        mov = kp[["alignmentX", "alignmentY"]].to_numpy(float) * km
    else:
        raise ValueError("fmt must be pairs_px, pairs_um, xe or qupath")
    return pd.DataFrame({"fixed_x": fix[:, 0], "fixed_y": fix[:, 1], "moving_x": mov[:, 0], "moving_y": mov[:, 1]})


def _geojson_points(path: str) -> dict:
    """{name: (x, y)} of the point annotations in a QuPath GeoJSON export (Point, or MultiPoint numbered in order)."""
    g = read_json(path)
    feats = g["features"] if isinstance(g, dict) and "features" in g else (g if isinstance(g, list) else [g])
    out = {}
    for ft in feats:
        geom, name = ft.get("geometry", {}), ft.get("properties", {}).get("name")
        if geom.get("type") == "Point":
            out[name or f"KP{len(out)}"] = tuple(geom["coordinates"][:2])
        elif geom.get("type") == "MultiPoint":
            for j, c in enumerate(geom["coordinates"]):
                out[f"{name or 'KP'}_{j}"] = tuple(c[:2])
    return out


def load_qupath_points(moving_geojson: str, fixed_geojson: Optional[str] = None) -> pd.DataFrame:
    """Landmark pairs from two QuPath point files: points on the moving image (moving pixels) and points on the in
    situ image (Xenium pixels), paired by annotation name (KP0, KP1, ... as written by write_outputs). Points
    without a partner of the same name are dropped with a warning. Tested on files written by this package and
    edited as text; not tested on an export made in the QuPath window."""
    fixed_geojson = fixed_geojson or moving_geojson.replace("_landmarks_moving_qupath", "_landmarks_fixed_qupath")
    if fixed_geojson == moving_geojson or not os.path.exists(fixed_geojson):
        raise FileNotFoundError(f"fixed-image points not found for {moving_geojson} (expected {fixed_geojson})")
    mv, fx = _geojson_points(moving_geojson), _geojson_points(fixed_geojson)
    common = [k for k in mv if k in fx]
    if len(common) < min(len(mv), len(fx)) or len(mv) != len(fx):
        warnings.warn(f"{len(mv)} moving and {len(fx)} fixed points, {len(common)} paired by name")
    if len(common) < 2:
        raise ValueError("fewer than 2 landmark pairs with matching names")
    return pd.DataFrame({"fixed_x": [fx[k][0] for k in common], "fixed_y": [fx[k][1] for k in common],
                         "moving_x": [mv[k][0] for k in common], "moving_y": [mv[k][1] for k in common]})


def refit_from_landmarks(path: str, fmt: str, fixed_px_um: float, moving_px_um: float,
                         model: str = "similarity", conventions: Optional[dict] = None) -> np.ndarray:
    """Re-estimate M_mov2fix_px from an edited landmark file:
    fmt='xe' (Xenium Explorer keypoints CSV, units per conventions) or 'pairs_px' / 'pairs_um'
    (table of point pairs). Returns the 3×3 matrix (moving px -> Xenium px)."""
    d = load_landmark_pairs(path, fmt, fixed_px_um, moving_px_um, conventions)
    mov, fix = d[["moving_x", "moving_y"]].to_numpy(), d[["fixed_x", "fixed_y"]].to_numpy()
    need = 2 if model == "similarity" else 3      # 2 pairs cannot show a mirrored image: use 3 or more
    if len(d) < need:
        raise ValueError(f"{model} fit needs at least {need} landmark pairs, got {len(d)}")
    return fit_similarity(mov, fix) if model == "similarity" else fit_affine(mov, fix)


def rewrite_after_refit(json_path: str, M_new: np.ndarray, out_dir: Optional[str] = None,
                        conventions: Optional[dict] = None, landmarks: Optional[pd.DataFrame] = None) -> dict:
    """Replace the transform of an existing alignment by a re-fitted matrix and write EVERY output again for it:
    Explorer matrix and keypoints, QuPath points, JSON record with a QC recomputed for the new matrix, QC picture,
    and the registered image if there was one. landmarks: the hand landmark pairs (load_landmark_pairs) that gave
    M_new; they become the keypoints of the record. Without them no keypoint file is written (the old ones, which
    belong to the old fit, are removed).
    Up to v0.3.0 only the matrix files were replaced, so the grade, keypoints, QC picture and registered image on
    disk still described the old fit.
    If the source images are no longer where the record says, only the matrix files and the JSON are updated and
    the record is graded CHECK with that reason."""
    rec = read_json(json_path)
    out_dir = out_dir or os.path.dirname(json_path)
    conv = conventions or rec.get("xe_conventions", XE_DEFAULT_CONVENTIONS)
    name = rec["name"]
    M_new = np.asarray(M_new, float)
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    reg = os.path.join(out_dir, f"{name}_registered.ome.tif")
    if os.path.exists(rec["fixed_path"]) and os.path.exists(rec["moving_path"]):
        ch = rec.get("moving_channel")
        ch = None if ch in ("None", None) else (int(ch) if rec.get("moving_channel_is_index", str(ch).isdigit()) else ch)
        q0 = rec.get("qc", {})
        sig = str(q0.get("signal", "dapi")).replace("auto->", "")
        serial = bool(rec.get("serial", q0.get("serial", False)))
        par = AlignParams(**{k: v for k, v in rec.get("params", {}).items() if k in AlignParams.__dataclass_fields__})
        res = align_image(rec["fixed_path"], rec["fixed_pixel_size_um"], rec["moving_path"], rec["moving_kind"], ch,
                          rec["moving_pixel_size_um"], serial=serial, params=par, tag=f"{name}:refit",
                          signal=sig if sig in SIGNAL_STAGES else "dapi",
                          fixed_extra_paths=[f for f in rec.get("fixed_extra_paths", []) if os.path.exists(f)],
                          init_landmarks=landmarks, refine=False, init_matrix=M_new)
        res["qc"]["refit"] = stamp
        for old in ("_keypoints.csv", "_landmarks_moving_qupath.geojson", "_landmarks_fixed_qupath.geojson"):
            if os.path.exists(os.path.join(out_dir, name + old)):       # belong to the old fit; rewritten below if
                os.remove(os.path.join(out_dir, name + old))            # landmarks were given
        write_outputs(res, out_dir, name, conv, write_registered=os.path.exists(reg))
        return read_json(os.path.join(out_dir, f"{name}_transform.json"))
    warnings.warn(f"{name}: source images not found; only the matrix files and the JSON record were updated")
    Mxe = np.linalg.inv(M_new) if conv["matrix_direction"] == "fixed_to_moving" else M_new
    _write_xe_csv(os.path.join(out_dir, f"{name}_imagealignment.csv"), [",".join(_xe_num(v) for v in r) for r in Mxe])
    with open(os.path.join(out_dir, f"{name}_affine_moving_to_xenium_px.txt"), "w") as fh:
        fh.write("# 2x3 affine, moving image pixels -> Xenium DAPI pixels; rows: [m00 m01 m02], [m10 m11 m12]\n")
        np.savetxt(fh, M_new[:2], fmt="%.10g")
    fpx = rec["fixed_pixel_size_um"]
    rec.update({"M_moving_px_to_xenium_px": M_new.tolist(), "M_moving_px_to_xenium_um": (S(fpx) @ M_new).tolist(),
                "M_xenium_um_to_moving_px": np.linalg.inv(S(fpx) @ M_new).tolist(), "refit": stamp})
    rec.setdefault("qc", {})
    rec["qc"].update({"status": "CHECK", "refit": stamp,
                      "reasons": "re-fitted by hand; QC, keypoints, QC picture and registered image NOT recomputed "
                                 "(source images not found)"})
    write_json(rec, json_path, indent=2)
    return rec


# =============================================================================================
# 8. Batch over samples
# =============================================================================================

MOVING_SPECS = (  # column prefix in the sample sheet -> (kind, serial?)
    ("he", "rgb", False),
    ("if", "fluor", False),
    ("serial_if", "fluor", True),
)


DEFAULT_SIGNAL = {"he": "dapi", "if": "dapi", "serial_if": "auto"}


def _cell(row: dict, key: str):
    v = row.get(key)
    if v is None or (isinstance(v, float) and np.isnan(v)) or str(v).strip() == "":
        return None
    return v


def _cell_bool(row: dict, key: str, default: bool = True) -> bool:
    """A true / false cell. pandas reads 'false' as the boolean False and '0' as a number, so the value is compared
    as text (up to v0.3.0 `False or "true"` turned a false cell into true)."""
    v = _cell(row, key)
    if v is None:
        return default
    t = str(v).strip().lower()
    if t in ("false", "0", "0.0", "no", "n", "f"):
        return False
    if t in ("true", "1", "1.0", "yes", "y", "t"):
        return True
    raise ValueError(f"{key}: '{v}' is not true or false")


def run_sample(row: dict, out_root: str, params: Optional[AlignParams] = None,
               serial_params: Optional[AlignParams] = None, conventions: Optional[dict] = None,
               write_registered: bool = False) -> list:
    """Align every moving image listed for one sample. Sample-sheet columns:
    sample_id, xenium_dir, he_path, if_path, if_dapi_channel, serial_if_path, serial_if_dapi_channel;
    instead of xenium_dir (a Xenium output folder), any platform can give dapi_path (the DAPI OME-TIFF), optionally
    dapi_pixel_size_um (else read from the OME header) and dapi_extra_paths (other stain images of the same grid,
    separated by ';', used by the tissue-landscape signal);
    optional per image prefix (he / if / serial_if): *_pixel_size_um, *_signal (dapi | tissue | hybrid |
    auto; defaults he/if = dapi, serial_if = auto), *_landmarks (CSV path), *_landmark_format
    (pairs_px | pairs_um | xe | qupath), *_refine (true/false). Empty cells are skipped.
    An empty *_dapi_channel means the FIRST channel of the image is used."""
    sid = str(row["sample_id"])
    listed = [pref for pref, _, _ in MOVING_SPECS if _cell(row, f"{pref}_path") is not None]
    try:
        if _cell(row, "dapi_path"):
            fixed_path = str(row["dapi_path"])
            fpx = _cell(row, "dapi_pixel_size_um")
            if fpx is None:
                with tifffile.TiffFile(fixed_path) as tf_:
                    fpx = _ome_pixel_size(tf_)
            if fpx is None:
                raise ValueError(f"{fixed_path}: pixel size not in the OME header — add dapi_pixel_size_um")
            fpx = float(fpx)
            ex = _cell(row, "dapi_extra_paths")
            fixed_all = [fixed_path] + ([x.strip() for x in str(ex).split(";") if x.strip()] if ex else [])
        else:
            if _cell(row, "xenium_dir") is None:
                raise ValueError("neither xenium_dir nor dapi_path is given")
            fixed_path, fpx = find_xenium_dapi(str(row["xenium_dir"]))
            fixed_all = find_xenium_channels(str(row["xenium_dir"]))
    except Exception as e:      # a sample whose in situ image cannot be found must not stop the other samples
        log(f"ERROR: {e}", sid)
        return [{"sample_id": sid, "image": pref, "moving_path": row.get(f"{pref}_path"), "status": "ERROR",
                 "reasons": f"in situ image: {e}"} for pref in (listed or ["-"])]
    out_dir = os.path.join(out_root, sid)
    rows = []
    for pref, kind, serial in MOVING_SPECS:
        mp = row.get(f"{pref}_path")
        if mp is None or (isinstance(mp, float) and np.isnan(mp)) or str(mp).strip() == "":
            continue
        ch = row.get(f"{pref}_dapi_channel") if kind == "fluor" else None
        ch = _channel_cell(ch)
        px = row.get(f"{pref}_pixel_size_um")
        px = None if (px is None or (isinstance(px, float) and np.isnan(px))) else float(px)
        tag = f"{sid}:{pref}"
        try:
            sig = _cell(row, f"{pref}_signal") or DEFAULT_SIGNAL[pref]
            lm_path = _cell(row, f"{pref}_landmarks")
            lm = load_landmark_pairs(lm_path, _cell(row, f"{pref}_landmark_format") or "pairs_px", fpx, px, conventions) \
                if lm_path else None
            refine = _cell_bool(row, f"{pref}_refine", True)
            res = align_image(fixed_path, fpx, str(mp), moving_kind=kind, moving_channel=ch, moving_px_um=px,
                              serial=serial, params=serial_params if serial else params, tag=tag,
                              signal=str(sig), fixed_extra_paths=fixed_all, init_landmarks=lm, refine=refine)
            paths = write_outputs(res, out_dir, f"{sid}_{pref}", conventions, write_registered)
            rows.append({"sample_id": sid, "image": pref, "moving_path": mp, **res["qc"], **paths})
        except Exception as e:  # never stop a batch; record the failure
            log(f"ERROR: {e}", tag)
            rows.append({"sample_id": sid, "image": pref, "moving_path": mp, "status": "ERROR", "reasons": str(e)})
    return rows


def _channel_cell(ch):
    """A channel cell of the sample sheet: empty -> None; 1, 1.0, "1" -> index 1; anything else -> a channel name."""
    if ch is None or (isinstance(ch, float) and np.isnan(ch)) or str(ch).strip() == "":
        return None
    if isinstance(ch, (int, np.integer)):
        return int(ch)
    if isinstance(ch, (float, np.floating)) and float(ch).is_integer():
        return int(ch)
    t = str(ch).strip()
    return int(t) if t.isdigit() else t


def read_sample_sheet(sample_sheet: str) -> pd.DataFrame:
    """CSV or Excel sample sheet, every cell read as text (so a sample_id '007' stays '007'); duplicate sample_id
    rows are an error, because their outputs would overwrite each other."""
    if str(sample_sheet).lower().endswith((".csv", ".tsv", ".txt")):
        sheet = pd.read_csv(sample_sheet, dtype=str, sep="\t" if str(sample_sheet).lower().endswith(".tsv") else ",")
    else:
        sheet = pd.read_excel(sample_sheet, dtype=str)
    if "sample_id" in sheet and sheet.sample_id.duplicated().any():
        raise ValueError(f"duplicate sample_id in {sample_sheet}: {sorted(set(sheet.sample_id[sheet.sample_id.duplicated()]))}")
    return sheet


def run_batch(sample_sheet: str, out_root: str, n_jobs: int = 1, conventions_json: Optional[str] = None,
              write_registered: bool = False, params: Optional[AlignParams] = None,
              serial_params: Optional[AlignParams] = None) -> pd.DataFrame:
    """Align all samples in a CSV / Excel sample sheet; writes {out_root}/alignment_qc_summary.csv.
    n_jobs > 1 runs samples in parallel (each job holds a few GB; 2–4 jobs suit 64–128 GB RAM)."""
    sheet = read_sample_sheet(sample_sheet)
    conv = load_conventions(conventions_json)
    if not conv.get("calibrated"):
        log("Xenium Explorer conventions: defaults (matrix: added image px -> in situ px; keypoints in px), as found "
            "in 41 hand alignments; calibrate_xe_conventions() re-checks them on your Explorer version")
    os.makedirs(out_root, exist_ok=True)
    recs = sheet.to_dict("records")
    if n_jobs > 1:
        from joblib import Parallel, delayed
        res = Parallel(n_jobs=n_jobs, backend="loky")(delayed(run_sample)(r, out_root, params, serial_params, conv,
                                                                          write_registered) for r in recs)
    else:
        res = [run_sample(r, out_root, params, serial_params, conv, write_registered) for r in recs]
    summ = pd.DataFrame([x for r in res for x in r])
    summ.to_csv(os.path.join(out_root, "alignment_qc_summary.csv"), index=False)
    return summ


def software_versions() -> dict:
    from importlib import metadata as md
    out = {"python": platform.python_version(), "platform": platform.platform(), "histology_align": __version__}
    for pkg in ("numpy", "opencv-python-headless", "opencv-python", "scikit-image", "tifffile", "imagecodecs", "pandas"):
        try:
            out[pkg] = md.version(pkg)
        except md.PackageNotFoundError:
            pass
    return out


# =============================================================================================
# 8b. Optional napari front end (interactive; not needed for batch runs)
# =============================================================================================

def xy_to_rc_affine(M_xy: np.ndarray) -> np.ndarray:
    """Convert a 3×3 (x, y) matrix to napari's (row, col) convention."""
    P = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1.0]])
    return P @ M_xy @ P


def pick_landmarks_napari(fixed_path: str, moving_path: str, fixed_px_um: float = 0.2125,
                          moving_kind: str = "auto", moving_channel: Optional[object] = None,
                          moving_px_um: Optional[float] = None, view_um: float = 2.0,
                          out_csv: Optional[str] = None) -> pd.DataFrame:
    """Open both images side by side in napari (at view_um µm/px) with two Points layers.
    Click matching landmarks in the SAME ORDER on 'fixed_points' (left, Xenium DAPI) and
    'moving_points' (right); close the window to finish. Returns / writes a 'pairs_px' CSV in
    full-resolution pixels, usable as *_landmarks in the sample sheet (init, refine=True).
    Requires `pip install "napari[all]"`. Interactive — not part of the automated tests."""
    import napari
    f = PyramidImage(fixed_path, fixed_px_um, kind="fluor")
    m = PyramidImage(moving_path, moving_px_um, kind=moving_kind, channel=moving_channel)
    fa, _, ffac = f.read(view_um)
    ma, _, mfac = m.read(view_um)
    gap = fa.shape[1] + 50
    v = napari.Viewer(title="Click pairs in the same order: fixed_points (left) / moving_points (right)")
    v.add_image(_norm01(fa), name="xenium_dapi", colormap="magenta")
    v.add_image(ma if m.kind == "rgb" else _norm01(ma), name="moving", rgb=(m.kind == "rgb"), translate=(0, gap))
    pf = v.add_points(name="fixed_points", size=15, face_color="yellow")
    pm = v.add_points(name="moving_points", size=15, face_color="cyan", translate=(0, gap))
    napari.run()
    n = min(len(pf.data), len(pm.data))
    if len(pf.data) != len(pm.data):
        warnings.warn(f"unequal point counts ({len(pf.data)} vs {len(pm.data)}); using the first {n} pairs")
    fx, mv = apply(ffac, pf.data[:n, ::-1]), apply(mfac, pm.data[:n, ::-1])      # view px -> full-resolution px
    d = pd.DataFrame({"fixed_x": fx[:, 0], "fixed_y": fx[:, 1], "moving_x": mv[:, 0], "moving_y": mv[:, 1]})
    if out_csv:
        d.to_csv(out_csv, index=False)
    f.close(); m.close()
    return d


def review_in_napari(json_path: str, view_um: float = 2.0, edit: bool = True) -> Optional[np.ndarray]:
    """Show the Xenium DAPI with the aligned moving image overlaid (napari layer affine; nothing is
    resampled on disk) and the keypoints. With edit=True, drag points in 'moving_keypoints', close
    the window, and the transform is re-fitted (returned and written back to the outputs).
    Requires napari; interactive."""
    import napari
    rec = read_json(json_path)
    M = np.array(rec["M_moving_px_to_xenium_px"])
    f = PyramidImage(rec["fixed_path"], rec["fixed_pixel_size_um"], kind="fluor")
    m = PyramidImage(rec["moving_path"], rec["moving_pixel_size_um"], kind=rec["moving_kind"],
                     channel=None if rec["moving_channel"] in ("None", None) else rec["moving_channel"])
    fa, _, ffac = f.read(view_um)
    ma, _, mfac = m.read(view_um)
    A = np.linalg.inv(ffac) @ M @ mfac
    v = napari.Viewer(title=os.path.basename(json_path))
    v.add_image(_norm01(fa), name="xenium_dapi", colormap="magenta", blending="additive")
    v.add_image(ma if m.kind == "rgb" else _norm01(ma), name="aligned", rgb=(m.kind == "rgb"),
                affine=xy_to_rc_affine(A), opacity=0.6, blending="additive")
    kp_path = json_path.replace("_transform.json", "_keypoints.csv")
    pts = None
    if os.path.exists(kp_path):
        d = load_landmark_pairs(kp_path, "xe", rec["fixed_pixel_size_um"], rec["moving_pixel_size_um"],
                                rec.get("xe_conventions"))
        v.add_points(apply(np.linalg.inv(ffac), d[["fixed_x", "fixed_y"]].to_numpy())[:, ::-1], name="fixed_keypoints", size=12, face_color="yellow")
        pts = v.add_points(apply(np.linalg.inv(ffac) @ M, d[["moving_x", "moving_y"]].to_numpy())[:, ::-1], name="moving_keypoints",
                           size=12, face_color="cyan")
    napari.run()
    f.close(); m.close()
    if edit and pts is not None:
        moved_fix_lv = pts.data[:, ::-1]                       # where the user put moving keypoints, fixed-view px
        mov_full = d[["moving_x", "moving_y"]].to_numpy()
        fix_full = apply(ffac, moved_fix_lv)
        # user moved where each moving keypoint should land in the Xenium frame
        M_new = fit_similarity(mov_full, fix_full) if rec["params"]["model"] == "similarity" else fit_affine(mov_full, fix_full)
        lm = pd.DataFrame({"fixed_x": fix_full[:, 0], "fixed_y": fix_full[:, 1],
                           "moving_x": mov_full[:, 0], "moving_y": mov_full[:, 1]})
        rewrite_after_refit(json_path, M_new, landmarks=lm)
        return M_new
    return None


# =============================================================================================
# 9. Synthetic test data
# =============================================================================================

def make_synthetic_set(out_dir: str, seed: int = 0, size_px: int = 6000) -> dict:
    """Write a fake Xenium bundle (DAPI pyramid, 0.2125 µm/px) plus a post-Xenium H&E (rotated,
    mirrored, rescaled), a post-Xenium IF (rotated 90°, DAPI = channel 1) and a 'serial' IF
    (different nuclei, same tissue architecture, locally warped). Returns paths and true matrices."""
    rng = np.random.default_rng(seed)
    os.makedirs(out_dir, exist_ok=True)
    H = W = size_px
    yy, xx = np.mgrid[0:H, 0:W]
    tissue = ((xx - W * 0.5) ** 2 / (W * 0.38) ** 2 + (yy - H * 0.5) ** 2 / (H * 0.30) ** 2) < 1
    tissue &= ~(((xx - W * 0.62) ** 2 + (yy - H * 0.42) ** 2) < (W * 0.06) ** 2)     # a "duct" hole
    tissue &= ~(((xx - W * 0.35) ** 2 + (yy - H * 0.6) ** 2) < (W * 0.04) ** 2)

    def nuclei(n, r=(5, 9)):
        img = np.zeros((H, W), np.float32)
        pts = np.c_[rng.uniform(0, W, n), rng.uniform(0, H, n)]
        for x, y in pts:
            if tissue[int(y) % H, int(x) % W]:
                cv2.circle(img, (int(x), int(y)), int(rng.uniform(*r)), float(rng.uniform(0.5, 1.0)), -1)
        return cv2.GaussianBlur(img, (0, 0), 1.5)
    dapi = nuclei(60000)
    dapi_u16 = (np.clip(dapi + rng.normal(0, 0.02, dapi.shape), 0, 1) * 4000).astype(np.uint16)
    xen = os.path.join(out_dir, "xenium_bundle")
    os.makedirs(os.path.join(xen, "morphology_focus"), exist_ok=True)
    _write_pyr(os.path.join(xen, "morphology_focus", "morphology_focus_0000.ome.tif"), dapi_u16, 0.2125, "YX")
    write_json({"pixel_size": 0.2125}, os.path.join(xen, "experiment.xenium"))

    def make_moving(src, M, px_um, out_shape):
        return cv2.warpAffine(src, M[:2], (out_shape[1], out_shape[0]), flags=cv2.INTER_LINEAR)
    # H&E: moving px = Minv(fixed px); true M_mov2fix: rotate 23°, mirror, scale for 0.25 µm/px
    he_px = 0.25
    s = 0.2125 / he_px
    Hh, Wh = int(H * s * 1.15), int(W * s * 1.15)
    M_fix2mov_he = T(Wh * 0.08, Hh * 0.05) @ R(23, Wh / 2, Hh / 2) @ F_x(Wh / 2) @ S(s)
    hema = make_moving(dapi, M_fix2mov_he, he_px, (Hh, Wh))
    tis = make_moving(tissue.astype(np.float32), M_fix2mov_he, he_px, (Hh, Wh))
    he = np.dstack([np.full((Hh, Wh), 240.0)] * 3)
    eos = np.array([230, 120, 180]) / 255.0
    hcol = np.array([70, 50, 140]) / 255.0
    for c in range(3):
        he[..., c] = 245 * (1 - tis * (1 - eos[c]) * 0.6) * (1 - hema * (1 - hcol[c]) * 0.95)
    he_path = os.path.join(out_dir, "he.ome.tif")
    _write_pyr(he_path, np.clip(he, 0, 255).astype(np.uint8), he_px, "YXS")
    # IF: rotate 90°, 0.325 µm/px, DAPI channel 1
    if_px = 0.325
    s2 = 0.2125 / if_px
    Hi, Wi = int(W * s2 * 1.1), int(H * s2 * 1.1)
    M_fix2mov_if = T(Wi * 0.05, Hi * 0.04) @ R(90, Wi / 2, Hi / 2) @ T((Wi - W * s2) / 2, (Hi - H * s2) / 2) @ S(s2)
    if_dapi = make_moving(dapi, M_fix2mov_if, if_px, (Hi, Wi))
    other = make_moving(cv2.GaussianBlur(tissue.astype(np.float32), (0, 0), 20), M_fix2mov_if, if_px, (Hi, Wi))
    if_img = (np.stack([other, if_dapi, other * 0.5]) * 3000).astype(np.uint16)
    if_path = os.path.join(out_dir, "if.ome.tif")
    _write_pyr(if_path, if_img, if_px, "CYX", channel_names=["CK", "DAPI", "aSMA"])
    # serial IF: new nuclei, same tissue, small local warp, rotated -40°
    dapi2 = nuclei(60000)
    flow_x = cv2.GaussianBlur(rng.normal(0, 1, (H // 50, W // 50)).astype(np.float32), (0, 0), 2)
    flow_y = cv2.GaussianBlur(rng.normal(0, 1, (H // 50, W // 50)).astype(np.float32), (0, 0), 2)
    fx = cv2.resize(flow_x, (W, H)) * 120
    fy = cv2.resize(flow_y, (W, H)) * 120
    dapi2 = cv2.remap(dapi2, (xx + fx).astype(np.float32), (yy + fy).astype(np.float32), cv2.INTER_LINEAR)
    M_fix2mov_se = T(Wi * 0.06, Hi * 0.02) @ R(-40, Wi / 2, Hi / 2) @ T((Wi - W * s2) / 2, (Hi - H * s2) / 2) @ S(s2)
    se = make_moving(dapi2, M_fix2mov_se, if_px, (Hi, Wi))
    se_img = (np.stack([se, other]) * 3000).astype(np.uint16)
    se_path = os.path.join(out_dir, "serial_if.ome.tif")
    _write_pyr(se_path, se_img, if_px, "CYX", channel_names=["DAPI", "CD45"])
    sheet = pd.DataFrame([{"sample_id": "SYN1", "xenium_dir": xen, "he_path": he_path, "if_path": if_path,
                           "if_dapi_channel": "DAPI", "serial_if_path": se_path, "serial_if_dapi_channel": "DAPI"}])
    sheet_path = os.path.join(out_dir, "samples.csv")
    sheet.to_csv(sheet_path, index=False)
    return {"sheet": sheet_path, "truth": {"he": np.linalg.inv(M_fix2mov_he), "if": np.linalg.inv(M_fix2mov_if),
                                           "serial_if": np.linalg.inv(M_fix2mov_se)}, "tissue_shape": (H, W)}


def _json_clean(x):
    """NaN / inf -> None, numpy scalars -> Python, so the JSON written is strict (jq, JavaScript)."""
    if isinstance(x, dict):
        return {k: _json_clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_json_clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return _json_clean(x.tolist())
    return x


def write_json(obj, path: str, **kw) -> None:
    """Strict JSON (no NaN), file closed on return."""
    with open(path, "w") as f:
        json.dump(_json_clean(obj), f, allow_nan=False, default=str, **kw)


def read_json(path: str):
    with open(path) as f:
        return json.load(f)


def _write_pyr(path, data, px_um, axes, channel_names=None, levels=4, compression="zlib"):
    meta = {"axes": axes, "PhysicalSizeX": px_um, "PhysicalSizeY": px_um,
            "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"}
    if channel_names:
        meta["Channel"] = {"Name": channel_names}
    rgb = axes == "YXS"
    comp = dict(compression=compression)
    if isinstance(compression, (tuple, list)):         # ("jpeg", 90): tifffile >= 2023 wants compressionargs
        comp = dict(compression=compression[0], compressionargs={"level": compression[1]})
    with tifffile.TiffWriter(path, bigtiff=True) as tw:
        opts = dict(tile=(256, 256), photometric="rgb" if rgb else "minisblack", **comp)
        tw.write(data, subifds=levels - 1, metadata=meta, **opts)
        lvl = data
        for _ in range(levels - 1):
            if axes == "CYX":
                lvl = np.stack([cv2.resize(c, (c.shape[1] // 2, c.shape[0] // 2), interpolation=cv2.INTER_AREA) for c in lvl])
            else:
                lvl = cv2.resize(lvl, (lvl.shape[1] // 2, lvl.shape[0] // 2), interpolation=cv2.INTER_AREA)
            tw.write(lvl, subfiletype=1, **opts)


def transform_error_um(M_est: np.ndarray, M_true: np.ndarray, shape_hw: tuple, px_um: float,
                       mask: Optional[np.ndarray] = None) -> float:
    """Median distance (µm, Xenium frame) between estimated and true mappings of a grid of points."""
    H, W = shape_hw
    g = np.stack(np.meshgrid(np.linspace(0.2 * W, 0.8 * W, 9), np.linspace(0.3 * H, 0.7 * H, 9)), -1).reshape(-1, 2)
    pts_mov = apply(np.linalg.inv(M_true), g)
    return float(np.median(np.linalg.norm(apply(M_est, pts_mov) - g, axis=1)) * px_um)
