"""Crops, accuracy checks and side-by-side figures.

crop_case()        cut one region out of a Xenium bundle and out of an unaligned image of the same tissue -> a small,
                   self-contained test case (Xenium-style folder + moving image + reference transform).
warp_to_fixed()    resample a (small) moving image into the Xenium pixel grid with a given transform.
local_residuals()  tile-by-tile shift that remains between the Xenium DAPI and the registered nuclear image.
side_by_side()     figure: Xenium | H&E | IF, before and after alignment.

Points are (x, y); matrices are 3x3, moving full-resolution px -> Xenium full-resolution px (as in core.py).
"""
from __future__ import annotations

import json
import os
from typing import Optional, Sequence

import cv2
import numpy as np
import pandas as pd
import tifffile

from . import core as C


def _level0_pages(path: str) -> tuple:
    """(TiffFile, list of full-resolution pages — one per channel, or one RGB page)."""
    tf = tifffile.TiffFile(path)
    s = tf.series[0]
    lv = (s.levels if hasattr(s, "levels") else [s])[0]
    try:                                    # multi-file OME (Xenium morphology_focus): keep this file's page only
        multi = len({p.parent.filename for p in lv.pages if p is not None}) > 1
    except Exception:
        multi = False
    if multi:
        tf.close()
        tf = tifffile.TiffFile(path, is_ome=False)
        s = tf.series[0]
        lv = (s.levels if hasattr(s, "levels") else [s])[0]
    return tf, [p for p in lv.pages if p is not None]


def read_region(page, y0: int, y1: int, x0: int, x1: int) -> np.ndarray:
    """Read rows y0:y1, columns x0:x1 of one tiled TIFF page by decoding only the tiles that overlap it.
    WHY: whole-section images are 5-20 GB; a crop needs a few tiles. Outside the image the result is 0.
    Strip-stored (untiled) pages are read whole."""
    if not hasattr(page, "is_tiled"):          # TiffFrame (lightweight page) -> full page with tile layout
        page = page.aspage()
    y0, y1, x0, x1 = int(y0), int(y1), int(x0), int(x1)
    extra = tuple(page.shape[2:]) if page.ndim > 2 and page.shape[-1] in (3, 4) else ()
    out = np.zeros((y1 - y0, x1 - x0) + extra, page.dtype)
    if not page.is_tiled:
        a = page.asarray()
        a0, a1, b0, b1 = max(y0, 0), min(y1, a.shape[0]), max(x0, 0), min(x1, a.shape[1])
        if a1 > a0 and b1 > b0:
            out[a0 - y0:a1 - y0, b0 - x0:b1 - x0] = a[a0:a1, b0:b1]
        return out
    th, tw = page.tilelength, page.tilewidth
    ncol, nrow = -(-page.imagewidth // tw), -(-page.imagelength // th)
    fh = page.parent.filehandle
    for ty in range(max(y0 // th, 0), min(-(-y1 // th), nrow)):
        for tx in range(max(x0 // tw, 0), min(-(-x1 // tw), ncol)):
            i = ty * ncol + tx
            if page.databytecounts[i] == 0:
                continue
            fh.seek(page.dataoffsets[i])
            seg = page.decode(fh.read(page.databytecounts[i]), i)[0]
            seg = np.squeeze(seg) if seg is not None else None
            if seg is None:
                continue
            yy0, xx0 = ty * th, tx * tw
            a0, a1 = max(y0, yy0), min(y1, yy0 + seg.shape[0], page.imagelength)
            b0, b1 = max(x0, xx0), min(x1, xx0 + seg.shape[1], page.imagewidth)
            if a1 > a0 and b1 > b0:
                out[a0 - y0:a1 - y0, b0 - x0:b1 - x0] = seg[a0 - yy0:a1 - yy0, b0 - xx0:b1 - xx0]
    return out


def _channel_names(path: str) -> list:
    with tifffile.TiffFile(path) as tf:
        return C._ome_channel_names(tf)


def crop_case(xenium_dir: str, out_dir: str, center_um: Sequence[float], size_um: float = 1500.0,
              moving: Optional[dict] = None, pad_um: float = 250.0, levels: int = 4,
              rgb_jpeg_quality: Optional[int] = 90) -> dict:
    """Cut a square region (size_um, centred at center_um = (x, y) in Xenium µm) out of a Xenium bundle, and the
    matching region out of each unaligned moving image.

    moving: {name: {"path": ..., "M": 3x3 moving px -> Xenium px (any trusted alignment of the whole section),
                    "pixel_size_um": optional, "drop_channels": optional list of channel names to leave out}}.
    The moving crop is an axis-aligned box in the MOVING image's own frame (its rotation, mirror and pixel size are
    untouched) that contains the region plus pad_um on every side — so aligning the crops is a real test, and the
    whole-section transform, restricted to the crop, is kept as the reference in <out_dir>/reference.json.

    Writes <out_dir>/xenium/morphology_focus/<channel files> + experiment.xenium, <out_dir>/<name>.ome.tif.
    RGB crops are JPEG-compressed (rgb_jpeg_quality; None = lossless zlib) to keep test cases small; fluorescence
    crops are always lossless.
    No file name, path or identifier of the source images is written into the crops."""
    fixed_files = C.find_xenium_channels(xenium_dir)
    _, fpx = C.find_xenium_dapi(xenium_dir)
    half = size_um / 2 / fpx
    cx, cy = center_um[0] / fpx, center_um[1] / fpx
    fx0, fy0 = int(round(cx - half)), int(round(cy - half))
    n = int(round(2 * half))
    os.makedirs(os.path.join(out_dir, "xenium", "morphology_focus"), exist_ok=True)
    for f in fixed_files:
        tf, pages = _level0_pages(f)
        arr = read_region(pages[0], fy0, fy0 + n, fx0, fx0 + n)
        names = _channel_names(f)
        tf.close()
        # an older bundle has one morphology file (morphology_mip / morphology_focus.ome.tif): store it under the name
        # find_xenium_dapi looks for inside morphology_focus/
        out_name = os.path.basename(f) if len(fixed_files) > 1 else "morphology_focus_0000.ome.tif"
        C._write_pyr(os.path.join(out_dir, "xenium", "morphology_focus", out_name), arr, fpx, "YX",
                     levels=levels)
    C.write_json({"pixel_size": fpx}, os.path.join(out_dir, "xenium", "experiment.xenium"))
    ref = {"fixed_pixel_size_um": fpx, "size_um": size_um, "pad_um": pad_um, "fixed_shape_px": [n, n],
           "fixed_origin_px": [fx0, fy0], "moving": {}}
    for name, m in (moving or {}).items():
        M = np.asarray(m["M"], float)
        tf, pages = _level0_pages(m["path"])
        if not m.get("pixel_size_um"):
            with tifffile.TiffFile(m["path"]) as _tf:
                m = {**m, "pixel_size_um": C._ome_pixel_size(_tf)}
        mpx = m["pixel_size_um"]
        pad = pad_um / fpx
        corners = np.array([[fx0 - pad, fy0 - pad], [fx0 + n + pad, fy0 - pad],
                            [fx0 - pad, fy0 + n + pad], [fx0 + n + pad, fy0 + n + pad]])
        mc = C.apply(np.linalg.inv(M), corners)
        mx0, my0 = np.floor(mc.min(0)).astype(int)
        mx1, my1 = np.ceil(mc.max(0)).astype(int)
        chans = [read_region(p, my0, my1, mx0, mx1) for p in pages]
        rgb = chans[0].ndim == 3
        cn = _channel_names(m["path"]) if not rgb else None
        drop = set(m.get("drop_channels") or [])           # channels left out of the crop, by name
        if drop and cn and len(cn) == len(chans):
            keep = [i for i, c in enumerate(cn) if c not in drop]
            chans, cn = [chans[i] for i in keep], [cn[i] for i in keep]
        data = chans[0] if rgb else (chans[0] if len(chans) == 1 else np.stack(chans))
        tf.close()
        C._write_pyr(os.path.join(out_dir, f"{name}.ome.tif"), data, mpx,
                     "YXS" if rgb else ("YX" if data.ndim == 2 else "CYX"),
                     channel_names=cn if (cn and data.ndim == 3 and not rgb) else None, levels=levels,
                     compression=("jpeg", rgb_jpeg_quality) if (rgb and rgb_jpeg_quality) else "zlib")
        M_crop = C.T(-fx0, -fy0) @ M @ C.T(mx0, my0)          # moving-crop px -> fixed-crop px
        ref["moving"][name] = {"pixel_size_um": mpx, "M_reference_moving_px_to_xenium_px": M_crop.tolist(),
                               "shape_px": [int(my1 - my0), int(mx1 - mx0)], "origin_px": [int(mx0), int(my0)],
                               "reference_source": m.get("source", "")}
    C.write_json(ref, os.path.join(out_dir, "reference.json"), indent=2)
    return ref


def public_dataset_paths(data_dir: str) -> dict:
    """Files of one public 10x data set, in either of two layouts:
      simple (written by examples/data/download_public.py):  <data_dir>/he_image.ome.tif, he_imagealignment.csv,
          if_image.ome.tif, if_imagealignment.csv, xenium/, crops/
      archive (a shared folder of public data sets):  <data_dir>/images/<10x prefix>he_image.ome.tif, ...he_imagealignment.csv,
          ...if_image.ome.tif, ...if_imagealignment.csv, images/xenium/, and crops in derived/histology_align_crops/
    Returns {'xenium', 'he', 'he_matrix', 'if', 'if_matrix', 'crops'}; a file that does not exist is None."""
    import glob

    def one(suffix):
        hits = sorted(glob.glob(os.path.join(data_dir, suffix)) + glob.glob(os.path.join(data_dir, "images", "*" + suffix)))
        return hits[0] if hits else None
    archive = os.path.isdir(os.path.join(data_dir, "images"))
    xen = next((d for d in (os.path.join(data_dir, "xenium"), os.path.join(data_dir, "images", "xenium")) if os.path.isdir(d)), None)
    return {"xenium": xen, "he": one("he_image.ome.tif"), "he_matrix": one("he_imagealignment.csv"),
            "if": one("if_image.ome.tif"), "if_matrix": one("if_imagealignment.csv"),
            "crops": os.path.join(data_dir, "derived", "histology_align_crops") if archive else os.path.join(data_dir, "crops")}


def _read_full(path: str, channel: Optional[int] = None) -> np.ndarray:
    """Full-resolution array of a SMALL image: (Y, X), (Y, X, 3) or one channel of (C, Y, X)."""
    tf, pages = _level0_pages(path)
    a = pages[0].asarray() if (len(pages) == 1 or channel is None) else pages[channel].asarray()
    if channel is not None and len(pages) == 1 and a.ndim == 3 and a.shape[-1] not in (3, 4):
        a = a[channel]
    tf.close()
    return a


def warp_to_fixed(moving_path: str, M: np.ndarray, fixed_shape_hw: tuple, channel: Optional[int] = None,
                  nearest: bool = False) -> np.ndarray:
    """Resample a small moving image (a crop) into the Xenium pixel grid. For whole sections use
    core.write_registered_ome_tiff(), which works block-wise."""
    a = _read_full(moving_path, channel)
    H, W = fixed_shape_hw
    return cv2.warpAffine(np.ascontiguousarray(a), np.asarray(M, float)[:2], (W, H),
                          flags=cv2.INTER_NEAREST if nearest else cv2.INTER_LINEAR)


def grid_error_um(M_est: np.ndarray, M_ref: np.ndarray, fixed_shape_hw: tuple, px_um: float, n: int = 9) -> dict:
    """Distance (µm, Xenium frame) between where two transforms put the same moving points, on an n x n grid over
    the central 80 % of the fixed image. Median and maximum."""
    H, W = fixed_shape_hw
    g = np.stack(np.meshgrid(np.linspace(0.1 * W, 0.9 * W, n), np.linspace(0.1 * H, 0.9 * H, n)), -1).reshape(-1, 2)
    d = np.linalg.norm(C.apply(M_est, C.apply(np.linalg.inv(M_ref), g)) - g, axis=1) * px_um
    return {"median_um": float(np.median(d)), "max_um": float(d.max())}


def local_residuals(fixed_sig: np.ndarray, moving_sig: np.ndarray, um_per_px: float, tile_um: float = 100.0,
                    min_quality: float = 0.2, min_signal: float = 0.02) -> pd.DataFrame:
    """Shift that remains between two already-registered images, tile by tile (phase correlation on Hann-windowed,
    mean-subtracted tiles; OpenCV phaseCorrelate). One row per tile: centre (µm), dx, dy, shift (µm), response.
    WHY: one transform per image cannot follow local stretching; this map shows where and how much is left.
    It measures the same signal the aligner optimises (nuclei), on a dense grid of tiles — it is a check of local fit,
    not an independent ground truth. Tiles with little signal or a weak correlation peak are dropped."""
    t = int(round(tile_um / um_per_px))
    win = cv2.createHanningWindow((t, t), cv2.CV_32F)
    rows = []
    H, W = fixed_sig.shape
    for y in range(0, H - t + 1, t):
        for x in range(0, W - t + 1, t):
            a = fixed_sig[y:y + t, x:x + t].astype(np.float32)
            b = moving_sig[y:y + t, x:x + t].astype(np.float32)
            if a.std() < min_signal or b.std() < min_signal:
                continue
            (dx, dy), resp = cv2.phaseCorrelate(a - a.mean(), b - b.mean(), win)
            if resp < min_quality or max(abs(dx), abs(dy)) > t / 3:
                continue
            rows.append({"x_um": (x + t / 2) * um_per_px, "y_um": (y + t / 2) * um_per_px, "dx_um": dx * um_per_px,
                         "dy_um": dy * um_per_px, "shift_um": float(np.hypot(dx, dy) * um_per_px), "response": resp})
    return pd.DataFrame(rows, columns=["x_um", "y_um", "dx_um", "dy_um", "shift_um", "response"])


def _stretch(a: np.ndarray, lo: float = 1.0, hi: float = 99.7) -> np.ndarray:
    a = a.astype(np.float32)
    p0, p1 = np.percentile(a, [lo, hi])
    return np.clip((a - p0) / max(p1 - p0, 1e-6), 0, 1)


def composite(channels: Sequence[np.ndarray], colors: Sequence[Sequence[float]]) -> np.ndarray:
    """Additive colour composite of fluorescence channels (each stretched 1-99.7 %; display only)."""
    out = np.zeros(channels[0].shape + (3,), np.float32)
    for ch, col in zip(channels, colors):
        out += _stretch(ch)[..., None] * np.asarray(col, np.float32)
    return np.clip(out, 0, 1)


def side_by_side(columns: list, path: str, title: str = "", zoom_um: Optional[float] = 300.0, px_um: float = 0.2125, dpi: int = 130,
                 max_px: int = 1400, row_labels: Optional[Sequence[str]] = None) -> None:
    """Figure with one column per image and rows 'before' (as scanned), 'after' (in the Xenium grid) and, with
    zoom_um, a centre zoom of the 'after' row. columns: [{"title", "before": RGB/gray array, "after": array in the
    Xenium grid, "before_um_per_px": float}]. Arrays are float 0-1 or uint8. Only for small images (crops).
    A scale bar without text is drawn in every panel whose pixel size is known (lengths in the row labels)."""
    from matplotlib.figure import Figure          # no pyplot: never touches the user's backend or open figures
    from matplotlib.patches import Rectangle

    def small(a):
        f = max(a.shape[:2]) / max_px
        a = a if f <= 1 else cv2.resize(a, (int(a.shape[1] / f), int(a.shape[0] / f)), interpolation=cv2.INTER_AREA)
        return a if a.dtype == np.uint8 else np.clip(a, 0, 1)
    def bar(ax_, shape, um_per_px, um):
        """White scale bar with a black edge, lower right; `shape` = shape of the array as drawn."""
        L = um / um_per_px
        x1, y = shape[1] * 0.95, shape[0] * 0.94
        ax_.plot([x1 - L, x1], [y, y], color="black", lw=4.0, solid_capstyle="butt")
        ax_.plot([x1 - L, x1], [y, y], color="white", lw=2.4, solid_capstyle="butt")

    nrow = 3 if zoom_um else 2
    fig = Figure(figsize=(4.2 * len(columns), 4.3 * nrow))
    ax = fig.subplots(nrow, len(columns), squeeze=False)
    for j, c in enumerate(columns):
        b, a = c["before"], c["after"]
        b, a = (np.clip(b, 0, 1) if b.dtype != np.uint8 else b), (np.clip(a, 0, 1) if a.dtype != np.uint8 else a)
        sb, sa = small(b), small(a)
        ax[0, j].imshow(sb, cmap="gray")
        ax[0, j].set_title(c["title"], fontsize=11)
        if c.get("before_um_per_px"):
            bar(ax[0, j], sb.shape, c["before_um_per_px"] * b.shape[1] / sb.shape[1], 250)
        ax[1, j].imshow(sa, cmap="gray")
        bar(ax[1, j], sa.shape, px_um * a.shape[1] / sa.shape[1], 250)
        if zoom_um:
            h = int(zoom_um / px_um / 2)
            cy, cx = a.shape[0] // 2, a.shape[1] // 2
            ax[2, j].imshow(a[cy - h:cy + h, cx - h:cx + h], cmap="gray")
            bar(ax[2, j], (2 * h, 2 * h), px_um, 50)
            f = max(a.shape[:2]) / max_px if max(a.shape[:2]) > max_px else 1.0
            ax[1, j].add_patch(Rectangle(((cx - h) / f, (cy - h) / f), 2 * h / f, 2 * h / f, fill=False,
                                             ec="yellow", lw=1.2))
    labels = list(row_labels) if row_labels else (["Before: as scanned (bar 250 µm)", "After: in the Xenium grid (bar 250 µm)"]
                                                  + ([f"After: centre {zoom_um:.0f} µm (bar 50 µm)"] if zoom_um else []))
    for i, lab in enumerate(labels[:nrow]):
        ax[i, 0].set_ylabel(lab, fontsize=11)
    for a_ in ax.ravel():
        a_.set_xticks([])
        a_.set_yticks([])
    if title:
        fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=dpi)


def pyramid_copy(src_path: str, dst_path: str, pixel_size_um: Optional[float] = None, levels: int = 6,
                 tile: int = 512, strip_rows: int = 4096) -> str:
    """Write a tiled, pyramidal OME-TIFF copy of a large image that has no pyramid (for example a Visium HD
    `tissue_image.btf`). Level 0 is copied unchanged, strip by strip, so only one strip and the half-size level are
    in memory at a time; lower levels are made by 2 x 2 area averaging. The source is not changed.
    pixel_size_um: written into the OME header (default: the pixel size the source states)."""
    with tifffile.TiffFile(src_path) as tf:
        page = tf.pages[0]
        H, W = page.shape[:2]
        rgb = page.ndim == 3 and page.shape[2] in (3, 4)
        px = pixel_size_um or C._ome_pixel_size(tf) or C.PyramidImage(src_path).pixel_size
        half = []

        def tiles():
            for y0 in range(0, H, strip_rows):
                strip = read_region(page, y0, min(y0 + strip_rows, H), 0, W)
                half.append(cv2.resize(strip, (W // 2, max(1, strip.shape[0] // 2)), interpolation=cv2.INTER_AREA))
                for ty in range(0, strip.shape[0], tile):
                    for tx in range(0, W, tile):
                        t = strip[ty:ty + tile, tx:tx + tile]
                        if t.shape[:2] != (tile, tile):
                            pad = ((0, tile - t.shape[0]), (0, tile - t.shape[1])) + (((0, 0),) if t.ndim == 3 else ())
                            t = np.pad(t, pad)
                        yield t

        meta = {"axes": "YXS" if rgb else "YX", "PhysicalSizeX": px, "PhysicalSizeY": px,
                "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"}
        opts = dict(tile=(tile, tile), compression="zlib", photometric="rgb" if rgb else "minisblack")
        with tifffile.TiffWriter(dst_path, bigtiff=True) as tw:
            tw.write(tiles(), shape=page.shape, dtype=page.dtype, subifds=levels - 1, metadata=meta, **opts)
            lvl = np.concatenate(half)
            for _ in range(levels - 1):
                tw.write(lvl, subfiletype=1, **opts)
                lvl = cv2.resize(lvl, (max(1, lvl.shape[1] // 2), max(1, lvl.shape[0] // 2)), interpolation=cv2.INTER_AREA)
    return dst_path
