"""QuPath projects for checking alignments: one project per sample, holding the in situ image and every aligned image.

Why: the QC grade says whether a fit is globally consistent, not whether nuclei land on nuclei everywhere. The check
that settles it is to look. In these projects every image is in the pixel grid of the in situ DAPI image (the in situ
image natively, the others because they were resampled onto it), so the same coordinates are the same place in every
image, and an annotation drawn on one can be copied to the others unchanged.

Needs: QuPath (0.5 or newer; written for 0.7) and the registered images, i.e. `histology-align align ... --write-registered`.
Images are linked by path, not copied. Safe to re-run: images already in a project are kept, with their annotations.
Close QuPath before running (a project that is open in QuPath must not be modified from outside).

    histology-align qupath alignment_out/ --projects qupath_projects/
"""
from __future__ import annotations

import glob
import json
import os
import re
import shutil
import subprocess
import tempfile
from typing import Optional

from . import core as C

# ---- channel colours ------------------------------------------------------------------------------------------------
COLOR_NAMES = {"blue": (0, 0, 255), "red": (255, 0, 0), "green": (0, 255, 0), "yellow": (255, 255, 0),
               "white": (255, 255, 255), "cyan": (0, 255, 255), "magenta": (255, 0, 255), "orange": (255, 165, 0)}
# Default colour of a channel, from text found in its name (first match wins; case does not matter):
# nuclei blue, membrane / boundary and epithelial stains red, interior RNA (18S, cytoplasmic) yellow, interior protein
# green. Colours are display only: they never change pixel values. A key matches at the start of a word of the name
# (so 'sma' matches 'SMA' but not 'plasma'); a key that starts with a digit matches a number that is not part of a
# longer number ('488' matches 'AF488').
# The Xenium stains are named 'DAPI', 'ATP1A1/CD45/E-Cadherin', '18S', 'alphaSMA/Vimentin'. An IF usually carries the
# filter names of the microscope, so the common filters are listed too (FITC / GFP / 488 green, TRITC / Cy3 / R-B /
# 555 / 594 red, Cy5 / 647 white). Change any of them with `channel_colors`, and give channels their stain names
# with `channel_names`.
DEFAULT_CHANNEL_COLORS = (
    ("dapi", "blue"), ("hoechst", "blue"), ("nucle", "blue"),
    ("18s", "yellow"),
    ("cadherin", "red"), ("atp1a1", "red"), ("cd45", "red"), ("boundary", "red"), ("membrane", "red"),
    ("ck19", "red"), ("krt", "red"), ("pan-ck", "red"), ("panck", "red"), ("epcam", "red"),
    ("vim", "green"), ("alphasma", "green"), ("sma", "green"), ("interior", "green"),
    ("fitc", "green"), ("gfp", "green"), ("488", "green"),
    ("tritc", "red"), ("cy3", "red"), ("r-b", "red"), ("555", "red"), ("594", "red"), ("texas", "red"),
    ("cy5", "white"), ("647", "white"))
_FALLBACK = ("cyan", "magenta", "orange", "white")


def _rgb(c) -> list:
    if isinstance(c, str):
        if c.lower() not in COLOR_NAMES:
            raise ValueError(f"colour '{c}': use one of {sorted(COLOR_NAMES)} or [r, g, b]")
        return list(COLOR_NAMES[c.lower()])
    return [int(v) for v in c]


def _key_in(key: str, name: str) -> bool:
    """True if `key` starts a word of `name` (case-insensitive); see DEFAULT_CHANNEL_COLORS."""
    k = re.escape(key.lower())
    pat = rf"(?<!\d){k}(?!\d)" if key[:1].isdigit() else rf"(?<![a-z]){k}"
    return re.search(pat, name.lower()) is not None


def channel_table(names: list, channel_colors: Optional[dict] = None, channel_names: Optional[dict] = None) -> list:
    """[[name, r, g, b], ...] for the channels of one image.
    channel_names: {text in the name stored in the file: name to show}, e.g. {"FITC": "VIM", "R-B": "CK19"}.
    channel_colors: {text in the stored OR shown name: colour}, colour = a name in COLOR_NAMES or [r, g, b];
    it is looked up before the defaults. A channel that nothing matches gets cyan, magenta, orange, white in turn."""
    out, spare = [], 0
    for nm in names:
        shown = next((v for k, v in (channel_names or {}).items() if k.lower() in nm.lower()), nm)
        col = next((v for k, v in (channel_colors or {}).items() if k.lower() in nm.lower() or k.lower() in shown.lower()), None)
        if col is None:
            col = next((v for k, v in DEFAULT_CHANNEL_COLORS if _key_in(k, shown) or _key_in(k, nm)), None)
        if col is None:
            col, spare = _FALLBACK[spare % len(_FALLBACK)], spare + 1
        out.append([shown] + _rgb(col))
    return out


def _ome_names(path: str) -> list:
    import tifffile
    from .core import _ome_channel_names
    try:
        with tifffile.TiffFile(path) as tf:
            names = _ome_channel_names(tf)
    except Exception:
        return []
    import re
    return [] if all(re.fullmatch(r"ch\d+", n) for n in names) else names      # 'ch0' = the file names no channel


GROOVY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_qupath_projects.groovy")


def find_qupath(qupath: Optional[str] = None) -> str:
    """The QuPath command-line program: the argument, else $QUPATH, else `QuPath` on the PATH, else the usual
    install places on macOS / Windows / Linux."""
    cands = [qupath, os.environ.get("QUPATH"), shutil.which("QuPath"), shutil.which("qupath")]
    cands += sorted(glob.glob("/Applications/QuPath*.app/Contents/MacOS/QuPath*"), reverse=True)
    cands += sorted(glob.glob(r"C:\Program Files\QuPath*\QuPath*console*.exe"), reverse=True)
    cands += sorted(glob.glob(os.path.expanduser("~/QuPath*/bin/QuPath*")) + glob.glob("/opt/QuPath*/bin/QuPath*"), reverse=True)
    for c in cands:
        if c and os.path.isfile(c):
            return c
    raise FileNotFoundError("QuPath not found: pass --qupath or set the QUPATH environment variable to the QuPath program")


def collect_jobs(out_root: str, projects_dir: str, channel_colors: Optional[dict] = None,
                 channel_names: Optional[dict] = None) -> tuple:
    """Read every <out_root>/<sample>/*_transform.json. Returns (jobs for the Groovy script, list of images that
    have no registered OME-TIFF yet). channel_colors / channel_names: see channel_table."""
    ct = lambda names: channel_table(names, channel_colors, channel_names)
    jobs, missing = [], []
    for sdir in sorted(d for d in glob.glob(os.path.join(out_root, "*")) if os.path.isdir(d)):
        recs = [C.read_json(f) | {"_json": f} for f in sorted(glob.glob(os.path.join(sdir, "*_transform.json")))]
        if not recs:
            continue
        sid = os.path.basename(sdir)
        fixed = recs[0]["fixed_path"]
        fnames = _ome_names(fixed)                           # a Xenium folder: all four stain names; a plain file: its own
        images = [{"name": f"in_situ | {sid}", "path": os.path.abspath(fixed), "kind": "in_situ",
                   "type": "FLUORESCENCE", "channels": ct(fnames) if fnames else None,
                   "channel_single": ct([fnames[0] if fnames else "DAPI"])[0],
                   "description": f"the fixed image (reference pixel grid, {recs[0]['fixed_pixel_size_um']} um/px)"}]
        # the other stains of the in situ run (same pixel grid), one image each: needed to judge an IF of a
        # neighbouring section, where an epithelial or stromal stain says more than nuclei
        extras = []
        for r in recs:
            extras += [e for e in r.get("fixed_extra_paths", []) if e not in extras and os.path.exists(e)]
        files = sorted([fixed] + extras)                     # file order = channel order of the OME header
        for e in extras:
            stem = re.sub(r"^(ch|morphology_focus_)\d+_?", "", os.path.basename(e).replace(".ome.tif", "")) or \
                os.path.basename(e).replace(".ome.tif", "")
            own = fnames[files.index(e)] if len(fnames) == len(files) else stem
            images.append({"name": f"in_situ {own.replace('/', '+')} | {sid}", "path": os.path.abspath(e),
                           "kind": "in_situ", "type": "FLUORESCENCE", "extra": True, "channel_single": ct([own])[0],
                           "description": f"another stain of the in situ run ({own}; same pixel grid)"})
        for r in recs:
            reg = r["_json"].replace("_transform.json", "_registered.ome.tif")
            kind = r["name"][len(sid) + 1:] if r["name"].startswith(sid + "_") else r["name"]
            q = r["qc"]
            if not os.path.exists(reg):
                missing.append(reg)
                continue
            rm = q.get("keypoint_rmse_um")
            desc = (f"{kind}: QC {q['status']}" + (f" ({q['reasons']})" if q.get("reasons") else "")
                    + (f"; keypoint RMSE {rm:.1f} um" if isinstance(rm, (int, float)) and rm == rm else "")
                    + f"; {q.get('n_keypoint_inliers', '?')} keypoints; signal {q.get('signal', '?')}. "
                    "The grade is a global check, not a bound on local error: look at several regions. "
                    "This image is resampled (bilinear) into the in situ pixel grid: use it to look and to annotate; "
                    "measure intensities on the original image through the saved transform. "
                    f"Source: {os.path.basename(r['moving_path'])}")
            # the QC word is in the image name, so a CHECK / FAIL fit stands out in the QuPath image list
            # 'key' = the name without the grade: the Groovy script finds an image added under another grade by it
            # and renames it, so a re-run after the grade changed does not add the image a second time
            images.append({"name": f"{kind} | {sid} | align {q['status']}", "key": f"{kind} | {sid} | align ", "path": os.path.abspath(reg), "kind": kind,
                           "type": "BRIGHTFIELD_H_E" if r["moving_kind"] == "rgb" else "FLUORESCENCE", "description": desc,
                           "channels": ct(_ome_names(reg)) if r["moving_kind"] != "rgb" and os.path.getsize(reg) else None})
        if len(images) > 1:
            jobs.append({"dir": os.path.abspath(os.path.join(projects_dir, sid)), "sample_id": sid, "images": images})
    return jobs, missing


def make_qupath_projects(out_root: str, projects_dir: Optional[str] = None, qupath: Optional[str] = None,
                         channel_colors: Optional[dict] = None, channel_names: Optional[dict] = None) -> list:
    """One QuPath project per sample of an alignment output folder. Returns the project folders.
    out_root: the --out folder of `histology-align align` (run with --write-registered).
    projects_dir: where the projects go (default <out_root>/qupath_projects).
    channel_colors, channel_names: colours and shown names of fluorescence channels, for the in situ stains and for
    every aligned IF (see channel_table). Defaults: nuclei blue, membrane stains red, 18S yellow, interior protein
    green. They are applied again on every run, so a project can be re-coloured by running this again."""
    projects_dir = projects_dir or os.path.join(out_root, "qupath_projects")
    jobs, missing = collect_jobs(out_root, projects_dir, channel_colors, channel_names)
    for m in missing:
        print(f"skipped (no registered image; run align with --write-registered): {m}")
    if not jobs:
        raise FileNotFoundError(f"no sample with a registered image under {out_root}")
    exe = find_qupath(qupath)
    os.makedirs(projects_dir, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump(jobs, f)
    try:
        res = subprocess.run([exe, "script", GROOVY, "--args", f.name], capture_output=True, text=True)
    finally:
        os.unlink(f.name)
    with open(os.path.join(projects_dir, "make_qupath_projects.log"), "a") as fh:
        fh.write(res.stdout + res.stderr)
    print("\n".join(ln for ln in res.stdout.splitlines() if ln.startswith(("IMG", "MADE", "UPDATED", "DONE"))))
    if res.returncode != 0 or "DONE" not in res.stdout:
        raise RuntimeError("QuPath did not finish:\n" + res.stderr[-2000:])
    write_review_log(jobs, projects_dir)
    return [j["dir"] for j in jobs]


REVIEW_COLUMNS = ["sample_id", "image", "grade", "reasons", "reviewer", "date", "decision", "notes"]


def write_review_log(jobs: list, projects_dir: str) -> str:
    """<projects_dir>/review_log.csv: one row per aligned image, for the person who reviews it to fill in
    (reviewer, date, decision = accepted / corrected / rejected, notes). Rows already there are kept as they are;
    rows for new images are added, so running the builder again never erases a review."""
    import pandas as pd
    path = os.path.join(projects_dir, "review_log.csv")
    old = pd.read_csv(path, dtype=str) if os.path.exists(path) else pd.DataFrame(columns=REVIEW_COLUMNS)
    seen = set(zip(old.sample_id, old.image))
    new = []
    for j in jobs:
        for im in j["images"]:
            if im.get("kind") == "in_situ":
                continue
            key = (j["sample_id"], im["key"].rstrip(" |").replace(" | align", ""))
            if key in seen:
                continue
            grade = im["name"].rsplit("align ", 1)[-1]
            reasons = im["description"].split("(", 1)[1].split(")", 1)[0] if "(" in im["description"].split(";")[0] else ""
            new.append(dict(zip(REVIEW_COLUMNS, [key[0], key[1], grade, reasons, "", "", "", ""])))
    pd.concat([old, pd.DataFrame(new, columns=REVIEW_COLUMNS)]).to_csv(path, index=False)
    return path
