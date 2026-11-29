"""Tests on synthetic images (known transforms). They prove the code paths and the geometry, not real-data accuracy.
Run: pytest -q tests      (about 20-30 s)"""
import json
import os

import numpy as np
import pandas as pd
import pytest

import histology_align as ha
from histology_align import core as C
from histology_align import crops as K


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("syn"))
    C.VERBOSE = False
    s = C.make_synthetic_set(d, seed=0, size_px=4000)          # 0.85 mm "section"
    s["dir"] = d
    s["row"] = pd.read_csv(s["sheet"]).iloc[0].to_dict()
    return s


def test_geometry_helpers():
    M = C.T(30, -12) @ C.R(37) @ C.S(1.3)
    src = np.random.default_rng(0).uniform(0, 1000, (20, 2))
    assert np.allclose(C.fit_similarity(src, C.apply(M, src)), M, atol=1e-6)
    d = C.decompose(C.T(5, 5) @ C.R(20) @ C.F_x(0) @ C.S(0.9))
    assert d["reflection"] and abs(d["scale"] - 0.9) < 1e-6


def test_same_section_he(syn, tmp_path):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["he_path"], signal="dapi")
    err = C.transform_error_um(res["M_mov2fix_px"], syn["truth"]["he"], syn["tissue_shape"], fpx)
    assert err < 2.0, err                                    # rotated 23°, mirrored, other pixel size
    assert res["qc"]["reflection"]
    paths = ha.write_outputs(res, str(tmp_path), "he")
    raw = open(paths["xe_matrix"], "rb").read()               # Xenium Explorer needs CRLF and no trailing newline
    assert b"\r\n" in raw and not raw.endswith(b"\n")
    rec = json.load(open(paths["json"]))
    assert np.allclose(rec["M_moving_px_to_xenium_px"], res["M_mov2fix_px"])


def test_same_section_if_channel_by_name(syn):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["if_path"], moving_channel="DAPI", signal="dapi")
    assert C.transform_error_um(res["M_mov2fix_px"], syn["truth"]["if"], syn["tissue_shape"], fpx) < 2.0


def test_serial_section_wrong_fit_is_never_graded_pass(syn):
    """The synthetic 'serial' image has other nuclei and a near-symmetric tissue outline, so the orientation search can
    end 180° off (seen at every image size tried). The contract tested here: a fit that is far from the truth must be
    flagged CHECK or FAIL, never PASS."""
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["serial_if_path"], moving_channel="DAPI", serial=True, signal="auto")
    err = C.transform_error_um(res["M_mov2fix_px"], syn["truth"]["serial_if"], syn["tissue_shape"], fpx)
    assert err < 60.0 or res["qc"]["status"] != "PASS", (err, res["qc"]["status"])


def test_crop_reference_and_registered_image(syn, tmp_path):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    out = str(tmp_path / "case")
    ref = ha.crop_case(syn["row"]["xenium_dir"], out, center_um=(425, 425), size_um=400,
                       moving={"he": {"path": syn["row"]["he_path"], "M": syn["truth"]["he"]}}, pad_um=60, levels=3)
    M_ref = np.array(ref["moving"]["he"]["M_reference_moving_px_to_xenium_px"])
    cf, _ = C.find_xenium_dapi(os.path.join(out, "xenium"))
    dapi = K._read_full(cf)
    assert dapi.shape == tuple(ref["fixed_shape_px"])
    reg = ha.warp_to_fixed(os.path.join(out, "he.ome.tif"), M_ref, dapi.shape)
    nuc = C.nuclear_signal(reg, "rgb")
    assert C.ncc(C._norm01(dapi), nuc) > 0.5                 # the reference transform puts H&E nuclei on DAPI nuclei
    lr = ha.local_residuals(C._norm01(dapi), nuc, fpx, tile_um=50)
    assert len(lr) > 5 and lr.shift_um.median() < 1.0
    assert K.grid_error_um(M_ref, M_ref, dapi.shape, fpx)["max_um"] < 1e-6


def test_read_region_matches_full_read(syn):
    tf, pages = K._level0_pages(syn["row"]["he_path"])
    full = pages[0].asarray()
    part = ha.read_region(pages[0], 100, 700, 250, 900)
    tf.close()
    assert np.array_equal(part, full[100:700, 250:900])


def test_batch_cli(syn, tmp_path):
    from histology_align.cli import main
    main(["align", syn["sheet"], "--out", str(tmp_path / "out")])
    q = pd.read_csv(tmp_path / "out" / "alignment_qc_summary.csv")
    assert set(q.image) == {"he", "if", "serial_if"} and "ERROR" not in set(q.status)


def test_sample_sheet_with_a_plain_dapi_file(syn, tmp_path):
    """Any platform: give the DAPI OME-TIFF itself instead of a Xenium output folder."""
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    row = {"sample_id": "S", "dapi_path": fixed, "he_path": syn["row"]["he_path"]}      # pixel size from the OME header
    out = C.run_sample(row, str(tmp_path))
    assert len(out) == 1 and out[0]["status"] != "ERROR", out
    M = np.array(json.load(open(out[0]["json"]))["M_moving_px_to_xenium_px"])
    assert C.transform_error_um(M, syn["truth"]["he"], syn["tissue_shape"], fpx) < 2.0


def test_qupath_jobs_are_collected_without_qupath(tmp_path):
    """collect_jobs reads the transform JSONs: one project per sample, the fixed image first, the QC grade in the
    image name, and an image without a registered OME-TIFF is reported, not added. (QuPath itself is not needed.)"""
    import json
    from histology_align.qupath import collect_jobs
    d = tmp_path / "out" / "s1"
    d.mkdir(parents=True)
    for kind, mk, status in (("he", "rgb", "PASS"), ("serial_if", "fluor", "CHECK")):
        json.dump({"name": f"s1_{kind}", "fixed_path": str(tmp_path / "dapi.ome.tif"), "fixed_pixel_size_um": 0.2125,
                   "moving_path": f"{kind}.ome.tif", "moving_kind": mk,
                   "qc": {"status": status, "reasons": "", "keypoint_rmse_um": 1.0, "n_keypoint_inliers": 12, "signal": "dapi"}},
                  open(d / f"s1_{kind}_transform.json", "w"))
    (d / "s1_he_registered.ome.tif").write_bytes(b"")
    jobs, missing = collect_jobs(str(tmp_path / "out"), str(tmp_path / "qp"))
    assert len(jobs) == 1 and [i["name"] for i in jobs[0]["images"]] == ["in_situ | s1", "he | s1 | align PASS"]
    assert jobs[0]["images"][1]["key"] == "he | s1 | align "       # the grade is not part of the identity of an image
    assert jobs[0]["images"][1]["type"] == "BRIGHTFIELD_H_E"
    assert len(missing) == 1 and missing[0].endswith("s1_serial_if_registered.ome.tif")


# ---------------------------------------------------------------------------------------------------------------------
# v0.4.0: one test per bug found in the code review of 2026-11-28
# ---------------------------------------------------------------------------------------------------------------------

def _blob(shape, cy, cx, r=6):
    y, x = np.mgrid[:shape[0], :shape[1]]
    return np.exp(-((y - cy) ** 2 + (x - cx) ** 2) / (2 * r * r)).astype(np.float32)


def test_coarse_shift_with_images_of_different_size():
    """The shift between a large fixed image and a small moving image, tissue far from the centre."""
    fixed, moving = _blob((300, 500), 250, 440), _blob((90, 110), 20, 30)
    dx, dy, _ = C._xcorr_shift(fixed, moving)
    assert (dx, dy) == (410, 230)
    dx, dy, _ = C._xcorr_shift(moving, fixed)                # and the other way round (negative shifts)
    assert (dx, dy) == (-410, -230)


def test_two_point_fit_is_never_mirrored_and_ransac_still_finds_a_mirror():
    rng = np.random.default_rng(1)
    for _ in range(200):
        M = C.T(*rng.uniform(-50, 50, 2)) @ C.R(rng.uniform(0, 360)) @ C.S(rng.uniform(0.5, 2))
        src = rng.uniform(0, 1000, (2, 2))
        Mf = C.fit_similarity(src, C.apply(M, src))
        assert not C.decompose(Mf)["reflection"] and np.allclose(Mf, M, atol=1e-6)
    Mm = C.T(40, 10) @ C.R(33) @ C.F_x(200) @ C.S(1.2)       # a mirrored image: RANSAC must find it from 2-point samples
    src = rng.uniform(0, 1000, (30, 2))
    dst = C.apply(Mm, src)
    dst[:8] += rng.uniform(100, 300, (8, 2))                 # 8 wrong matches
    Mr, inl = C.ransac_fit(src, dst, "similarity", 3.0, iters=300)
    assert np.allclose(Mr, Mm, atol=1e-6) and inl.sum() == 22


def test_level_map_is_pixel_centre_exact(tmp_path):
    """A blob at a known full-resolution place is found at that place through read() and its level map."""
    img = (_blob((1500, 2100), 1101.0, 1603.0, r=14) * 60000).astype(np.uint16)
    p = str(tmp_path / "blob.ome.tif")
    C._write_pyr(p, img, 0.25, "YX")
    im = C.PyramidImage(p, 0.25, kind="fluor")
    for um in (0.25, 0.7, 2.0, 4.0):
        a, _, L = im.read(um)
        a = a.astype(float)
        yy, xx = np.mgrid[:a.shape[0], :a.shape[1]]
        c = np.array([[(xx * a).sum() / a.sum(), (yy * a).sum() / a.sum()]])
        full = C.apply(L, c)[0]
        assert np.abs(full - [1603.0, 1101.0]).max() < 0.35, (um, full)      # v0.3.0: off by up to 7.5 px at 4 µm/px
    im.close()


def _qc(**kw):
    q = {"n_keypoints": 30, "n_keypoint_inliers": 28, "keypoint_rmse_um": 1.0, "tissue_overlap": 0.9, "scale": 1.0,
         "expected_scale": 1.0, "anisotropy": 1.0, "model": "similarity", "init": "search", "refine": True}
    q.update(kw)
    return q


def test_qc_rules_can_fire():
    assert C._qc_status(_qc(), False) == ("PASS", "")
    assert C._qc_status(_qc(tissue_overlap=0.3), False)[0] == "CHECK"                    # alone: CHECK, not FAIL
    assert C._qc_status(_qc(tissue_overlap=0.3, n_keypoint_inliers=3), False)[0] == "FAIL"
    assert C._grade(["few keypoints", "dapi and tissue solutions disagree by 800 µm — review"]) == "FAIL"
    assert C._grade(["ambiguous orientation (0.98)", "scale differs from pixel-size ratio"]) == "CHECK"
    assert "disagree" in C._qc_status(_qc(n_keypoint_inliers=10), False)[1]                   # 10 of 30 tiles kept
    assert "shear" in C._qc_status(_qc(model="affine", anisotropy=1.3), True)[1]
    assert C._qc_status(_qc(model="affine", anisotropy=1.05), True)[0] == "PASS"
    assert "pixel size" in C._qc_status(_qc(pixel_size_estimated=True), False)[1]
    assert abs(C.decompose(np.diag([1.2, 1.0, 1.0]))["anisotropy"] - 1.2) < 1e-9
    assert abs(C.decompose(C.R(30) @ C.S(1.7))["anisotropy"] - 1.0) < 1e-9


def test_tissue_mask_measures_extent_not_texture():
    rng = np.random.default_rng(0)
    full = rng.uniform(0.2, 1.0, (400, 400)).astype(np.float32)            # a frame that is all tissue
    assert C.tissue_mask(full, 2.0).mean() > 0.99
    half = full.copy()
    half[:, 200:] = 0                                                      # tissue on the left half only
    assert 0.45 < C.tissue_mask(half, 2.0).mean() < 0.56


def test_refine_false_in_a_sheet_is_respected(syn, tmp_path):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    src = np.array([[500., 500.], [3000., 700.], [1500., 3000.], [2800., 2900.]])
    dst = C.apply(syn["truth"]["he"] @ C.T(40, 0), src)                    # a hand fit that is 40 px off on purpose
    lm = str(tmp_path / "lm.csv")
    pd.DataFrame({"fixed_x": dst[:, 0], "fixed_y": dst[:, 1], "moving_x": src[:, 0], "moving_y": src[:, 1]}).to_csv(lm, index=False)
    sheet = str(tmp_path / "s.csv")
    pd.DataFrame([{"sample_id": "S", "xenium_dir": syn["row"]["xenium_dir"], "he_path": syn["row"]["he_path"],
                   "he_landmarks": lm, "he_refine": "false"}]).to_csv(sheet, index=False)
    q = C.run_batch(sheet, str(tmp_path / "o")).iloc[0]                    # pandas reads the cell as the boolean False
    assert q["refine"] in (False, "False") and q["init"] == "landmarks" and q["n_keypoints"] == 4
    M = np.array(json.load(open(q["json"]))["M_moving_px_to_xenium_px"])
    assert np.allclose(C.apply(M, src), dst, atol=1e-3)                    # the hand fit was kept as given


def test_rewrite_after_refit_rewrites_everything(syn, tmp_path):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["if_path"], moving_channel="DAPI")
    paths = ha.write_outputs(res, str(tmp_path), "s_if", write_registered=True)
    before = {k: open(paths[k], "rb").read() for k in ("qc_png", "registered_ome_tif", "xe_keypoints")}
    M_new = C.T(300, 0) @ res["M_mov2fix_px"]                              # a "hand correction" that is 300 px off
    src = np.array([[300., 300.], [2500., 400.], [900., 2600.]])
    dst = C.apply(M_new, src)
    lm = pd.DataFrame({"fixed_x": dst[:, 0], "fixed_y": dst[:, 1], "moving_x": src[:, 0], "moving_y": src[:, 1]})
    rec = ha.rewrite_after_refit(paths["json"], M_new, landmarks=lm)
    assert np.allclose(rec["M_moving_px_to_xenium_px"], M_new) and rec["qc"]["init"] == "matrix" and "refit" in rec["qc"]
    assert rec["qc"]["n_keypoints"] == 3 and rec["qc"]["tissue_overlap"] < res["qc"]["tissue_overlap"]
    for k in before:                                                       # every file describes the new fit
        assert open(paths[k], "rb").read() != before[k], k
    assert np.allclose(np.loadtxt(paths["xe_matrix"], delimiter=","), M_new)
    with ha.core.tifffile.TiffFile(paths["registered_ome_tif"]) as tf:      # channel names survive the resampling
        names = C._ome_channel_names(tf)
    with ha.core.tifffile.TiffFile(syn["row"]["if_path"]) as tf:
        assert names == C._ome_channel_names(tf) and "DAPI" in names
    rec2 = ha.rewrite_after_refit(paths["json"], res["M_mov2fix_px"])       # without landmarks: no stale keypoint file
    assert not os.path.exists(paths["xe_keypoints"]) and rec2["qc"]["n_keypoints"] == 0


def test_landmarks_in_um_need_the_moving_pixel_size(tmp_path):
    f = str(tmp_path / "lm.csv")
    pd.DataFrame({"fixed_x": [1., 2.], "fixed_y": [1., 2.], "moving_x": [1., 2.], "moving_y": [1., 2.]}).to_csv(f, index=False)
    with pytest.raises(ValueError):
        C.load_landmark_pairs(f, "pairs_um", 0.2125, None)
    assert len(C.load_landmark_pairs(f, "pairs_px", 0.2125, None)) == 2
    with pytest.raises(ValueError):
        C.refit_from_landmarks(f, "pairs_px", 0.2125, 0.25, model="affine")      # 2 pairs cannot give an affine fit


def test_a_bad_sample_does_not_stop_the_batch_and_sets_the_exit_code(syn, tmp_path):
    from histology_align.cli import main
    good = {"sample_id": "good", "xenium_dir": syn["row"]["xenium_dir"], "he_path": syn["row"]["he_path"]}
    bad = {"sample_id": "bad", "xenium_dir": str(tmp_path / "nowhere"), "he_path": syn["row"]["he_path"]}
    sheet = str(tmp_path / "s.csv")
    pd.DataFrame([bad, good]).to_csv(sheet, index=False)
    assert main(["align", sheet, "--out", str(tmp_path / "o")]) == 1
    q = pd.read_csv(tmp_path / "o" / "alignment_qc_summary.csv").set_index("sample_id")
    assert q.loc["bad", "status"] == "ERROR" and q.loc["good", "status"] != "ERROR"
    pd.DataFrame([good]).to_csv(sheet, index=False)
    assert main(["align", sheet, "--out", str(tmp_path / "o2")]) == 0


def test_explorer_convention_default_and_calibration(syn, tmp_path):
    """Default as found in 41 hand alignments from Xenium Explorer: matrix = added image px -> in situ px."""
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["he_path"])
    paths = ha.write_outputs(res, str(tmp_path), "he")
    assert np.allclose(np.loadtxt(paths["xe_matrix"], delimiter=","), res["M_mov2fix_px"])
    conv = ha.calibrate_xe_conventions(paths["xe_matrix"], paths["xe_keypoints"], fpx)
    assert conv["matrix_direction"] == "moving_to_fixed" and conv["keypoint_units"] == "px"
    bad = str(tmp_path / "bad.csv")
    np.savetxt(bad, C.T(9000, -7000) @ C.R(77) @ C.S(3.0), delimiter=",")
    with pytest.raises(ValueError):
        ha.calibrate_xe_conventions(bad, paths["xe_keypoints"], fpx)
    lm = ha.load_qupath_points(paths["qupath_points_moving"])              # the QuPath point files read back as pairs
    assert np.allclose(C.fit_similarity(lm[["moving_x", "moving_y"]].to_numpy(), lm[["fixed_x", "fixed_y"]].to_numpy()),
                       res["M_mov2fix_px"], atol=1e-6)


def test_auto_reports_a_signal_that_failed(syn):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = C.align_image_auto(fixed, fpx, syn["row"]["he_path"], candidates=("dapi", "no_such_signal"))
    assert "ERROR" in res["qc"]["signal_candidates"] and res["qc"]["status"] != "PASS"


def test_registered_rgb_is_white_outside_the_image(syn, tmp_path):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["he_path"])
    res["M_mov2fix_px"] = C.T(3000, 0) @ res["M_mov2fix_px"]               # push the image half out of the frame
    p = str(tmp_path / "r.ome.tif")
    ha.write_registered_ome_tiff(res, p, levels=2)
    a = K._read_full(p)
    assert a[:50, :50].min() == 255


def test_qupath_channel_colours():
    from histology_align.qupath import channel_table
    t = channel_table(["DAPI", "ATP1A1/CD45/E-Cadherin", "18S", "alphaSMA/Vimentin"])        # the Xenium stains
    assert [c[1:] for c in t] == [[0, 0, 255], [255, 0, 0], [255, 255, 0], [0, 255, 0]]
    t = channel_table(["DAPI", "FITC", "R-B"], channel_names={"FITC": "VIM", "R-B": "CK19"})  # an IF with filter names
    assert t == [["DAPI", 0, 0, 255], ["VIM", 0, 255, 0], ["CK19", 255, 0, 0]]
    t = channel_table(["DAPI", "FITC", "mystery"], channel_colors={"FITC": "magenta", "dapi": [1, 2, 3]})
    assert t == [["DAPI", 1, 2, 3], ["FITC", 255, 0, 255], ["mystery", 0, 255, 255]]
    with pytest.raises(ValueError):
        channel_table(["DAPI"], channel_colors={"DAPI": "puce"})


def test_sample_sheet_cells(tmp_path):
    """Channel cells read by pandas as floats, and sample ids with leading zeros (code review of 0.4.0)."""
    assert C._channel_cell(1.0) == 1 and C._channel_cell("1") == 1 and C._channel_cell("DAPI") == "DAPI"
    assert C._channel_cell(float("nan")) is None and C._channel_cell(" ") is None
    p = tmp_path / "s.CSV"
    p.write_text("sample_id,xenium_dir,if_dapi_channel\n007,x,1\n008,y,\n")
    s = C.read_sample_sheet(str(p))
    assert list(s.sample_id) == ["007", "008"]
    p.write_text("sample_id,xenium_dir\n007,x\n007,y\n")
    with pytest.raises(ValueError):
        C.read_sample_sheet(str(p))


def test_reason_texts_hold_no_separator():
    """QC reasons are joined with '; ' and split again by the 'auto' signal; a reason must not contain it."""
    import inspect
    import re
    src = inspect.getsource(C)
    for txt in re.findall(r'reasons\.append\(f?"([^"]*)"', src):
        assert "; " not in txt, txt


def test_json_is_strict(tmp_path):
    p = str(tmp_path / "x.json")
    C.write_json({"a": float("nan"), "b": np.float32(1.5), "c": [np.inf, 2], "d": np.int64(3)}, p)
    assert json.loads(open(p).read()) == {"a": None, "b": 1.5, "c": [None, 2], "d": 3}


def test_channel_colour_keys_match_words_only():
    from histology_align.qupath import channel_table
    t = channel_table(["plasma cells", "AF488", "alphaSMA/Vimentin", "Cy3"])
    assert t[0][1:] == [0, 255, 255]                          # 'sma' inside 'plasma' is not a match: first spare colour
    assert t[1][1:] == [0, 255, 0] and t[2][1:] == [0, 255, 0] and t[3][1:] == [255, 0, 0]


def test_own_channel_name_of_a_multi_file_set(tmp_path):
    names = ["DAPI", "ATP1A1/CD45/E-Cadherin", "18S", "alphaSMA/Vimentin"]
    p = tmp_path / "ch0002_18s.ome.tif"
    C._write_pyr(str(p), np.zeros((64, 64), np.uint16), 0.2125, "YX", levels=1)
    assert C._own_channel_name(None, str(p), names) == ["18S"]


def test_unknown_pixel_size_unit_is_not_read_as_um(tmp_path):
    import tifffile
    p = str(tmp_path / "u.ome.tif")
    tifffile.imwrite(p, np.zeros((32, 32), np.uint8), metadata={"axes": "YX", "PhysicalSizeX": 0.5, "PhysicalSizeXUnit": "furlong"})
    with tifffile.TiffFile(p) as tf:
        assert C._ome_pixel_size(tf) is None
    tifffile.imwrite(p, np.zeros((32, 32), np.uint8), metadata={"axes": "YX", "PhysicalSizeX": 500, "PhysicalSizeXUnit": "nm"})
    with tifffile.TiffFile(p) as tf:
        assert abs(C._ome_pixel_size(tf) - 0.5) < 1e-9


def test_auto_signal_uses_a_given_matrix(syn):
    fixed, fpx = C.find_xenium_dapi(syn["row"]["xenium_dir"])
    res = ha.align_image(fixed, fpx, syn["row"]["he_path"], signal="auto", init_matrix=syn["truth"]["he"], refine=False)
    assert res["qc"]["init"] == "matrix"
    assert C.transform_error_um(res["M_mov2fix_px"], syn["truth"]["he"], syn["tissue_shape"], fpx) < 1e-6


def test_review_log_keeps_earlier_reviews(tmp_path):
    from histology_align.qupath import write_review_log
    jobs = [{"sample_id": "S1", "images": [
        {"kind": "in_situ", "name": "in_situ | S1", "key": "", "description": ""},
        {"kind": "he", "name": "he | S1 | align PASS", "key": "he | S1 | align ", "description": "he: QC PASS; 9 keypoints"}]}]
    p = write_review_log(jobs, str(tmp_path))
    log = pd.read_csv(p, dtype=str)
    assert list(log.image) == ["he | S1"] and log.grade[0] == "PASS"
    log.loc[0, "decision"] = "accepted"
    log.to_csv(p, index=False)
    jobs[0]["images"].append({"kind": "serial_if", "name": "serial_if | S1 | align CHECK", "key": "serial_if | S1 | align ",
                              "description": "serial_if: QC CHECK (few keypoints); 3 keypoints"})
    log = pd.read_csv(write_review_log(jobs, str(tmp_path)), dtype=str)
    assert list(log.decision.fillna("")) == ["accepted", ""] and log.reasons[1] == "few keypoints"


def test_a_degenerate_feature_correction_is_not_accepted():
    """With a wrong moving pixel size, feature matching could return a near-singular matrix (crash in 0.4.1)."""
    assert C._plausible_correction(np.eye(3)) and C._plausible_correction(C.R(10) @ C.S(1.3))
    assert not C._plausible_correction(C.S(1e-12)) and not C._plausible_correction(C.S(3.5))
    assert not C._plausible_correction(np.full((3, 3), np.nan))


def test_pyramid_copy_keeps_level_0(tmp_path):
    import tifffile
    rng = np.random.default_rng(1)
    a = rng.integers(0, 255, (1300, 900, 3), dtype=np.uint8)
    src = str(tmp_path / "flat.tif")
    tifffile.imwrite(src, a, tile=(256, 256), photometric="rgb", resolution=(1e4 / 0.5, 1e4 / 0.5), resolutionunit="CENTIMETER")
    dst = K.pyramid_copy(src, str(tmp_path / "pyr.ome.tif"), pixel_size_um=0.5, levels=3, tile=256, strip_rows=512)
    img = ha.PyramidImage(dst)
    assert len(img.levels) == 3 and abs(img.pixel_size - 0.5) < 1e-9
    assert np.array_equal(img.levels[0].asarray(), a)
    img.close()
