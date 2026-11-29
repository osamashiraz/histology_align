"""Command line: `histology-align align samples.csv --out out/`, `histology-align demo out/`,\n`histology-align qupath out/`."""
import argparse

from . import core as C


def main(argv=None):
    ap = argparse.ArgumentParser(prog="histology-align", description="Align H&E / IF images to the Xenium DAPI image")
    ap.add_argument("--version", action="version", version=f"histology_align {C.__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("align", help="align every image listed in a sample sheet")
    a.add_argument("sample_sheet", help="CSV / Excel: sample_id, xenium_dir, he_path, if_path, serial_if_path, ...")
    a.add_argument("--out", default="alignment_out")
    a.add_argument("--n-jobs", type=int, default=1)
    a.add_argument("--conventions", default=None, help="JSON from calibrate_xe_conventions()")
    a.add_argument("--write-registered", action="store_true",
                   help="also write each image resampled into the Xenium pixel grid (pyramidal OME-TIFF)")
    q = sub.add_parser("qupath", help="one QuPath project per sample, to look at each alignment and its images")
    q.add_argument("out", help="the --out folder of `align` (run with --write-registered)")
    q.add_argument("--projects", default=None, help="where the projects go (default <out>/qupath_projects)")
    q.add_argument("--qupath", default=None, help="the QuPath program (default: $QUPATH, the PATH, usual install places)")
    q.add_argument("--channels", default=None,
                   help='JSON file: {"colors": {"FITC": "green", "18S": [255, 255, 0]}, "names": {"FITC": "VIM", "R-B": "CK19"}}; '
                        "keys are text found in a channel name. Defaults: nuclei blue, membrane red, 18S yellow, interior protein green")
    d = sub.add_parser("demo", help="write a small synthetic data set and align it")
    d.add_argument("out")
    d.add_argument("--size-px", type=int, default=6000)
    args = ap.parse_args(argv)
    if args.cmd == "qupath":
        from .qupath import make_qupath_projects
        import json
        ch = C.read_json(args.channels) if args.channels else {}
        for p in make_qupath_projects(args.out, args.projects, args.qupath, ch.get("colors"), ch.get("names")):
            print("project:", p)
        return 0
    if args.cmd == "demo":
        syn = C.make_synthetic_set(args.out, size_px=args.size_px)
        s = C.run_batch(syn["sheet"], args.out + "/alignment_out")
    else:
        s = C.run_batch(args.sample_sheet, args.out, args.n_jobs, args.conventions, args.write_registered)
    cols = [c for c in ["sample_id", "image", "status", "reasons", "keypoint_rmse_um", "ncc_final", "runtime_s"] if c in s]
    print(s[cols].to_string(index=False))
    # exit code for scripts: 1 if any image ended in ERROR, else 0 (CHECK / FAIL grades are results, not errors)
    return 1 if (len(s) == 0 or ("status" in s and (s["status"] == "ERROR").any())) else 0


if __name__ == "__main__":
    raise SystemExit(main())
