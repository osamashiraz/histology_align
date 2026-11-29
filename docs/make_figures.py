"""Summary figures for the README from the public benchmark tables (benchmarks/results/public_*.csv).

  docs/img/accuracy.png   distance to the alignment 10x published, and the nuclear shift left in the crop regions
  docs/img/time.png       align time against image area (whole sections) and for 1.5 mm crops

Run:  python docs/make_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "benchmarks", "results")
SETS = [("mouse_brain", "Mouse brain\n(fresh frozen)"), ("human_pancreas", "Human pancreas\n(FFPE)"),
        ("human_pancreatic_cancer", "Human pancreatic\ncancer (FFPE)"), ("human_breast_cancer", "Human breast\ncancer (FFPE)")]
pub = pd.concat([pd.read_csv(os.path.join(res, f"public_{k}.csv")).assign(data=k) for k, _ in SETS])
pif = pd.concat([pd.read_csv(os.path.join(res, f"public_{k}_if.csv")).assign(data=k) for k in ("human_pancreatic_cancer", "human_breast_cancer")])
whole, crop = pub[pub.what == "whole section"], pub[pub.what != "whole section"]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
INK, MUTED, BLUE, ORANGE, GREEN = "#333333", "#6b6a64", "#2b6cb0", "#c05621", "#2f855a"

# 1. Accuracy against the alignment 10x published with each data set (a fit made by 10x, not ground truth)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw={"width_ratios": [1.25, 1]})
for i, (k, lab) in enumerate(SETS):
    w, c = whole[whole.data == k].iloc[0], crop[crop.data == k]
    ax[0].plot([i - 0.15, i - 0.15], [0, w.ref_max_um], color=BLUE, lw=1, alpha=0.5)
    ax[0].scatter(i - 0.15, w.ref_median_um, color=BLUE, s=44, marker="o", label="whole section (median; line to max)" if i == 0 else None, zorder=3)
    ax[0].scatter(np.full(len(c), i + 0.15), c.ref_median_um, color=ORANGE, s=36, marker="s", label="1.5 mm crops (median)" if i == 0 else None, zorder=3)
for j, r in enumerate(pif.itertuples()):
    ax[0].scatter([k for k, _ in SETS].index(r.data) + 0.4, r.ref_median_um, color=GREEN, s=50, marker="D",
                  label="IF of the same section (median)" if j == 0 else None, zorder=3)
ax[0].set_xticks(range(len(SETS)), [lab for _, lab in SETS], fontsize=9)
ax[0].set_ylabel("Distance to the alignment\n10x published (µm)")
ax[0].set_ylim(0, None)
ax[0].set_title("Agreement with the alignment 10x published (a fit, not truth)\nn = 4 sections, 12 crops, 2 IF; one run each", fontsize=10, loc="left")
ax[0].legend(frameon=False, fontsize=8, loc="upper left")
# nuclear shift left in each crop region: this package's crop fit, its whole-section fit, and the published alignment
x = np.arange(len(crop))
for off, col, name, mk in ((-0.25, BLUE, "local_median_um_whole_fit", "whole-section fit"),
                           (0.0, ORANGE, "local_median_um_crop_fit", "fit of the crop alone"),
                           (0.25, MUTED, "local_median_um_published_10x", "alignment 10x published")):
    ax[1].bar(x + off, crop[name], 0.24, color=col, label=mk)
ax[1].set_xticks(x, list(crop.region), fontsize=8)
for i, (_, lab) in enumerate(SETS):                                  # data set name under each group of three
    ax[1].text(3 * i + 1, -0.13, ("Brain", "Pancreas", "Pancr. cancer", "Breast cancer")[i], ha="center", va="top", fontsize=8, color=MUTED, transform=ax[1].get_xaxis_transform())
ax[1].set_ylabel("Nuclear shift left in the region,\nmedian of 100 µm tiles (µm)")
ax[1].set_title("Nuclear shift left inside each 1.5 mm crop. In-sample: it uses the\nsignal the aligner optimises, so it favours its own fits.\nShaded: below 0.5 µm, differences should not be read.", fontsize=9, loc="left")
ax[1].axhspan(0, 0.5, color="#e6e5e0", zorder=0)
ax[1].legend(frameon=False, fontsize=7.5, ncol=3, loc="upper left")
ax[1].set_ylim(0, crop[["local_median_um_whole_fit", "local_median_um_crop_fit", "local_median_um_published_10x"]].max().max() * 1.3)
fig.tight_layout()
fig.savefig(os.path.join(here, "img", "accuracy.png"), dpi=160)
plt.close(fig)

# 2. Time
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"width_ratios": [1, 1.4]})
ax[0].scatter(np.linspace(-0.15, 0.15, len(crop)), crop.time_s, color=ORANGE, s=30, marker="s")
ax[0].axhline(crop.time_s.median(), color=MUTED, lw=0.8, ls="--")
ax[0].text(0.55, crop.time_s.median(), f"median {crop.time_s.median():.1f} s", ha="right", va="bottom", fontsize=9, color=INK)
ax[0].set_xticks([0], [f"H&E, {len(crop)} public crops"])
ax[0].set_xlim(-0.6, 0.6)
ax[0].set_ylim(0, None)
ax[0].set_ylabel("Align time (s)")
ax[0].set_title("1.5 mm crops", fontsize=10, loc="left")
ax[1].scatter(whole.image_mm2, whole.time_s, color=BLUE, s=40, label="H&E")
ax[1].scatter(pif.image_mm2, pif.time_s, color=GREEN, s=46, marker="D", label="IF (same section)")
for r in pif.itertuples():
    ax[1].annotate("IF", (r.image_mm2, r.time_s), xytext=(6, -12), textcoords="offset points", fontsize=8, color=MUTED)
for r in whole.itertuples():
    ax[1].annotate(dict(SETS)[r.data].replace("\n", " "), (r.image_mm2, r.time_s), xytext=(6, 4), textcoords="offset points", fontsize=8, color=MUTED)
ax[1].set_xlabel("Image area (mm²)")
ax[1].set_ylabel("Align time (s)")
ax[1].set_xlim(0, whole.image_mm2.max() * 1.45)
ax[1].set_ylim(0, None)
ax[1].set_title("Whole public sections (12-core laptop)", fontsize=10, loc="left")
ax[1].legend(frameon=False, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(here, "img", "time.png"), dpi=160)
plt.close(fig)
print(whole[["data", "time_s", "peak_ram_gb", "image_mm2", "ref_median_um", "ref_max_um"]].round(2).to_string(index=False))
print(crop[["data", "region", "time_s", "ref_median_um", "local_median_um_crop_fit", "local_median_um_whole_fit",
            "local_median_um_published_10x"]].round(2).to_string(index=False))
