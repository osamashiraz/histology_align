"""Public example data from 10x Genomics (CC BY 4.0): a Xenium run with the H&E (and, for one, the IF) stained on the
same section afterwards, and the alignment matrix 10x published for it (used as the reference).

  mouse_brain              Xenium Prime 5K, fresh frozen mouse brain hemisphere                      about 3 GB
                           https://www.10xgenomics.com/datasets/xenium-prime-fresh-frozen-mouse-brain
  human_pancreas           FFPE human pancreas (adenocarcinoma) with multimodal cell segmentation    about 2.6 GB
                           https://www.10xgenomics.com/datasets/ffpe-human-pancreas-with-xenium-multimodal-cell-segmentation-1-standard
  human_pancreatic_cancer  FFPE human pancreatic cancer, multi-tissue and cancer panel; H&E and IF   about 12 GB
                           https://www.10xgenomics.com/datasets/pancreatic-cancer-with-xenium-human-multi-tissue-and-cancer-panel-1-standard
  human_breast_cancer      FFPE human breast cancer, replicate 1 (Janesick et al. 2023); H&E and IF  about 4 GB
                           of the same section, and the H&E of a SERIAL section (Visium CytAssist)
                           https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast
  human_colon_cancer_p2    FFPE human colorectal cancer P2; the H&E of an ADJACENT section          about 15 GB
                           (Visium HD), no reference alignment; files under
                           https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_P2/

Written into <out>/ (default examples/data/<dataset>/):
  xenium/                        the morphology image(s) and experiment.xenium
  he_image.ome.tif, he_imagealignment.csv      (and if_image.ome.tif, if_imagealignment.csv where they exist)
  serial_he_image.<ext>          the H&E of a neighbouring section, where it exists
The morphology images are taken out of the Xenium Explorer archive by HTTP range requests, so the transcripts are
not downloaded.

Run:  python examples/data/download_public.py <dataset> [out_dir]
"""
import io
import os
import shutil
import sys
import urllib.request
import zipfile

ROOT = "https://cf.10xgenomics.com/samples/xenium/"
SPATIAL = "https://cf.10xgenomics.com/samples/spatial-exp/"
# name: (prefix under ROOT, same-section images, name of the Xenium archive, {file written: URL} of other files)
DATASETS = {
    "mouse_brain": ("3.0.0/Xenium_Prime_Mouse_Brain_Coronal_FF/Xenium_Prime_Mouse_Brain_Coronal_FF_", ("he",), "xe_outs.zip", {}),
    "human_pancreas": ("2.0.0/Xenium_V1_human_Pancreas_FFPE/Xenium_V1_human_Pancreas_FFPE_", ("he",), "xe_outs.zip", {}),
    "human_pancreatic_cancer": ("1.6.0/Xenium_V1_hPancreas_Cancer_Add_on_FFPE/Xenium_V1_hPancreas_Cancer_Add_on_FFPE_", ("he", "if"),
                                "xe_outs.zip", {}),
    "human_breast_cancer": ("1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/Xenium_FFPE_Human_Breast_Cancer_Rep1_", ("he", "if"), "outs.zip",
                            {"serial_he_image.tif": SPATIAL + "2.0.0/CytAssist_FFPE_Human_Breast_Cancer/CytAssist_FFPE_Human_Breast_Cancer_tissue_image.tif",
                             "serial_he_spatial.tar.gz": SPATIAL + "2.0.0/CytAssist_FFPE_Human_Breast_Cancer/CytAssist_FFPE_Human_Breast_Cancer_spatial.tar.gz"}),
    "human_colon_cancer_p2": ("2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_", (),
                              "outs.zip",
                              {"serial_he_image.btf": SPATIAL + "3.0.0/Visium_HD_Human_Colon_Cancer_P2/Visium_HD_Human_Colon_Cancer_P2_tissue_image.btf"}),
}
if len(sys.argv) < 2 or sys.argv[1] not in DATASETS:
    sys.exit("usage: download_public.py {" + " | ".join(DATASETS) + "} [out_dir]")
B, kinds, ARCHIVE, EXTRA = ROOT + DATASETS[sys.argv[1]][0], *DATASETS[sys.argv[1]][1:]
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), sys.argv[1])
UA = {"User-Agent": "curl"}


class HTTPFile(io.RawIOBase):
    """A remote file that zipfile can seek in (one range request per read)."""

    def __init__(self, url):
        self.url, self.pos = url, 0
        self.size = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD", headers=UA)).headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else (self.pos + offset if whence == 1 else self.size + offset)
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        rng = {"Range": f"bytes={self.pos}-{self.pos + n - 1}", **UA}
        d = urllib.request.urlopen(urllib.request.Request(self.url, headers=rng)).read()
        b[:len(d)] = d
        self.pos += len(d)
        return len(d)


def fetch(url, dst):
    if not os.path.exists(dst):
        print("downloading", os.path.basename(dst), flush=True)
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA)) as r, open(dst + ".part", "wb") as f:
            shutil.copyfileobj(r, f, 8 << 20)
        os.replace(dst + ".part", dst)


os.makedirs(os.path.join(out, "xenium"), exist_ok=True)
for name in [f"{k}_{n}" for k in kinds for n in ("imagealignment.csv", "image.ome.tif")]:
    fetch(B + name, os.path.join(out, name))
for name, url in EXTRA.items():
    fetch(url, os.path.join(out, name))
z = zipfile.ZipFile(io.BufferedReader(HTTPFile(B + ARCHIVE), buffer_size=8 << 20))
names = [i.filename for i in z.infolist()]
has_focus = any("morphology_focus" in n for n in names)
for i in z.infolist():
    rel = i.filename.split("outs/", 1)[-1]             # some archives hold everything under outs/
    keep = rel == "experiment.xenium" or (rel.startswith("morphology") and
                                          not (has_focus and rel in ("morphology.ome.tif", "morphology_mip.ome.tif")))
    if i.is_dir() or not keep:
        continue
    dst = os.path.join(out, "xenium", rel)
    if os.path.exists(dst) and os.path.getsize(dst) == i.file_size:
        continue
    print(f"extracting {i.filename} ({i.file_size / 1e6:.0f} MB)", flush=True)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with z.open(i) as src, open(dst + ".part", "wb") as f:
        shutil.copyfileobj(src, f, 8 << 20)
    os.replace(dst + ".part", dst)
print("done:", out)
