"""Paired differential expression analysis of GEO dataset GSE15852.

Breast tumour vs paired normal tissue (43 patients, 86 samples, Affymetrix
U133A microarray). Steps: load, quality checks, log2 transform, sample
labels, paired test, Benjamini-Hochberg FDR, filtering, volcano plot.

Run:  python analysis.py
"""
import gzip
import os
import re
import urllib.request
from math import erfc, sqrt

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GEO_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15852/"
           "matrix/GSE15852_series_matrix.txt.gz")
DATA_FILE = "GSE15852_series_matrix.txt.gz"
OUT_DIR = "results"
FDR_CUTOFF = 0.05
LOG2FC_CUTOFF = 1.0  # 2-fold change


def get_data_file():
    """Use the local file if present, otherwise download it once."""
    if not os.path.exists(DATA_FILE):
        print("Downloading", DATA_FILE, "...")
        urllib.request.urlretrieve(GEO_URL, DATA_FILE)
    return DATA_FILE


def load_expression(path):
    """Read the numeric table (probes x samples); '!' lines are metadata."""
    return pd.read_csv(path, sep="\t", comment="!", index_col=0)


def quality_checks(df):
    print("Shape (probes, samples):", df.shape)
    print("Missing values:", int(df.isna().sum().sum()))
    print("Lowest value:", df.min().min())
    print("Highest value:", df.max().max())


def read_labels(path, columns):
    """Build a table of sample, group (Tumor/Normal) and patient."""
    with gzip.open(path, "rt") as f:
        lines = f.read().splitlines()
    title_line = [l for l in lines if l.startswith("!Sample_title")][0]
    names = re.findall(r'"([^"]*)"', title_line)
    if len(names) != len(columns):
        raise ValueError("Labels and columns do not line up: "
                         f"{len(names)} names vs {len(columns)} columns")
    group = ["Tumor" if n.startswith("Cancer") else "Normal" for n in names]
    patient = [n.split()[1][:-1] for n in names]  # drop trailing N or T
    return pd.DataFrame({"sample": list(columns), "group": group,
                         "patient": patient})


def paired_test(df_log, meta):
    """Paired t statistic per probe (normal approximation for p-values)."""
    pairs = meta.pivot(index="patient", columns="group", values="sample")
    tumor = df_log[pairs["Tumor"]].values
    normal = df_log[pairs["Normal"]].values
    diff = tumor - normal
    n = diff.shape[1]
    log2fc = diff.mean(axis=1)
    sd = diff.std(axis=1, ddof=1)
    sd[sd == 0] = np.nan
    t = log2fc / (sd / np.sqrt(n))
    p = np.array([erfc(abs(x) / sqrt(2)) if not np.isnan(x) else 1.0
                  for x in t])
    return log2fc, p


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values."""
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adj = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1)
    fdr = np.empty_like(adj)
    fdr[order] = adj
    return fdr


def volcano(res, sig, outfile):
    neglog = -np.log10(res["FDR"].clip(lower=1e-300))
    colors = np.where(res.index.isin(sig.index), "crimson", "lightgrey")
    plt.figure()
    plt.scatter(res["log2FC"], neglog, c=colors, s=4)
    plt.axvline(-LOG2FC_CUTOFF, ls="--", c="k")
    plt.axvline(LOG2FC_CUTOFF, ls="--", c="k")
    plt.xlabel("log2 fold change (tumour vs normal)")
    plt.ylabel("-log10 FDR")
    plt.title("GSE15852: tumour vs paired normal")
    plt.savefig(outfile, dpi=150)
    plt.close()


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    path = get_data_file()
    df = load_expression(path)
    quality_checks(df)

    df_log = np.log2(df)
    meta = read_labels(path, df.columns)
    print(meta["group"].value_counts())

    log2fc, p = paired_test(df_log, meta)
    fdr = bh_fdr(p)
    res = pd.DataFrame({"log2FC": log2fc, "p_value": p, "FDR": fdr},
                       index=df_log.index)
    sig = res[(res["FDR"] < FDR_CUTOFF) &
              (res["log2FC"].abs() > LOG2FC_CUTOFF)]
    print("Significant probes:", len(sig))
    print("Higher in tumour:", int((sig["log2FC"] > 0).sum()),
          "| Lower in tumour:", int((sig["log2FC"] < 0).sum()))

    res.sort_values("FDR").to_csv(os.path.join(OUT_DIR, "results_GSE15852.csv"))
    volcano(res, sig, os.path.join(OUT_DIR, "volcano.png"))
    print("Saved results to", OUT_DIR)


if __name__ == "__main__":
    main()
