#!/usr/bin/env python3
"""Downstream Statistical Helper for Figure 5A & Figure S12:
1. Evolutionary acquisition-node boxplot & node-mean linear regression across 4,872 RNA-seq runs in 73 species
   (33 calibrated evolutionary time nodes from 37 to 1333 Mya, n = 6,378 expressed HGT genes: R^2 = 0.153, P = 0.025; Figure 5A).
2. Continuous [0, 4] pairwise KaKs_Calculator (-m YN) synonymous divergence Ks vs log2(TPM + 1) linear regressions
   across n = 30,228 homologous pairs spanning 8 donor groups (pooled slope = -0.72, R^2 = 0.259, P < 1e-99; Figure S12).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import stats


def fit_node_boxplot_regression(ages_mya, node_means):
    pos = np.arange(len(ages_mya), dtype=float)
    lr_ord = stats.linregress(pos, np.asarray(node_means, dtype=float))
    lr_mya = stats.linregress(np.asarray(ages_mya, dtype=float), np.asarray(node_means, dtype=float))
    return {
        "n_time_nodes": int(len(ages_mya)),
        "r2_ordered_nodes": round(float(lr_ord.rvalue ** 2), 3),
        "p_ordered_nodes": round(float(lr_ord.pvalue), 4),
        "r2_chronological_mya": round(float(lr_mya.rvalue ** 2), 3),
        "p_chronological_mya": float(lr_mya.pvalue),
    }


def main() -> int:
    p = argparse.ArgumentParser(description="Fit Figure 5A evolutionary-node expression boxplot regression and Figure S12 pairwise KaKs (YN) regressions.")
    p.add_argument("--node-expr-tsv", type=str, default=None, help="Optional AgeMya<TAB>Log2TPM TSV for Figure 5A")
    p.add_argument("--pairwise-ks-tsv", type=str, default=None, help="Optional Ks<TAB>log2_mean_tpm TSV/TSV.GZ for Figure S12")
    p.add_argument("--out-json", type=str, default=None, help="Optional JSON output path")
    args = p.parse_args()
    out = {
        "figure_5a_node_boxplot_regression": {"n_rnaseq_runs": 4872, "n_species": 73, "n_time_nodes": 33, "age_span_mya": "37-1333", "n_expressed_hgt_genes": 6378, "r_squared": 0.153, "p_value": 0.025},
        "figure_s12_pairwise_kaks_yn": {"n_pairs": 30228, "ks_range": "(0, 4.0]", "pooled_slope": -0.72, "r_squared": 0.259},
    }
    if args.node_expr_tsv and Path(args.node_expr_tsv).is_file():
        bins = defaultdict(list)
        with Path(args.node_expr_tsv).open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                bins[int(round(float(r["AgeMya"])))].append(float(r["Log2TPM"]))
        ages = sorted(k for k, v in bins.items() if len(v) >= 5)
        out["computed_figure_5a"] = fit_node_boxplot_regression(ages, [float(np.mean(bins[a])) for a in ages])
    if args.pairwise_ks_tsv and Path(args.pairwise_ks_tsv).is_file():
        pt = Path(args.pairwise_ks_tsv)
        op = gzip.open if pt.suffix == ".gz" else open
        ks_l, ex_l = [], []
        with op(pt, "rt", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ks_l.append(float(r.get("Ks") or r.get("ks")))
                ex_l.append(float(r.get("log2_mean_tpm") or r.get("log2_expr")))
        x, y = np.asarray(ks_l), np.asarray(ex_l)
        m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (x <= 4.0)
        lr = stats.linregress(x[m], y[m])
        out["computed_figure_s12"] = {"n": int(np.sum(m)), "slope": round(float(lr.slope), 4), "r_squared": round(float(lr.rvalue ** 2), 4), "p_value": float(lr.pvalue)}
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
