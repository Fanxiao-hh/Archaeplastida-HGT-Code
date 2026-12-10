"""Universal, zero-hardcoding HGT sequence domestication, splits-network, and genomic structure/TE/expression skills.

Implements three flagship cross-genome analytical entry points compatible across all domains of life
(Archaeplastida, Metazoa, Fungi, Bacteria, Archaea, Protists):
  1. run_skill_splittree         -> Figure S10A (3-panel CORE vs HGT-Pr vs HGT-Eu Equal-Angle SplitsTree networks,
                                    Phylogenetic Diversity & Average Jaccard Distance, offline interactive HTML & TSVs).
  2. run_skill_codonadaptation   -> Figure S10B (6x2 temporal codon/sequence adaptation + evolutionary timeline bar)
                                    + Figure R3 (Reviewer-3 4-group Host CORE vs Ancient HGT vs Recent HGT vs Donor
                                    MSMH_OUT amelioration gradient across 6 compositional/structural axes) + HTML & TSVs.
  3. run_skill_structure_te_expr -> Figure S11 (Species-paired GC ratio & structural length comparisons with half-boxplots
                                    and paired Wilcoxon tests) + Track A iTOL DATASET_MULTIBAR bundle + full universal
                                    renderers for optional expression/Ks/TE/virus tables (Fig 5A, Fig S10C-D, Fig S12-S15).
"""

from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: skills_domestication.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/skills_domestication', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import csv
import glob
import json
import math
import os
import random
import re
import statistics
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Polygon, Rectangle
from scipy import stats as scipy_stats
from scipy.optimize import nnls

from .io_adapter import NA_TOKENS, derive_shortname
from .itol_exporter import ITOLBundleBuilder
from .phylo_canvas import RectTreeCanvas
from .style import (
    KINGDOM_COLORS,
    apply_pub_style,
    assign_clade_colors,
    clean_species_display,
    save_pub_figure,
)

DEFAULT_ECHARTS_JS = (
    "data/local_inputs"
    "panplant_hgt_pipeline-bug-step12-hog-deepseek-case/work/v6/vendor/js/echarts.min.en.js"
)
DEFAULT_JSPDF_JS = (
    "data/local_inputs"
    "panplant_hgt_pipeline-bug-step12-hog-deepseek-case/work/v6/vendor/js/jspdf.umd.min.js"
)

CODON_INDICES = ["L_aa", "L_sym", "GC3s", "CAI", "Fop", "Nc"]
CODON_LABELS = {
    "L_aa": "L_aa (Protein Length)",
    "L_sym": "L_sym (Synonymous Codons)",
    "GC3s": "GC3s (3rd-Pos Synonymous GC)",
    "CAI": "CAI (Codon Adaptation Index)",
    "Fop": "Fop (Frequency of Optimal Codons)",
    "Nc": "Nc (Effective Number of Codons)",
}
LEGACY_CODON_COL = {"L_aa": 13, "L_sym": 12, "GC3s": 10, "CAI": 6, "Fop": 8, "Nc": 9}


# ===========================================================================
# Shared Utilities: Parsing, Taxonomy Age Backfill & Root Family Normalization
# ===========================================================================

def _to_float(val) -> Optional[float]:
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return float(val) if math.isfinite(float(val)) else None
    s = str(val).strip()
    if not s or s in NA_TOKENS or s.lower() == "nan":
        return None
    try:
        f = float(s)
        return f if math.isfinite(f) else None
    except ValueError:
        return None


def _fmt_p(p: Optional[float]) -> str:
    if p is None or not math.isfinite(p):
        return "NA"
    if p == 0.0 or p < 1e-99:
        return "< 1e-99"
    if p < 1e-3:
        return f"{p:.2e}"
    return f"{p:.4f}"


def _fmt_p_clause(p: Optional[float], symbol: str = "P", compact: bool = False) -> str:
    s = _fmt_p(p)
    if s.startswith("<"):
        return f"{symbol} {s}"
    return f"{symbol}={s}" if compact else f"{symbol} = {s}"


def _p_stars(p: Optional[float]) -> str:
    if p is None or not math.isfinite(p):
        return "ns"
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _root_family_id(fam: str) -> str:
    """Normalize hierarchical OMA sub-HOGs (e.g. 'HOG:E0801468.5vc' -> 'HOG:E0801468') so orthologs
    across divergent phyla coalesce cleanly without losing non-HOG orthogroup identifiers (e.g. 'OG.123').
    """
    if not fam:
        return ""
    fam = fam.strip()
    if fam.startswith("HOG:"):
        return fam.split(".")[0]
    return fam


def _donor_domain_group(tax, rec: dict) -> str:
    """Classify donor lineage into 'Pr' (Bacteria/Archaea) or 'Eu' (Eukaryota) dynamically via TaxonContext."""
    kt = tax.classify_high_taxon(rec.get("donor_node", ""), rec.get("msmh_out", ""))
    if kt in ("Bacteria", "Archaea"):
        return "Pr"
    if kt not in ("Viruses", "Unknown", ""):
        return "Eu"
    dn = rec.get("donor_node") or ""
    if "Bacteria" in dn or "Archaea" in dn:
        return "Pr"
    if "Eukaryota" in dn:
        return "Eu"
    return ""


def _build_node_age_resolver(ds, tax):
    """Build calibrated focal species tree and return (tree, resolve_rtime_fn, node_name_to_age)."""
    tree = tax.build_species_tree(ds.species_taxid)
    name_to_age: Dict[str, float] = {}
    if tree is not None:
        for n in tree.traverse():
            age = getattr(n, "age_mya", None)
            if age is None:
                continue
            age_f = float(age)
            sn = getattr(n, "sci_name", "")
            tx = getattr(n, "taxid", "")
            if sn:
                name_to_age.setdefault(sn, age_f)
                name_to_age.setdefault(sn.replace(" ", "_"), age_f)
                name_to_age.setdefault(sn.lower(), age_f)
                name_to_age.setdefault(sn.replace(" ", "_").lower(), age_f)
            if tx:
                name_to_age.setdefault(f"taxid_{tx}", age_f)
                name_to_age.setdefault(str(tx), age_f)
            if n.name:
                raw_nm = n.name.split("|")[-1]
                name_to_age.setdefault(raw_nm, age_f)
                name_to_age.setdefault(raw_nm.lower(), age_f)

    def resolve_rtime(rec: dict) -> Optional[float]:
        rt = _to_float(rec.get("rn_time"))
        if rt is not None and rt >= 0:
            return rt
        th = _to_float(rec.get("time_hgt"))
        if th is not None and th >= 0:
            return th
        rnode = (rec.get("receptor_node") or "").strip()
        if rnode:
            for seg in reversed(rnode.replace("--", ".").split(".")):
                seg_c = seg.strip()
                if not seg_c or seg_c in NA_TOKENS:
                    continue
                if seg_c in name_to_age:
                    return name_to_age[seg_c]
                if seg_c.lower() in name_to_age:
                    return name_to_age[seg_c.lower()]
                if seg_c.startswith("taxid_"):
                    tx = seg_c[6:]
                    if tx in tax.time_of:
                        return float(tax.time_of[tx])
                tx_cand = tax.name_to_taxid.get(seg_c) or tax.name_to_taxid.get(seg_c.replace("_", " "))
                if tx_cand:
                    if tx_cand in name_to_age:
                        return name_to_age[tx_cand]
                    if tx_cand in tax.time_of:
                        return float(tax.time_of[tx_cand])
                # Walk ancestors in species tree if tip genus/species was named
                    for anc_tx in tax.lineage(tx_cand):
                        if anc_tx in name_to_age:
                            return name_to_age[anc_tx]
                        if anc_tx in tax.time_of:
                            return float(tax.time_of[anc_tx])
        # Fallback for inclusive mode: infer receptor LCA age from focal taxids in mmsh_in + query taxid
        mm_in = rec.get("mmsh_in") or ""
        if mm_in:
            in_txs = [t.split("@@")[-1].strip() for t in mm_in.split(",") if "@@" in t]
            if rec.get("taxid"):
                in_txs.append(str(rec["taxid"]).strip())
            valid_in = [tx for tx in in_txs if tx in tax.parent_of]
            if valid_in:
                lca_tx = tax.lca(valid_in)
                if lca_tx in name_to_age:
                    return name_to_age[lca_tx]
                if lca_tx in tax.time_of:
                    return float(tax.time_of[lca_tx])
                for anc_tx in tax.lineage(lca_tx):
                    if anc_tx in name_to_age:
                        return name_to_age[anc_tx]
        # Fallback for species-specific terminal branch transfer when receptor_node names the focal species
        sp = rec.get("species", "")
        if sp and rnode and sp.split("--")[-1].lower() in rnode.lower():
            return 0.0
        return None

    return tree, resolve_rtime, name_to_age


def _canonical_receptor_records_by_species(ds, tax=None, receptor_mode: str = "strict") -> Dict[str, Dict[str, dict]]:
    """Deduplicate multi-NodeLevel HGT rows per (species, shortname), selecting the canonical receptor record."""
    infer_unres = (receptor_mode == "inclusive")
    focal_clade_txs: Set[str] = set()
    focal_clade_names: Set[str] = set()
    if tax is not None:
        for tx in ds.species_taxid.values():
            anc = tax.find_rank(tx, ("phylum", "class", "kingdom"))
            if anc:
                focal_clade_txs.add(anc)
                nm = tax.sci_name(anc)
                if nm:
                    focal_clade_names.add(nm)
    out: Dict[str, Dict[str, dict]] = defaultdict(dict)
    for sp in ds.species_list:
        grouped = defaultdict(list)
        for r in ds.records_by_species.get(sp, []):
            role = r.get("role", "unresolved")
            if role == "asReceptor":
                grouped[r["shortname"]].append(r)
            elif infer_unres and role == "unresolved" and r.get("msmh_out") and r.get("shortname"):
                # Only promote unresolved candidates when MSMH_OUT is genuinely outside the focal phyla/clades
                if tax is not None and focal_clade_txs:
                    mout_first = r["msmh_out"].split(",")[0].strip()
                    mtx = mout_first.split("@@")[-1].strip() if "@@" in mout_first else ""
                    if mtx and mtx in tax.parent_of and (set(tax.lineage(mtx)) & focal_clade_txs):
                        continue
                    if not mtx and any(nm in mout_first for nm in focal_clade_names):
                        continue
                grouped[r["shortname"]].append(r)
        for sn, rows in grouped.items():
            rows_sorted = sorted(
                rows,
                key=lambda x: (
                    0 if x.get("role") == "asReceptor" else 1,
                    0 if x.get("rn_time") is not None else 1,
                    0 if x.get("receptor_node") else 1,
                    int(x["node_level"]) if str(x.get("node_level", "")).isdigit() else 9999,
                ),
            )
            out[sp][sn] = rows_sorted[0]
    return out


def _inline_js_tag(js_path: Optional[str], fallback_comment: str = "") -> str:
    if js_path and os.path.isfile(js_path):
        with open(js_path, encoding="utf-8", errors="replace") as fh:
            return "<script>\n" + fh.read() + "\n</script>"
    return f"<!-- {fallback_comment}: {js_path} not found locally -->"


# ===========================================================================
# Multi-Source Gene Feature Loader (arch124_gene_features / compare / gene_type)
# ===========================================================================

def load_gene_features(ds, feature_table: Optional[str] = None) -> dict:
    """Unified multi-source loader for gene codon, compositional, and structural features.

    Priority cascade:
      1) Explicit `feature_table` or `<ds.source_dir>/arch124_gene_features.tsv`
      2) Per-species `<sp>_dir/compare/gene_features.tsv` (+ `mmsh_features.tsv` / `MMSH_codon_features.tsv`)
         or `<ds.source_dir>/compare/gene_features.tsv`
      3) Legacy `<ds.source_dir>/<sp>.gene_type.txt` (16-col CodonW output)
      4) Supplemental `<ds.source_dir>/hog.tsv` + `Query_sequences_id.txt` for external donor subfamily L_aa.

    Returns dict with:
      - 'by_sp_gene': {(sp, shortname): feat_dict}
      - 'by_bare_acc': {bare_accession: (sp, feat_dict)}
      - 'donor_rows': [feat_dict, ...]  (explicit donor_homolog / mmsh rows if present)
      - 'donor_hog_medlen': {shortname: float}  (external donor subfamily median L_aa from hog.tsv)
      - 'available_cols': set of numeric feature keys observed
      - 'source_path': str describing loaded source(s)
    """
    by_sp_gene: Dict[Tuple[str, str], dict] = {}
    by_bare_acc: Dict[str, Tuple[str, dict]] = {}
    donor_rows: List[dict] = []
    donor_by_key: Dict[Tuple[str, str, str], dict] = {}
    available_cols: Set[str] = set()
    sources_used: List[str] = []

    allowed_sp = set(ds.species_list)
    code_to_sp = {}
    for sp in ds.species_list:
        m = re.match(r"^(A\d{3}|[A-Z]\d{2,4})_", sp)
        if m:
            code_to_sp[m.group(1)] = sp

    def _register_row(sp: str, sn: str, gtype: str, row_dict: dict):
        bare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sn)
        if gtype in ("donor_homolog", "mmsh", "donor"):
            mm_nm = str(row_dict.get("mmsh_name") or bare)
            dkey = (sp, bare, mm_nm)
            dcopy = donor_by_key.get(dkey)
            if dcopy is None:
                dcopy = {}
                donor_by_key[dkey] = dcopy
                donor_rows.append(dcopy)
            for k, v in row_dict.items():
                if v not in (None, ""):
                    dcopy[k] = v
            dcopy["species"] = sp
            dcopy["shortname"] = bare
            dcopy["gene_type"] = "donor_homolog"
            for k, v in dcopy.items():
                if isinstance(v, float):
                    available_cols.add(k)
            return
        if sp not in allowed_sp:
            return
        existing = by_sp_gene.get((sp, bare))
        if existing is not None:
            for k, v in row_dict.items():
                if v not in (None, ""):
                    existing[k] = v
            row_dict = existing
        row_dict["species"] = sp
        row_dict["shortname"] = bare
        if existing is None or gtype in ("core", "hgt"):
            row_dict["gene_type"] = gtype
        by_sp_gene[(sp, bare)] = row_dict
        by_bare_acc[bare] = (sp, row_dict)
        by_bare_acc[sn] = (sp, row_dict)
        for k, v in row_dict.items():
            if isinstance(v, float):
                available_cols.add(k)

    # 1) Primary unified table: feature_table or <source_dir>/arch124_gene_features.tsv
    cand_primary = []
    if feature_table and os.path.isfile(feature_table):
        cand_primary.append(feature_table)
    auto_arch = os.path.join(ds.source_dir, "arch124_gene_features.tsv")
    if os.path.isfile(auto_arch) and auto_arch not in cand_primary:
        cand_primary.append(auto_arch)
    auto_cmp = os.path.join(ds.source_dir, "compare", "gene_features.tsv")
    if os.path.isfile(auto_cmp) and auto_cmp not in cand_primary:
        cand_primary.append(auto_cmp)

    NUMERIC_STD_MAP = {
        "l_aa": "L_aa", "prot_len": "L_aa", "protein_length": "L_aa",
        "l_sym": "L_sym",
        "gc": "GC", "cds_gc": "CDS_GC",
        "gc3s": "GC3s",
        "cai": "CAI",
        "fop": "Fop",
        "nc": "Nc",
        "garp_frac": "GARP_frac",
        "fymink_frac": "FYMINK_frac",
        "gravy": "GRAVY",
        "aromo": "Aromo",
        "aa_dist_to_core": "aa_dist_to_core", "rscu_dist": "rscu_dist",
        "exon_gc": "EXON_GC",
        "gene_gc": "GENE_GC",
        "intron_gc": "INTRON_GC",
        "tssup_gc": "TSSUP_GC",
        "tssdown_gc": "TSSDOWN_GC",
        "cds_len": "CDS_Len",
        "exon_len": "EXON_Len",
        "gene_len": "GENE_Len",
        "intron_len": "INTRON_Len",
        "tssup_len": "TSSUP_Len",
        "tssdown_len": "TSSDOWN_Len",
        "exoncount": "ExonCount", "exon_n": "ExonCount",
        "intron_n": "IntronCount",
        "utr5": "UTR5_Len", "utr3": "UTR3_Len",
        "gc_skew": "GC_Skew", "cpg": "CpG", "tpa": "TpA", "dnds": "dNdS",
    }

    def _parse_generic_tsv(tsv_path: str, sp_override: str = "", default_gtype: str = ""):
        with open(tsv_path, encoding="utf-8", errors="replace") as fh:
            hdr = None
            col_idx = {}
            for line in fh:
                line = line.rstrip("\n")
                if not line.strip():
                    continue
                parts = line.split("\t")
                if hdr is None:
                    hdr = [c.lstrip("#").strip() for c in parts]
                    col_idx = {c.lower(): i for i, c in enumerate(hdr)}
                    continue
                if line.startswith("#"):
                    continue

                def _g(*names):
                    for nm in names:
                        idx = col_idx.get(nm.lower())
                        if idx is not None and idx < len(parts):
                            return parts[idx].strip()
                    return ""

                sn = _g("shortname", "gene_id", "protein_id", "id")
                if not sn:
                    continue
                sp = sp_override or _g("species", "genome")
                if not sp:
                    m = re.match(r"^(A\d{3}|[A-Z]\d{2,4})_", sn)
                    if m and m.group(1) in code_to_sp:
                        sp = code_to_sp[m.group(1)]
                raw_gt = (_g("gene_type", "type", "class") or default_gtype).lower()
                if raw_gt in ("prohgt", "eukhgt", "virhgt", "hgt"):
                    gt = "hgt"
                elif raw_gt == "core":
                    gt = "core"
                elif raw_gt in ("donor_homolog", "mmsh", "donor"):
                    gt = "donor_homolog"
                else:
                    gt = "core" if (sp in ds.species_core_ids and sn in ds.species_core_ids[sp]) else "hgt"

                fdict: dict = {
                    "raw_role": _g("role"),
                    "raw_donor_node": _g("donor_node", "donornode"),
                    "raw_receptor_node": _g("receptor_node", "receptornode"),
                    "raw_rn_time": _to_float(_g("rn_time", "rntime")),
                    "mmsh_name": _g("mmsh_name"),
                }
                for raw_col, idx in col_idx.items():
                    if idx >= len(parts):
                        continue
                    std_key = NUMERIC_STD_MAP.get(raw_col)
                    if std_key:
                        v = _to_float(parts[idx])
                        if v is not None:
                            fdict[std_key] = v
                    elif raw_col == "gc":
                        v = _to_float(parts[idx])
                        if v is not None:
                            fdict["GC"] = v
                            fdict.setdefault("CDS_GC", v)
                if "CDS_GC" in fdict and "GC" not in fdict:
                    fdict["GC"] = fdict["CDS_GC"]
                if "GC" in fdict and "CDS_GC" not in fdict:
                    fdict["CDS_GC"] = fdict["GC"]
                if "L_aa" in fdict and "CDS_Len" not in fdict:
                    fdict["CDS_Len"] = fdict["L_aa"] * 3.0
                if "CDS_Len" in fdict and "ExonCount" in fdict and fdict["ExonCount"] >= 1.0:
                    fdict["SingleExon_Len"] = fdict["CDS_Len"] / fdict["ExonCount"]
                _register_row(sp, sn, gt, fdict)

    if cand_primary:
        _parse_generic_tsv(cand_primary[0])
        sources_used.append(cand_primary[0])

    # 2) Per-species compare/gene_features.tsv & mmsh_features.tsv (overlay/enrich Step-2 Compare & Intron features!)
    for sp in ds.species_list:
        sdir = os.path.join(ds.source_dir, sp + "_dir")
        for sub_rel in ("compare/gene_features.tsv", "Compare/gene_features.tsv", "gene_features.tsv"):
            fp = os.path.join(sdir, sub_rel)
            if os.path.isfile(fp):
                _parse_generic_tsv(fp, sp_override=sp)
                if "per_species_compare" not in sources_used:
                    sources_used.append("per_species_compare")
                break
        for mm_rel in (
            "compare/mmsh_features.tsv",
            "Compare/mmsh_features.tsv",
            "compare/codonusage/MMSH_codon_features.tsv",
            "Compare/codonusage/MMSH_codon_features.tsv",
            "codonusage/MMSH_codon_features.tsv",
            "codonUsage/MMSH_codon_features.tsv",
        ):
            mp = os.path.join(sdir, mm_rel)
            if os.path.isfile(mp):
                _parse_generic_tsv(mp, sp_override=sp, default_gtype="donor_homolog")
                if "per_species_mmsh_codon" not in sources_used:
                    sources_used.append("per_species_mmsh_codon")

        # 2b) Parse per-species compare/codonusage/Codon_usage_results.txt (+ Codon_usage.id_links.txt)
        for cu_sub in ("compare/codonusage", "Compare/codonusage", "codonusage", "codonUsage"):
            cu_dir = os.path.join(sdir, cu_sub)
            cu_res = os.path.join(cu_dir, "Codon_usage_results.txt")
            if not os.path.isfile(cu_res):
                continue
            core_bare = {re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", x) for x in ds.species_core_ids.get(sp, ())}
            hgt_bare = {re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", r["shortname"]) for r in ds.records_by_species.get(sp, ()) if r.get("shortname")}
            known_bare = {sn for (s_k, sn) in by_sp_gene if s_k == sp} | core_bare | hgt_bare
            pid_to_gid: Dict[str, str] = {}
            cu_links = os.path.join(cu_dir, "Codon_usage.id_links.txt")
            if os.path.isfile(cu_links):
                with open(cu_links, encoding="utf-8", errors="replace") as lf:
                    for lln in lf:
                        lp = lln.rstrip("\n").split("\t")
                        if len(lp) >= 2:
                            gid_raw = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", lp[0].strip())
                            if not known_bare or gid_raw in known_bare:
                                pid_to_gid[lp[1].strip()] = gid_raw
            with open(cu_res, encoding="utf-8", errors="replace") as cf:
                cu_hdr = None
                cu_idx: Dict[str, int] = {}
                for cln in cf:
                    cln = cln.rstrip("\n")
                    if not cln.strip():
                        continue
                    cp = cln.split("\t")
                    if cu_hdr is None:
                        cu_hdr = [c.strip() for c in cp]
                        cu_idx = {c.lower(): i for i, c in enumerate(cu_hdr) if c}
                        continue
                    t0 = cp[0].strip()
                    m_pid = re.match(r"^(p_\d+)", t0)
                    if m_pid:
                        gid = pid_to_gid.get(m_pid.group(1))
                        if not gid:
                            continue
                    else:
                        gid = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", t0)
                        if known_bare and gid not in known_bare:
                            continue
                    ex_row = by_sp_gene.get((sp, gid))
                    gt = ex_row["gene_type"] if ex_row and ex_row.get("gene_type") in ("core", "hgt") else (
                        "core" if gid in core_bare else ("hgt" if gid in hgt_bare else "other")
                    )
                    if gt not in ("core", "hgt"):
                        continue
                    cu_fdict: dict = {}
                    for raw_c, ci in cu_idx.items():
                        if ci == 0 or ci >= len(cp):
                            continue
                        std_k = NUMERIC_STD_MAP.get(raw_c)
                        if std_k:
                            vv = _to_float(cp[ci])
                            if vv is not None:
                                cu_fdict[std_k] = vv
                    if "GC" in cu_fdict and "CDS_GC" not in cu_fdict:
                        cu_fdict["CDS_GC"] = cu_fdict["GC"]
                    if cu_fdict:
                        _register_row(sp, gid, gt, cu_fdict)
            if "per_species_codonusage" not in sources_used:
                sources_used.append("per_species_codonusage")
            break

    # 3) Legacy <sp>.gene_type.txt fallback (16-col CodonW format from acrossgenomes v1)
    if not by_sp_gene:
        for gt_file in sorted(glob.glob(os.path.join(ds.source_dir, "*.gene_type.txt"))):
            sp = os.path.basename(gt_file).replace(".gene_type.txt", "")
            if sp not in allowed_sp:
                continue
            with open(gt_file, encoding="utf-8", errors="replace") as fh:
                hdr = None
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if hdr is None:
                        hdr = p
                        continue
                    if len(p) < 14:
                        continue
                    sn, gtype = p[0].strip(), p[1].strip().lower()
                    fdict = {}
                    for k, cidx in LEGACY_CODON_COL.items():
                        if cidx < len(p):
                            v = _to_float(p[cidx])
                            if v is not None:
                                fdict[k] = v
                    _register_row(sp, sn, gtype, fdict)
            if "legacy_gene_type" not in sources_used:
                sources_used.append("legacy_gene_type")

    # 4) Supplemental hog.tsv + Query_sequences_id.txt for external donor subfamily median L_aa & fallback L_aa
    donor_hog_medlen: Dict[str, float] = {}
    hog_tsv = os.path.join(ds.source_dir, "hog.tsv")
    qid_tsv = os.path.join(ds.source_dir, "Query_sequences_id.txt")
    if os.path.isfile(hog_tsv) and os.path.isfile(qid_tsv):
        nid_to_sp_sn: Dict[str, Tuple[str, str]] = {}
        with open(qid_tsv, encoding="utf-8", errors="replace") as qf:
            for ln in qf:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 4:
                    nid = p[0].strip()
                    sn = p[2].strip()
                    sp_stem = os.path.basename(p[3].strip())
                    for ext in (".faa", ".pep", ".fasta", ".fa"):
                        if sp_stem.endswith(ext):
                            sp_stem = sp_stem[:-len(ext)]
                            break
                    nid_to_sp_sn[nid] = (sp_stem, sn)
        with open(hog_tsv, encoding="utf-8", errors="replace") as hf:
            hf.readline()
            for ln in hf:
                p = ln.rstrip("\n").split("\t")
                if len(p) < 10:
                    continue
                nid = p[0].strip()
                sp_sn = nid_to_sp_sn.get(nid)
                if not sp_sn:
                    continue
                sp_stem, sn = sp_sn
                med_len = _to_float(p[9])
                q_len = _to_float(p[8])
                if med_len is not None and med_len > 0:
                    donor_hog_medlen[sn] = med_len
                # If no feature table existed at all, populate L_aa from hog.tsv qseqlen
                if (sp_stem, sn) not in by_sp_gene and sp_stem in allowed_sp and q_len is not None:
                    gt = "core" if sn in ds.species_core_ids.get(sp_stem, set()) else "hgt"
                    _register_row(sp_stem, sn, gt, {"L_aa": q_len})

    return {
        "by_sp_gene": by_sp_gene,
        "by_bare_acc": by_bare_acc,
        "donor_rows": donor_rows,
        "donor_hog_medlen": donor_hog_medlen,
        "available_cols": available_cols,
        "source_path": ", ".join(sources_used) if sources_used else "hog.tsv_fallback",
    }


# ===========================================================================
# SKILL 1: SplitsTree (CORE vs HGT-Pr vs HGT-Eu Neighbor-Net & Equal-Angle)
# ===========================================================================

def _jaccard_distances(matrix) -> np.ndarray:
    """Species x family 0/1 matrix -> symmetric species x species Jaccard distance matrix."""
    m = np.asarray(matrix, dtype=float)
    n = m.shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=float)
    if m.ndim != 2 or m.shape[1] == 0:
        d = np.ones((n, n), dtype=float)
        np.fill_diagonal(d, 0.0)
        return d
    inter = m @ m.T
    sums = m.sum(axis=1, keepdims=True)
    union = sums + sums.T - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(union > 0, 1.0 - inter / union, 0.0)
    d = np.nan_to_num(d, nan=0.0, posinf=1.0, neginf=0.0)
    np.fill_diagonal(d, 0.0)
    return (d + d.T) / 2.0


def _agglomerate(d: np.ndarray) -> List[int]:
    """Bryant & Moulton (2004) NJ-style circular agglomeration -> circular taxon ordering."""
    n = d.shape[0]
    if n <= 3:
        return list(range(n))
    dd = {i: {j: float(d[i, j]) for j in range(n)} for i in range(n)}
    clusters = {i: [i] for i in range(n)}
    order = list(range(n))
    nid = n
    m = n
    while m > 3:
        r = {i: sum(dd[i].values()) for i in order}
        bq = float("inf")
        bk = 0
        for k in range(m):
            i = order[k]
            j = order[(k + 1) % m]
            q = (m - 2) * dd[i][j] - r[i] - r[j]
            if q < bq:
                bq = q
                bk = k
        i = order[bk]
        j = order[(bk + 1) % m]
        u = nid
        nid += 1
        clusters[u] = clusters[i] + clusters[j]
        dd[u] = {}
        for x in order:
            if x in (i, j):
                continue
            dux = (dd[i][x] + dd[j][x] - dd[i][j]) / 2.0
            dd[u][x] = dux
            dd[x][u] = dux
        for x in order:
            dd[x].pop(i, None)
            dd[x].pop(j, None)
        dd.pop(i, None)
        dd.pop(j, None)
        if bk == m - 1:
            order = [u] + order[1:m - 1]
        else:
            order = order[:bk] + [u] + order[bk + 2:]
        m -= 1
    circ: List[int] = []
    for cid in order:
        circ.extend(clusters[cid])
    return circ


def _circular_splits(circ: Sequence[int]) -> List[frozenset]:
    """All distinct circular splits (trivial & non-trivial) of circular ordering `circ`."""
    n = len(circ)
    if n < 2:
        return []
    seen = set()
    splits: List[frozenset] = []
    full = frozenset(circ)
    for i in range(n):
        for k in range(1, n // 2 + 1):
            seg = [circ[(i + t) % n] for t in range(k)]
            a = tuple(sorted(seg))
            b = tuple(sorted(full - frozenset(a)))
            key = min(a, b)
            if key in seen:
                continue
            seen.add(key)
            splits.append(frozenset(a))
    return splits


def _fit_split_weights(d: np.ndarray, circ: Sequence[int], splits: Sequence[frozenset]) -> np.ndarray:
    """Vectorized exact Non-Negative Least Squares (NNLS) decomposition of distance matrix into split weights."""
    n = len(circ)
    n_s = len(splits)
    if n < 2 or n_s == 0:
        return np.zeros(n_s, dtype=float)

    iu, ju = np.triu_indices(n, 1)
    ci = np.asarray(circ, dtype=int)
    y = d[ci[iu], ci[ju]].astype(float)

    # Vectorized boolean XOR design matrix: M[pos, c] = True iff circ[pos] in splits[c]
    pos_of = {t: idx for idx, t in enumerate(circ)}
    M = np.zeros((n, n_s), dtype=bool)
    for c_idx, s in enumerate(splits):
        for t in s:
            M[pos_of[t], c_idx] = True
    X = (M[iu] ^ M[ju]).astype(float)

    # KKT-certified active-set warm start from analytical Kalmanson / gradient screening
    if n_s <= 600:
        w, _ = nnls(X, y)
        return w

    # Compute analytical unconstrained circular split weights w_ols in O(n^2) to warm-start active set
    dc = d[np.ix_(ci, ci)]
    # Map circular interval (start_pos, length) -> split index
    active_mask = np.zeros(n_s, dtype=bool)
    for c_idx, s in enumerate(splits):
        if len(s) == 1 or len(s) == n - 1:
            active_mask[c_idx] = True  # Always include all trivial (leaf) splits
    # Add splits with positive unconstrained 4-point Kalmanson weight
    pos_set_to_idx = {}
    for c_idx, s in enumerate(splits):
        ps = sorted(pos_of[t] for t in s)
        pos_set_to_idx[tuple(ps)] = c_idx
    for i in range(n):
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            im1 = (i - 1) % n
            jm1 = (j - 1) % n
            w_ols = 0.5 * (dc[i, j] + dc[im1, jm1] - dc[i, jm1] - dc[im1, j])
            if w_ols > -1e-5:
                seg1 = tuple(range(i, j))
                seg2 = tuple(sorted(set(range(n)) - set(seg1)))
                c_idx = pos_set_to_idx.get(seg1)
                if c_idx is None:
                    c_idx = pos_set_to_idx.get(seg2)
                if c_idx is not None:
                    active_mask[c_idx] = True

    if not active_mask.any():
        active_mask[: min(200, n_s)] = True

    w_full = np.zeros(n_s, dtype=float)
    for _ in range(12):
        w_sub, _ = nnls(X[:, active_mask], y)
        w_full.fill(0.0)
        w_full[active_mask] = w_sub
        grad = X.T @ (y - X[:, active_mask] @ w_sub)
        viol = np.where((~active_mask) & (grad > 1e-7))[0]
        if viol.size == 0:
            break
        top_add = viol[np.argsort(-grad[viol])[:250]]
        active_mask[top_add] = True
    return w_full


def neighbor_net(d) -> Tuple[List[int], List[frozenset], np.ndarray]:
    """Distance matrix -> (circular_order, splits, weights) via Neighbor-Net + exact NNLS."""
    d_arr = np.asarray(d, dtype=float)
    circ = _agglomerate(d_arr)
    splits = _circular_splits(circ)
    w = _fit_split_weights(d_arr, circ, splits)
    return circ, splits, w


def _isolation_index(d: np.ndarray) -> np.ndarray:
    """Vectorized Bandelt-Dress isolation index alpha(i, j) for every taxon pair."""
    n = d.shape[0]
    a = np.zeros((n, n), dtype=float)
    if n < 4:
        return a
    idx_all = np.arange(n)
    for i in range(n):
        for j in range(i + 1, n):
            mask = (idx_all != i) & (idx_all != j)
            k = idx_all[mask]
            dsub = d[np.ix_(k, k)]
            a_mat = d[i, k][:, None] + d[j, k][None, :] - d[i, j] - dsub
            np.fill_diagonal(a_mat, np.inf)
            val = 0.5 * max(0.0, float(a_mat.min()))
            a[i, j] = a[j, i] = val
    return a


def split_decomposition(d) -> List[Tuple[frozenset, float]]:
    """Bandelt-Dress isolation-index split decomposition -> [(frozenset, weight)]."""
    d_arr = np.asarray(d, dtype=float)
    n = d_arr.shape[0]
    if n < 2:
        return []
    alpha = _isolation_index(d_arr)
    edges = [
        (float(alpha[i, j]), i, j)
        for i in range(n)
        for j in range(i + 1, n)
        if alpha[i, j] > 1e-9
    ]
    edges.sort(key=lambda e: -e[0])
    parent = list(range(n))
    size = [1] * n
    members = [{i} for i in range(n)]

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    raw_splits = []
    for w, i, j in edges:
        a, b = find(i), find(j)
        if a == b:
            continue
        if size[a] < size[b]:
            a, b = b, a
        parent[b] = a
        size[a] += size[b]
        members[a] |= members[b]
        if 1 <= len(members[a]) < n:
            raw_splits.append((frozenset(members[a]), w))

    # Include trivial leaf splits from residual pendant excess so terminal branches remain visible
    full = frozenset(range(n))
    seen = set()
    out: List[Tuple[frozenset, float]] = []
    for s, w in raw_splits:
        a = tuple(sorted(s))
        b = tuple(sorted(full - s))
        key = min(a, b)
        if key not in seen:
            seen.add(key)
            out.append((frozenset(a), w))
    for i in range(n):
        other = [d_arr[i, j] for j in range(n) if j != i]
        pendant = max(1e-4, 0.5 * min(other)) if other else 0.01
        key = (i,)
        if key not in seen:
            seen.add(key)
            out.append((frozenset([i]), float(pendant)))
    return out


def equal_angle_planar_network(
    circ: Sequence[int],
    splits: Sequence[frozenset],
    weights: Sequence[float],
    min_weight: float = 1e-6,
) -> dict:
    """Exact Dress & Huson (2004) Equal-Angle planar split-network embedding!

    Constructs genuine SplitsTree4 parallelogram reticulations for incompatible splits and exact
    scaled pendant edges for trivial splits, returning:
      - 'internal_coords': {vid: (x, y)}
      - 'internal_edges': [(u, v, split_idx, weight)]
      - 'leaf_Attach': {taxon_id: internal_vid}
      - 'leaf_coords': {taxon_id: (x, y)}
      - 'leaf_edges': [(internal_vid, taxon_id, weight)]
    """
    n = len(circ)
    if n == 0:
        return {"internal_coords": {}, "internal_edges": [], "leaf_attach": {}, "leaf_coords": {}, "leaf_edges": []}
    if n == 1:
        t0 = circ[0]
        return {
            "internal_coords": {0: (0.0, 0.0)},
            "internal_edges": [],
            "leaf_attach": {t0: 0},
            "leaf_coords": {t0: (0.0, 0.0)},
            "leaf_edges": [],
        }

    pos_of = {t: i for i, t in enumerate(circ)}
    full_pos = set(range(n))
    taxon_angle = {circ[i]: (2.0 * math.pi * i / n) for i in range(n)}

    # Separate trivial splits (size 1 or n-1) and non-trivial circular splits (2 <= size <= n-2)
    trivial_w = {t: 0.0 for t in circ}
    nontrivial = []  # (size_k, start_p, pos_frozenset, angle_rad, weight, orig_idx)

    for s_idx, (s, w_raw) in enumerate(zip(splits, weights)):
        w = float(w_raw)
        if w <= min_weight:
            continue
        ps = {pos_of[t] for t in s if t in pos_of}
        k = len(ps)
        if k == 0 or k == n:
            continue
        if k > n // 2:
            ps = full_pos - ps
            k = len(ps)
        if k == 1:
            t_only = circ[next(iter(ps))]
            trivial_w[t_only] += w
            continue

        # Identify contiguous circular start index p of ps (if circular) or circular mean angle fallback
        sorted_ps = sorted(ps)
        start_p = None
        for cand_p in sorted_ps:
            if all(((cand_p + off) % n) in ps for off in range(k)):
                start_p = cand_p
                break
        if start_p is not None:
            mid_idx = start_p + (k - 1) / 2.0
            theta = (2.0 * math.pi * mid_idx) / n
        else:
            sx = sum(math.cos(2.0 * math.pi * p / n) for p in sorted_ps)
            sy = sum(math.sin(2.0 * math.pi * p / n) for p in sorted_ps)
            theta = math.atan2(sy, sx)
        nontrivial.append((k, start_p if start_p is not None else sorted_ps[0], frozenset(ps), theta, w, s_idx))

    # Sort non-trivial splits by weight descending (keep top 180 if ultra-dense so PDF remains razor crisp)
    nontrivial.sort(key=lambda x: -x[4])
    if len(nontrivial) > 180:
        nontrivial = nontrivial[:180]
    # Insert from smallest arc size to largest for clean convex zone expansion
    nontrivial.sort(key=lambda x: (x[0], x[1]))

    # Incremental median-graph / gated convex-hull split insertion
    coords: Dict[int, np.ndarray] = {0: np.array([0.0, 0.0], dtype=float)}
    sigs: Dict[int, List[int]] = {0: []}  # sigs[vid][m] in {0, 1} for m-th inserted non-trivial split
    inserted_sets: List[frozenset] = []
    edges: List[Tuple[int, int, int, float]] = []  # (u, v, orig_idx, w)
    next_vid = 1

    for _k, _sp, s_pos, theta, w, orig_idx in nontrivial:
        s_bar = frozenset(full_pos - s_pos)
        vec = np.array([w * math.cos(theta), w * math.sin(theta)], dtype=float)

        # Precompute compatibility constraints with every previously inserted split m
        req_A: List[Tuple[int, int]] = []  # (m, required_bit) for v in conv(S)
        req_B: List[Tuple[int, int]] = []  # (m, required_bit) for v in conv(S_bar)
        for m_idx, prev_s in enumerate(inserted_sets):
            if s_pos.issubset(prev_s):
                req_A.append((m_idx, 1))
            elif s_pos.isdisjoint(prev_s):
                req_A.append((m_idx, 0))
            if s_bar.issubset(prev_s):
                req_B.append((m_idx, 1))
            elif s_bar.isdisjoint(prev_s):
                req_B.append((m_idx, 0))

        in_A: Set[int] = set()
        in_B: Set[int] = set()
        for vid, sig in sigs.items():
            if all(sig[m] == b for m, b in req_A):
                in_A.add(vid)
            if all(sig[m] == b for m, b in req_B):
                in_B.add(vid)

        both = in_A & in_B
        only_A = in_A - in_B

        dup_map: Dict[int, int] = {}
        for vid in sorted(both):
            new_v = next_vid
            next_vid += 1
            dup_map[vid] = new_v
            coords[new_v] = coords[vid] + vec
            sigs[new_v] = sigs[vid] + [1]
            sigs[vid].append(0)

        for vid in only_A:
            coords[vid] = coords[vid] + vec
            sigs[vid].append(1)

        for vid in list(sigs.keys()):
            if vid not in both and vid not in only_A and vid not in dup_map.values():
                sigs[vid].append(0)

        new_edges: List[Tuple[int, int, int, float]] = []
        for u, v, e_sidx, ew in edges:
            if u in both and v in both:
                # Edge lies on the splitting path P_S -> keep on B-side and duplicate on A-side!
                new_edges.append((u, v, e_sidx, ew))
                new_edges.append((dup_map[u], dup_map[v], e_sidx, ew))
            elif (u in only_A or u in both) and (v in only_A or v in both):
                nu = dup_map.get(u, u)
                nv = dup_map.get(v, v)
                new_edges.append((nu, nv, e_sidx, ew))
            else:
                new_edges.append((u, v, e_sidx, ew))

        # Add the parallel split edges of S connecting each v in `both` to dup_map[v]
        for vid in sorted(both):
            new_edges.append((vid, dup_map[vid], orig_idx, w))

        edges = new_edges
        inserted_sets.append(s_pos)

    # Map each leaf taxon to the unique internal vertex matching its full split signature
    sig_to_vid = {tuple(sig): vid for vid, sig in sigs.items()}
    # Ensure visible minimum terminal hair when trivial weight is 0 so tips don't sit hidden inside internal hubs
    span = 1.0
    if len(coords) >= 2:
        pts = np.array(list(coords.values()))
        span = float(np.max(np.ptp(pts, axis=0))) or 1.0
    else:
        max_triv = max(trivial_w.values()) if trivial_w else 1.0
        span = max_triv or 1.0
    min_tip_len = span * 0.015

    leaf_attach: Dict[int, int] = {}
    leaf_coords: Dict[int, Tuple[float, float]] = {}
    leaf_edges: List[Tuple[int, int, float]] = []
    for p_idx, t in enumerate(circ):
        want_sig = tuple(1 if (p_idx in prev_s) else 0 for prev_s in inserted_sets)
        vid = sig_to_vid.get(want_sig, 0)
        leaf_attach[t] = vid
        tw = max(trivial_w.get(t, 0.0), min_tip_len)
        ang = taxon_angle[t]
        lx = float(coords[vid][0] + tw * math.cos(ang))
        ly = float(coords[vid][1] + tw * math.sin(ang))
        leaf_coords[t] = (lx, ly)
        leaf_edges.append((vid, t, tw))

    # Center network around centroid
    all_xy = np.array(list(leaf_coords.values()), dtype=float)
    cx, cy = float(all_xy[:, 0].mean()), float(all_xy[:, 1].mean())
    internal_coords = {vid: (float(xy[0] - cx), float(xy[1] - cy)) for vid, xy in coords.items()}
    leaf_coords = {t: (xy[0] - cx, xy[1] - cy) for t, xy in leaf_coords.items()}

    return {
        "internal_coords": internal_coords,
        "internal_edges": edges,
        "leaf_attach": leaf_attach,
        "leaf_coords": leaf_coords,
        "leaf_edges": leaf_edges,
    }


def _collect_three_split_matrices(ds, tax, receptor_mode: str = "strict") -> Dict[str, dict]:
    """Construct species x family 0/1 matrices for CORE, HGT-Pr, and HGT-Eu."""
    species = list(ds.species_list)
    clade_sp: Dict[str, List[str]] = defaultdict(list)
    sp_all_hogs: Dict[str, Set[str]] = {}
    sp_direct_core_hogs: Dict[str, Set[str]] = {}
    core_tagged_all: Set[str] = set()

    for sp in species:
        cl = tax.resolve_focal_clade(ds.species_taxid.get(sp, ""))
        clade_sp[cl].append(sp)
        gh = ds.species_gene_hog.get(sp, {})
        sp_all_hogs[sp] = {_root_family_id(h) for h in gh.values() if h}
        direct = {_root_family_id(gh[c]) for c in ds.species_core_ids.get(sp, set()) if c in gh and gh[c]}
        sp_direct_core_hogs[sp] = direct
        core_tagged_all |= direct

    # Identify globally conserved core gene families (STAR Methods: conserved across >=60% of species;
    # fallback to >=70% within major focal phyla or all core-tagged families on small datasets)
    conserved_core: Set[str] = {
        h for h in core_tagged_all
        if sum(1 for sp in species if (h in sp_direct_core_hogs[sp] or h in sp_all_hogs[sp]))
        >= max(2, int(0.60 * len(species)))
    }
    if len(conserved_core) < 3:
        for h in core_tagged_all:
            for _cl, sps in clade_sp.items():
                if len(sps) >= 5 and sum(1 for sp in sps if (h in sp_direct_core_hogs[sp] or h in sp_all_hogs[sp])) >= int(0.75 * len(sps)):
                    conserved_core.add(h)
                    break
    if len(conserved_core) < 3:
        conserved_core = set(core_tagged_all)

    core_fams = sorted(conserved_core)
    core_sets = {
        sp: {f for f in core_fams if (f in sp_direct_core_hogs[sp] or f in sp_all_hogs[sp])}
        for sp in species
    }

    # HGT-Pr & HGT-Eu receptor families
    canon_rec = _canonical_receptor_records_by_species(ds, tax=tax, receptor_mode=receptor_mode)
    pr_sets: Dict[str, Set[str]] = defaultdict(set)
    eu_sets: Dict[str, Set[str]] = defaultdict(set)
    for sp in species:
        for _sn, r in canon_rec.get(sp, {}).items():
            fam = _root_family_id(ds.group_id_for_record(r, group_by="auto"))
            if not fam:
                continue
            grp = _donor_domain_group(tax, r)
            if grp == "Pr":
                pr_sets[sp].add(fam)
            elif grp == "Eu":
                eu_sets[sp].add(fam)

    out = {}
    for key, title, fsets in (
        ("CORE", "CORE", core_sets),
        ("HGT-Pr", "HGT-Pr", pr_sets),
        ("HGT-Eu", "HGT-Eu", eu_sets),
    ):
        # Evaluate active species carrying >=1 family in this category so missing interim species do not inject artificial 0/0=0 twin pairs
        active_sp = [sp for sp in species if fsets.get(sp)]
        if len(active_sp) < 4:
            active_sp = list(species)
        fams = sorted({f for sp in active_sp for f in fsets.get(sp, set())})
        f_idx = {f: i for i, f in enumerate(fams)}
        mat = np.zeros((len(active_sp), len(fams)), dtype=float)
        for i, sp in enumerate(active_sp):
            for f in fsets.get(sp, set()):
                mat[i, f_idx[f]] = 1.0
        out[key] = {
            "label": title,
            "species": active_sp,
            "n_total_species": len(species),
            "families": fams,
            "matrix": mat,
        }
    return out


def _nice_scale_bar(span: float) -> float:
    if span <= 0:
        return 0.01
    target = span * 0.14
    exp = math.floor(math.log10(max(target, 1e-9)))
    base = target / (10 ** exp)
    for step in (1.0, 2.0, 5.0, 10.0):
        if base <= step * 1.35:
            return step * (10 ** exp)
    return 10.0 ** (exp + 1)


def _draw_splittree_panel(ax, net: dict, sp_names: List[str], sp_clades: Dict[str, str],
                          clade_colors: Dict[str, str], label: str, pd_val: float, avg_dist: float,
                          n_fams: int):
    """Render one SplitsTree Equal-Angle planar network panel on `ax` matching Figure S10A style."""
    ic = net["internal_coords"]
    lc = net["leaf_coords"]

    # Internal reticulation / parallelogram edges in subtle slate-charcoal
    int_segs = [
        [ic[u], ic[v]]
        for u, v, _sidx, _w in net["internal_edges"]
        if u in ic and v in ic
    ]
    if int_segs:
        ax.add_collection(
            LineCollection(int_segs, colors="#334155", linewidths=0.65, alpha=0.78, capstyle="round", zorder=2)
        )

    # Terminal pendant branches colored by focal taxonomic clade (matching Figure S10A colored rays!)
    leaf_segs = []
    leaf_cols = []
    tip_xs, tip_ys, tip_cs = [], [], []
    for vid, t_idx, _tw in net["leaf_edges"]:
        sp = sp_names[t_idx]
        cl = sp_clades.get(sp, "Unclassified")
        col = clade_colors.get(cl, "#1f78b4")
        p0 = ic.get(vid, (0.0, 0.0))
        p1 = lc.get(t_idx, p0)
        leaf_segs.append([p0, p1])
        leaf_cols.append(col)
        tip_xs.append(p1[0])
        tip_ys.append(p1[1])
        tip_cs.append(col)

    if leaf_segs:
        ax.add_collection(
            LineCollection(leaf_segs, colors=leaf_cols, linewidths=1.15, alpha=0.92, capstyle="round", zorder=3)
        )
    if tip_xs:
        ax.scatter(tip_xs, tip_ys, s=13, c=tip_cs, edgecolors="#111111", linewidths=0.35, zorder=4)

    all_pts = list(ic.values()) + list(lc.values())
    if all_pts:
        arr = np.asarray(all_pts, dtype=float)
        xmin, ymin = arr.min(axis=0)
        xmax, ymax = arr.max(axis=0)
    else:
        xmin, ymin, xmax, ymax = -1.0, -1.0, 1.0, 1.0

    dx = max(xmax - xmin, 1e-6)
    dy = max(ymax - ymin, 1e-6)
    span = max(dx, dy)
    cx, cy = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
    half = span * 0.58
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half * 1.14, cy + half * 1.25)
    ax.set_aspect("equal")
    ax.axis("off")

    # Header metrics placed cleanly above the circular tip halo so zero tips overlap the box
    hdr_txt = (
        f"Phylogenetic diversity = {pd_val:.6f}\n"
        f"Average distance = {avg_dist:.6f}\n"
        f"({len(sp_names)} species, {n_fams:,} families)"
    )
    ax.text(
        0.03, 0.99, hdr_txt,
        transform=ax.transAxes, ha="left", va="top",
        fontsize=8.1, linespacing=1.32, color="#0f172a",
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1", "linewidth": 0.5, "alpha": 0.94},
        zorder=8,
    )

    # Bottom-left physical scale bar + bottom-center bold category title
    sbar = _nice_scale_bar(span)
    bx0 = cx - half * 0.86
    by0 = cy - half * 1.00
    ax.plot([bx0, bx0 + sbar], [by0, by0], color="#0f172a", lw=1.4, solid_capstyle="butt", zorder=5)
    ax.plot([bx0, bx0], [by0 - span * 0.012, by0 + span * 0.012], color="#0f172a", lw=1.0, zorder=5)
    ax.plot([bx0 + sbar, bx0 + sbar], [by0 - span * 0.012, by0 + span * 0.012], color="#0f172a", lw=1.0, zorder=5)
    ax.text(bx0 + 0.5 * sbar, by0 - span * 0.025, f"{sbar:g}", ha="center", va="top", fontsize=7.5, color="#0f172a")

    ax.text(
        0.52, 0.015, label,
        transform=ax.transAxes, ha="center", va="bottom",
        fontsize=10.5, fontweight="bold", color="#0f172a",
    )


SPLITTREE_3PANEL_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>SplitsTree — CORE vs HGT-Pr vs HGT-Eu Gene Family Networks</title>
__ECHARTS_JS__
__JSPDF_JS__
<style>
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
         margin: 20px 28px; background: #f8fafc; color: #0f172a; }
  h1 { font-size: 18px; margin: 0 0 4px; }
  .sub { font-size: 12.5px; color: #475569; margin-bottom: 12px; }
  .toolbar { background: #fff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 10px 14px;
             margin-bottom: 14px; display: flex; flex-wrap: wrap; gap: 16px; align-items: center; }
  .toolbar label { font-size: 12px; color: #334155; display: flex; align-items: center; gap: 6px; }
  .btn { font-size: 12px; padding: 4px 10px; cursor: pointer; border: 1px solid #94a3b8;
         border-radius: 4px; background: #fff; color: #0f172a; font-weight: 500; }
  .btn.active { background: #1d4ed8; color: #fff; border-color: #1d4ed8; }
  .grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; }
  .card { background: #fff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 10px; }
  .card-title { font-weight: 700; font-size: 14px; margin-bottom: 4px; display: flex; justify-content: space-between; }
  .metrics { font-size: 11.5px; color: #475569; margin-bottom: 6px; line-height: 1.4; }
  .canvas { width: 100%; height: 520px; }
  .legend { display: flex; flex-wrap: wrap; gap: 12px; margin-top: 10px; font-size: 12px; }
  .swatch { width: 11px; height: 11px; border-radius: 50%; display: inline-block; margin-right: 4px; }
</style>
</head>
<body>
  <h1>Figure S10A — Planar SplitsTree Networks (CORE vs HGT-Pr vs HGT-Eu)</h1>
  <div class="sub">Equal-Angle planar split networks fitted via Non-Negative Least Squares (NNLS) on species &times; orthologous family Jaccard distances.</div>
  <div class="toolbar">
    <label>Branch width <input type="range" id="lw" min="0.4" max="3.5" step="0.1" value="1.3"></label>
    <label>Tip size <input type="range" id="ns" min="3" max="14" step="0.5" value="6.5"></label>
    <label><input type="checkbox" id="showLbl"> Show species labels</label>
    <button class="btn" id="dl-png">Export Active PNG</button>
    <div class="legend" id="legend"></div>
  </div>
  <div class="grid3" id="grid"></div>
<script>
const PAYLOAD = __DATA__;
const charts = [];

const leg = document.getElementById('legend');
Object.entries(PAYLOAD.clade_colors).forEach(([cl, col]) => {
  const span = document.createElement('span');
  span.innerHTML = `<span class="swatch" style="background:${col}"></span>${cl}`;
  leg.appendChild(span);
});

const grid = document.getElementById('grid');
PAYLOAD.panels.forEach((p, idx) => {
  const card = document.createElement('div');
  card.className = 'card';
  card.innerHTML = `
    <div class="card-title"><span>${p.label}</span><span>n=${p.n_species} spp / ${p.n_families} fams</span></div>
    <div class="metrics">Phylogenetic diversity = <b>${p.pd.toFixed(6)}</b> &nbsp;|&nbsp; Average distance = <b>${p.avg_dist.toFixed(6)}</b> (${p.n_splits} active splits)</div>
    <div class="canvas" id="c_${idx}"></div>
  `;
  grid.appendChild(card);
  const ch = echarts.init(document.getElementById('c_' + idx));
  ch._panel = p;
  charts.push(ch);
});

function renderAll() {
  const lw = parseFloat(document.getElementById('lw').value);
  const ns = parseFloat(document.getElementById('ns').value);
  const showLbl = document.getElementById('showLbl').checked;
  charts.forEach(ch => {
    const p = ch._panel;
    const nodes = p.nodes.map(n => ({
      id: n.id,
      name: n.label,
      x: n.x,
      y: -n.y,
      symbol: n.is_leaf ? 'circle' : 'none',
      symbolSize: n.is_leaf ? ns : 0.5,
      itemStyle: { color: n.color || '#334155', borderColor: '#111', borderWidth: n.is_leaf ? 0.5 : 0 },
      label: { show: n.is_leaf && showLbl, formatter: n.label, fontSize: 9, position: 'right', color: '#1e293b' },
      tooltip: { formatter: n.is_leaf ? `<b>${n.label}</b><br>Clade: ${n.clade}` : '' }
    }));
    const links = p.links.map(l => ({
      source: l.s,
      target: l.t,
      lineStyle: { color: l.color, width: l.is_leaf ? lw * 1.25 : lw * 0.75, opacity: l.is_leaf ? 0.92 : 0.72 }
    }));
    ch.setOption({
      backgroundColor: '#ffffff',
      animation: false,
      tooltip: {},
      series: [{ type: 'graph', layout: 'none', roam: true, data: nodes, links: links }]
    }, true);
  });
}
['lw', 'ns', 'showLbl'].forEach(id => document.getElementById(id).addEventListener('input', renderAll));
document.getElementById('dl-png').addEventListener('click', () => {
  if (!charts.length) return;
  const url = charts[0].getDataURL({ type: 'png', pixelRatio: 2, backgroundColor: '#ffffff' });
  const a = document.createElement('a'); a.href = url; a.download = 'SplitsTree_CORE.png'; a.click();
});
window.addEventListener('resize', () => charts.forEach(c => c.resize()));
renderAll();
</script>
</body>
</html>
"""


def run_skill_splittree(
    ds,
    tax,
    outdir: str,
    treetype: str = "neighbornet",
    receptor_mode: str = "strict",
    echarts_js: str = DEFAULT_ECHARTS_JS,
    jspdf_js: str = DEFAULT_JSPDF_JS,
) -> dict:
    """Reproduce upgraded Figure S10A: 3-panel CORE vs HGT-Pr vs HGT-Eu SplitsTree networks."""
    apply_pub_style()
    os.makedirs(outdir, exist_ok=True)

    sp_clades = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in ds.species_list}
    sp_display = {
        sp: clean_species_display(sp, tax.sci_name(ds.species_taxid.get(sp, ""), ""))
        for sp in ds.species_list
    }
    # Order clades consistently via calibrated species tree leaf order (without phantom Unclassified keys)
    sp_tree = tax.build_species_tree(ds.species_taxid)
    ordered_leaves = [lf.name for lf in sp_tree.get_leaves() if lf.name in sp_clades] if sp_tree else list(ds.species_list)
    clade_colors = assign_clade_colors([sp_clades[sp] for sp in ordered_leaves] + [sp_clades[sp] for sp in ds.species_list])

    matrices = _collect_three_split_matrices(ds, tax, receptor_mode=receptor_mode)

    panel_results = []
    splits_tsv_rows = []

    for key in ("CORE", "HGT-Pr", "HGT-Eu"):
        info = matrices[key]
        sp_sub = info["species"]
        mat = info["matrix"]
        fams = info["families"]
        n_sub = len(sp_sub)

        d = _jaccard_distances(mat)
        iu = np.triu_indices(n_sub, 1)
        avg_dist = float(d[iu].mean()) if iu[0].size > 0 else 0.0

        # Export pairwise Jaccard distance TSV
        dist_path = os.path.join(outdir, f"jaccard_distance_{key.replace('-', '_')}.tsv")
        with open(dist_path, "w", encoding="utf-8") as dfh:
            dfh.write("species\t" + "\t".join(sp_sub) + "\n")
            for i, s_i in enumerate(sp_sub):
                dfh.write(s_i + "\t" + "\t".join(f"{d[i, j]:.6f}" for j in range(n_sub)) + "\n")

        if treetype == "neighbornet":
            circ, splits, w = neighbor_net(d)
        elif treetype == "splitdecomp":
            circ = _agglomerate(d)
            pairs = split_decomposition(d)
            splits = [p[0] for p in pairs]
            w = np.array([p[1] for p in pairs], dtype=float)
        else:
            raise ValueError(f"Unsupported treetype: {treetype}")

        active_mask = w > 1e-6
        n_active_splits = int(active_mask.sum())
        pd_val = float(w[w > 0].sum())

        for s_set, sw in zip(splits, w):
            if sw > 1e-6:
                splits_tsv_rows.append((key, len(s_set), n_sub - len(s_set), f"{float(sw):.6f}"))

        net = equal_angle_planar_network(circ, splits, w, min_weight=1e-6)
        panel_results.append({
            "key": key,
            "label": info["label"],
            "species": sp_sub,
            "n_total_species": info["n_total_species"],
            "n_families": len(fams),
            "avg_dist": avg_dist,
            "pd": pd_val,
            "n_splits": n_active_splits,
            "net": net,
        })
        print(
            f"  [splittree] {key:6s}: active_species={n_sub}/{info['n_total_species']}, "
            f"families={len(fams):,}, splits={n_active_splits}, PD={pd_val:.4f}, AvgDist={avg_dist:.4f}"
        )

    # Save summary TSVs
    summary_tsv = os.path.join(outdir, "splittree_summary_metrics.tsv")
    with open(summary_tsv, "w", encoding="utf-8") as sf:
        sf.write("category\ttreetype\treceptor_mode\tn_active_species\tn_total_species\tn_families\tn_active_splits\tphylogenetic_diversity\taverage_jaccard_distance\n")
        for pr in panel_results:
            sf.write(
                f"{pr['key']}\t{treetype}\t{receptor_mode}\t{len(pr['species'])}\t{pr['n_total_species']}\t"
                f"{pr['n_families']}\t{pr['n_splits']}\t{pr['pd']:.8f}\t{pr['avg_dist']:.8f}\n"
            )

    splits_tsv = os.path.join(outdir, "splits_weights.tsv")
    with open(splits_tsv, "w", encoding="utf-8") as wf:
        wf.write("category\tside_A_size\tside_B_size\tweight\n")
        for r in splits_tsv_rows:
            wf.write("\t".join(str(x) for x in r) + "\n")

    # Render 3-panel publication vector figure Figure_S10A_SplitsTree_3Panel.{pdf,svg,png}
    fig = plt.figure(figsize=(15.0, 5.4))
    gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.06, left=0.02, right=0.98, top=0.88, bottom=0.12)

    for idx, pr in enumerate(panel_results):
        ax = fig.add_subplot(gs[0, idx])
        _draw_splittree_panel(
            ax=ax,
            net=pr["net"],
            sp_names=pr["species"],
            sp_clades=sp_clades,
            clade_colors=clade_colors,
            label=pr["label"],
            pd_val=pr["pd"],
            avg_dist=pr["avg_dist"],
            n_fams=pr["n_families"],
        )
        if idx == 0:
            ax.text(-0.02, 1.04, "A", transform=ax.transAxes, fontsize=14, fontweight="bold", va="bottom", ha="left")

    # Shared clade legend across bottom
    legend_handles = [
        Line2D([0], [0], marker="o", color=col, label=cl, markerfacecolor=col,
               markeredgecolor="#111111", markeredgewidth=0.4, markersize=6, lw=1.5)
        for cl, col in clade_colors.items()
    ]
    if legend_handles:
        fig.legend(
            handles=legend_handles,
            loc="lower center",
            ncol=min(6, len(legend_handles)),
            frameon=True,
            facecolor="#ffffff",
            edgecolor="#cbd5e1",
            fontsize=8.5,
            bbox_to_anchor=(0.5, 0.015),
            title="Focal Taxonomic Clades",
            title_fontsize=8.5,
        )

    fig_paths = save_pub_figure(fig, os.path.join(outdir, "Figure_S10A_SplitsTree_3Panel"), dpi=300)

    # Build offline interactive 3-panel HTML
    html_panels = []
    for pr in panel_results:
        net = pr["net"]
        sp_sub = pr["species"]
        nodes_js = []
        links_js = []
        for vid, (vx, vy) in net["internal_coords"].items():
            nodes_js.append({"id": f"i_{vid}", "label": "", "x": round(vx, 5), "y": round(vy, 5), "is_leaf": False})
        for u, v, _sidx, _ew in net["internal_edges"]:
            links_js.append({"s": f"i_{u}", "t": f"i_{v}", "color": "#475569", "is_leaf": False})
        for vid, t_idx, _tw in net["leaf_edges"]:
            sp = sp_sub[t_idx]
            cl = sp_clades.get(sp, "Unclassified")
            col = clade_colors.get(cl, "#1f78b4")
            lx, ly = net["leaf_coords"][t_idx]
            nodes_js.append({
                "id": f"l_{t_idx}",
                "label": sp_display.get(sp, sp),
                "clade": cl,
                "color": col,
                "x": round(lx, 5),
                "y": round(ly, 5),
                "is_leaf": True,
            })
            links_js.append({"s": f"i_{vid}", "t": f"l_{t_idx}", "color": col, "is_leaf": True})

        html_panels.append({
            "key": pr["key"],
            "label": pr["label"],
            "n_species": len(sp_sub),
            "n_families": pr["n_families"],
            "n_splits": pr["n_splits"],
            "pd": pr["pd"],
            "avg_dist": pr["avg_dist"],
            "nodes": nodes_js,
            "links": links_js,
        })

    html_doc = SPLITTREE_3PANEL_HTML.replace("__ECHARTS_JS__", _inline_js_tag(echarts_js, "echarts"))
    html_doc = html_doc.replace("__JSPDF_JS__", _inline_js_tag(jspdf_js, "jspdf"))
    html_doc = html_doc.replace(
        "__DATA__",
        json.dumps({"clade_colors": clade_colors, "panels": html_panels}, ensure_ascii=False),
    )
    html_path = os.path.join(outdir, "splittree.html")
    with open(html_path, "w", encoding="utf-8") as hf:
        hf.write(html_doc)

    return {
        "figures": fig_paths,
        "html": html_path,
        "summary_tsv": summary_tsv,
        "panels": panel_results,
    }


# ===========================================================================
# SKILL 2: Codon Adaptation (Figure S10B + Reviewer 3 Three-Way Domestication)
# ===========================================================================

CODON_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>HGT Temporal Codon Adaptation — Interactive Explorer</title>
__ECHARTS_JS__
<style>
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
         margin: 24px 36px 48px 24px; background: #f8fafc; color: #0f172a; }
  h1 { font-size: 18px; margin: 0 0 6px; }
  .sub { font-size: 12.5px; color: #475569; margin-bottom: 14px; }
  #controls { background: #fff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 10px 14px;
              margin-bottom: 18px; display: flex; flex-wrap: wrap; gap: 16px; align-items: center; }
  #controls label { font-size: 12px; display: flex; align-items: center; gap: 5px; white-space: nowrap; }
  .clr { width: 22px; height: 18px; border: 1px solid #94a3b8; cursor: pointer; padding: 0; }
  #wrap { display: flex; }
  #ylabel { writing-mode: vertical-rl; transform: rotate(180deg); font-size: 14px; font-weight: bold;
            color: #1e293b; margin-right: 14px; display: flex; align-items: center; justify-content: center; }
  #grid { display: grid; grid-template-columns: 1fr 1fr; gap: 18px; flex: 1; }
  .panel { background: #fff; border: 1px solid #cbd5e1; border-radius: 6px; overflow: hidden; }
  .panel .title { font-size: 13px; font-weight: 700; padding: 6px 10px; background: #f1f5f9; border-bottom: 1px solid #e2e8f0; }
</style>
</head>
<body>
  <h1>Figure S10B — Temporal Codon &amp; Sequence Adaptation Relative to Host CORE</h1>
  <div class="sub">Dynamic evolutionary integration timeline ([__XMIN__ Mya, 0 Mya]) across __NSPECIES__ focal genomes.</div>
  <div id="controls">
    <label>Prokaryotic HGT <input type="color" id="c-pr-p" class="clr" value="#3b6fb6"></label>
    <label>Eukaryotic HGT <input type="color" id="c-eu-p" class="clr" value="#2ca25f"></label>
    <label>Node median <input type="color" id="c-med" class="clr" value="#0f172a"></label>
    <label>OLS fit <input type="color" id="c-fit" class="clr" value="#dc2626"></label>
    <label>Point size <input id="ps" type="range" min="1" max="7" step="0.5" value="3"></label>
    <label>Opacity <input id="op" type="range" min="0.05" max="0.9" step="0.05" value="0.32"></label>
    <label>Plot height <input id="ph" type="range" min="180" max="420" step="10" value="250"></label>
  </div>
  <div id="wrap">
    <div id="ylabel">Normalized Index Ratio (HGT / Host CORE Mean)</div>
    <div id="grid"></div>
  </div>
<script>
const DATA = __DATA__;
const INDICES = __INDICES__;
const XMIN = __XMIN__;
const state = { prPoint: '#3b6fb6', euPoint: '#2ca25f', fitColor: '#dc2626', medColor: '#0f172a',
                pointSize: 3, opacity: 0.32, plotHeight: 250 };
const grid = document.getElementById('grid');
const charts = [];

function buildOption(idx, grp) {
  const d = DATA[grp + '_' + idx] || { points: [], n_total: 0, reg: null, medline: [] };
  const pc = grp === 'Pr' ? state.prPoint : state.euPoint;
  const series = [
    { type: 'scatter', data: d.points, symbolSize: state.pointSize, itemStyle: { color: pc, opacity: state.opacity }, silent: true },
    { type: 'line', data: [[XMIN, 1.0], [0, 1.0]], symbol: 'none', lineStyle: { color: '#94a3b8', width: 1, type: 'dashed' }, silent: true }
  ];
  let regText = `n = ${d.n_total}`;
  if (d.reg) {
    series.push({
      type: 'line',
      data: [[XMIN, d.reg.slope * XMIN + d.reg.intercept], [0, d.reg.intercept]],
      symbol: 'none',
      lineStyle: { color: state.fitColor, width: 1.8 },
      z: 8,
      silent: true
    });
    regText = `R\u00B2 = ${d.reg.r2.toFixed(4)}   P = ${d.reg.p.toExponential(2)}   n = ${d.n_total}`;
  }
  if (d.medline && d.medline.length) {
    series.push({
      type: 'line',
      data: d.medline,
      symbol: 'circle',
      symbolSize: 5,
      lineStyle: { color: state.medColor, width: 1.8 },
      itemStyle: { color: state.medColor, borderColor: '#fff', borderWidth: 0.8 },
      z: 10
    });
  }
  return {
    title: { text: regText, left: 10, top: 4, textStyle: { fontSize: 11, color: state.fitColor, fontWeight: 600 } },
    grid: { left: 56, right: 20, top: 32, bottom: 38 },
    xAxis: { type: 'value', name: 'Integration Time (Mya)', nameLocation: 'middle', nameGap: 24,
             min: XMIN, max: 0, splitLine: { show: false } },
    yAxis: { type: 'value', name: 'Ratio (HGT/CORE)', nameLocation: 'middle', nameGap: 40, scale: true },
    series: series,
    tooltip: { trigger: 'item', formatter: p => Array.isArray(p.value) ? `Time: ${p.value[0].toFixed(1)} Mya<br>Median Ratio: ${p.value[1].toFixed(4)}` : '' }
  };
}

INDICES.forEach(idx => {
  ['Pr', 'Eu'].forEach(grp => {
    const panel = document.createElement('div');
    panel.className = 'panel';
    const title = document.createElement('div');
    title.className = 'title';
    title.textContent = `${idx} — ${grp === 'Pr' ? 'Prokaryotic Origin HGT' : 'Eukaryotic Origin HGT'}`;
    panel.appendChild(title);
    const div = document.createElement('div');
    div.style.cssText = `width:100%;height:${state.plotHeight}px;`;
    panel.appendChild(div);
    grid.appendChild(panel);
    const c = echarts.init(div);
    c._idx = idx; c._grp = grp;
    c.setOption(buildOption(idx, grp));
    charts.push(c);
  });
});

function refresh() {
  charts.forEach(c => {
    c.getDom().style.height = state.plotHeight + 'px';
    c.resize();
    c.setOption(buildOption(c._idx, c._grp), true);
  });
}
[['c-pr-p','prPoint'],['c-eu-p','euPoint'],['c-fit','fitColor'],['c-med','medColor']].forEach(([id,k]) => {
  document.getElementById(id).addEventListener('input', e => { state[k] = e.target.value; refresh(); });
});
[['ps','pointSize'],['op','opacity'],['ph','plotHeight']].forEach(([id,k]) => {
  document.getElementById(id).addEventListener('input', e => { state[k] = parseFloat(e.target.value); refresh(); });
});
window.addEventListener('resize', () => charts.forEach(c => c.resize()));
</script>
</body>
</html>
"""


def _select_milestone_nodes(tree, max_age: float, max_milestones: int = 8) -> List[Tuple[str, float, str]]:
    """Dynamically pick well-spaced major evolutionary internal nodes from `tree` across (0, max_age]."""
    if tree is None:
        return []
    candidates = []
    for n in tree.traverse():
        if n.is_leaf():
            continue
        age = float(getattr(n, "age_mya", 0.0))
        sn = getattr(n, "sci_name", "") or ""
        if age <= 5.0 or age > max_age * 1.02 or not sn or sn.isdigit() or sn.lower() == "root":
            continue
        n_leaves = len(n.get_leaves())
        if n_leaves < 2:
            continue
        candidates.append((n_leaves, age, sn))

    # Sort by clade richness, then greedily pick nodes separated by at least 9.5% of max_age
    candidates.sort(key=lambda x: (-x[0], -x[1]))
    chosen: List[Tuple[str, float, int]] = []
    min_gap = max(35.0, max_age * 0.095)
    for n_lf, age, sn in candidates:
        if any(abs(age - c_age) < min_gap for _, c_age, _ in chosen):
            continue
        chosen.append((sn, age, n_lf))
        if len(chosen) >= max_milestones:
            break
    chosen.sort(key=lambda x: -x[1])  # Ancient -> Current
    clade_cols = assign_clade_colors([c[0] for c in chosen])
    return [(sn, age, clade_cols.get(sn, "#2ca25f")) for sn, age, _ in chosen]


def _render_figure_s10b(
    payload: dict,
    indices: Sequence[str],
    max_age: float,
    milestones: List[Tuple[str, float, str]],
    out_base: str,
    n_species: int,
) -> List[str]:
    """Render Figure S10B: 6x2 temporal codon adaptation grid + bottom evolutionary milestone bar."""
    fig = plt.figure(figsize=(11.6, 15.2))
    gs = gridspec.GridSpec(
        len(indices) + 1,
        2,
        figure=fig,
        height_ratios=[1.0] * len(indices) + [0.46],
        hspace=0.34,
        wspace=0.18,
        left=0.095,
        right=0.975,
        top=0.955,
        bottom=0.045,
    )

    grp_meta = {
        "Pr": ("Prokaryotic HGT", "#3b6fb6"),
        "Eu": ("Eukaryotic HGT", "#2ca25f"),
    }
    x_min = -float(max_age)

    for r_idx, idx_name in enumerate(indices):
        for c_idx, grp in enumerate(("Pr", "Eu")):
            ax = fig.add_subplot(gs[r_idx, c_idx])
            key = f"{grp}_{idx_name}"
            d = payload.get(key, {"points": [], "all_x": [], "all_y": [], "n_total": 0, "reg": None, "medline": []})
            grp_title, pt_col = grp_meta[grp]

            ax.axhline(1.0, color="#94a3b8", lw=0.85, ls="--", zorder=1)

            pts = d["points"]
            if pts:
                px = [p[0] for p in pts]
                py = [p[1] for p in pts]
                ax.scatter(px, py, s=5.5, c=pt_col, alpha=0.26, edgecolors="none", rasterized=(len(pts) > 2500), zorder=2)

            # Robust Y-limits (0.5th to 99.5th percentile + 12% margin) so extreme ratios don't flatten trends
            all_y = np.asarray(d["all_y"], dtype=float)
            if all_y.size >= 5:
                y_lo = float(np.percentile(all_y, 0.5))
                y_hi = float(np.percentile(all_y, 99.5))
                if d["medline"]:
                    my = [m[1] for m in d["medline"]]
                    y_lo = min(y_lo, min(my))
                    y_hi = max(y_hi, max(my))
                y_lo = min(y_lo, 0.92)
                y_hi = max(y_hi, 1.08)
                span = max(y_hi - y_lo, 0.15)
                ax.set_ylim(max(0.0, y_lo - 0.10 * span), y_hi + 0.24 * span)

            # Per-node median trajectory
            if d["medline"]:
                mx = [m[0] for m in d["medline"]]
                my = [m[1] for m in d["medline"]]
                ax.plot(mx, my, color="#0f172a", lw=1.25, zorder=5, label="Node median")
                ax.scatter(mx, my, s=14, facecolor="#0f172a", edgecolor="#ffffff", linewidth=0.45, zorder=6)

            # OLS linear fit on full un-subsampled genes
            reg = d["reg"]
            if reg is not None:
                xs_line = np.array([x_min, 0.0])
                ys_line = reg["slope"] * xs_line + reg["intercept"]
                ax.plot(xs_line, ys_line, color="#dc2626", lw=1.5, ls="-", zorder=7)
                sign = "+" if reg["intercept"] >= 0 else "-"
                eq_str = (
                    f"Y = {reg['slope']:.2e} X {sign} {abs(reg['intercept']):.3f}\n"
                    f"$R^2$ = {reg['r2']:.4f}, {_fmt_p_clause(reg['p'])} (n = {d['n_total']:,})"
                )
                ax.text(
                    0.025, 0.94, eq_str,
                    transform=ax.transAxes, ha="left", va="top",
                    fontsize=7.1, color="#991b1b", linespacing=1.25,
                    bbox={"boxstyle": "round,pad=0.18", "facecolor": "#ffffff", "edgecolor": "#fecaca", "lw": 0.45, "alpha": 0.88},
                    zorder=9,
                )
            else:
                ax.text(0.03, 0.90, f"n = {d['n_total']:,} (insufficient points)", transform=ax.transAxes,
                        ha="left", va="top", fontsize=7.2, color="#64748b")

            ax.set_xlim(x_min * 1.02, max_age * 0.025)
            ax.set_title(f"{idx_name} — {grp_title}", fontsize=8.8, fontweight="bold", pad=4, color="#0f172a")
            if c_idx == 0:
                ax.set_ylabel(f"{idx_name}\nRatio (HGT/CORE)", fontsize=7.8)
            if r_idx == len(indices) - 1:
                ax.set_xlabel("Integration Time (Mya)", fontsize=8.0)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

    # Shared super-ylabel on left margin
    fig.text(
        0.022, 0.53,
        f"Normalized Codon & Sequence Adaptation Ratio (HGT / Host CORE Mean; {n_species} Species)",
        rotation=90, va="center", ha="center", fontsize=10.0, fontweight="bold", color="#0f172a",
    )
    fig.text(0.022, 0.972, "B", fontsize=14, fontweight="bold", color="#0f172a")

    # Bottom row: Evolutionary milestone timeline bar spanning both columns
    ax_tl = fig.add_subplot(gs[len(indices), :])
    ax_tl.set_xlim(x_min * 1.02, max_age * 0.025)
    ax_tl.set_ylim(-1.15, 1.55)
    ax_tl.axis("off")

    # Main geological time arrow from Ancient (-max_age) to Current (0)
    ax_tl.annotate(
        "", xy=(0.0, 0.0), xytext=(x_min, 0.0),
        arrowprops={"arrowstyle": "-|>,head_width=0.35,head_length=0.6", "lw": 1.6, "color": "#334155"},
    )
    # Regular tick marks every nice interval
    step_mya = 500.0 if max_age > 1800 else (250.0 if max_age > 900 else 100.0)
    t_val = 0.0
    while t_val <= max_age:
        tx = -t_val
        ax_tl.plot([tx, tx], [-0.14, 0.14], color="#334155", lw=0.9)
        ax_tl.text(tx, -0.34, f"{int(-t_val)}" if t_val > 0 else "0 Mya", ha="center", va="top", fontsize=7.2, color="#475569")
        t_val += step_mya

    ax_tl.text(x_min, -0.82, "Ancient", ha="left", va="center", fontsize=8.2, fontweight="bold",
               color="#334155", bbox={"boxstyle": "round,pad=0.2", "facecolor": "#e2e8f0", "edgecolor": "none"})
    ax_tl.text(0.0, -0.82, "Current", ha="right", va="center", fontsize=8.2, fontweight="bold",
               color="#334155", bbox={"boxstyle": "round,pad=0.2", "facecolor": "#dcfce7", "edgecolor": "none"})

    # Plot 3-tier staggered milestone nodes along the timeline for zero box overlap
    tiers = (0.42, 0.86, 1.28)
    for m_i, (sn, age, col) in enumerate(milestones):
        mx = -float(age)
        tier_y = tiers[m_i % len(tiers)]
        ax_tl.plot([mx, mx], [0.0, tier_y - 0.10], color=col, lw=0.9, ls=":", zorder=3)
        ax_tl.scatter([mx], [0.0], s=36, color=col, edgecolor="#ffffff", linewidth=0.7, zorder=5)
        ax_tl.text(
            mx, tier_y, f"{sn} ({int(round(age))} Ma)",
            ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=col,
            bbox={"boxstyle": "round,pad=0.15", "facecolor": "#ffffff", "edgecolor": col, "lw": 0.5, "alpha": 0.94},
        )

    return save_pub_figure(fig, out_base, dpi=300)


def _render_figure_r3_threeway(
    groups_data: Dict[str, Dict[str, List[float]]],
    age_split_mya: float,
    out_base: str,
    stats_tsv_path: str,
    seed: int = 42,
) -> List[str]:
    """Render Reviewer 3 dedicated 4-group domestication panel (Figure_R3_ThreeWay_Domestication)."""
    rng = np.random.default_rng(seed)

    group_defs = [
        ("CORE", "Host CORE", "#2b5c8f"),
        ("Ancient_HGT", f"Ancient HGT\n(>{int(age_split_mya)} Mya)", "#2ca25f"),
        ("Recent_HGT", f"Recent HGT\n(\u2264{int(age_split_mya)} Mya)", "#e67e22"),
        ("Donor_Homologs", "Donor Homologs", "#c0392b"),
    ]
    panel_specs = [
        ("L_aa", "A", "Protein Length (L_aa, aa)", "Amino acid residues"),
        ("GC3s", "B", "Synonymous 3rd-Codon GC (GC3s)", "GC3s fraction"),
        ("Nc", "C", "Effective Number of Codons (Nc)", "Effective codon number (Nc)"),
        ("GRAVY", "D", "Hydropathicity (GRAVY Score)", "GRAVY index"),
        ("Aromo", "E", "Aromaticity (Phe+Trp+Tyr)", "Aromatic AA fraction"),
        ("comp_dist", "F", "Codon & Compositional Distance to Host CORE", "Euclidean distance to Host CORE"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.8))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.90, bottom=0.09, wspace=0.25, hspace=0.34)
    axes_flat = axes.flatten()

    stat_rows = []
    bracket_pairs = [
        (0, 1),  # CORE vs Ancient HGT
        (1, 2),  # Ancient HGT vs Recent HGT
        (2, 3),  # Recent HGT vs Donor MSMH_OUT
        (0, 3),  # Overarching CORE vs Donor MSMH_OUT
    ]

    for p_idx, (m_key, p_let, p_title, y_lbl) in enumerate(panel_specs):
        ax = axes_flat[p_idx]
        vals_list = []
        colors = []
        x_Tick_lbls = []
        positions = []

        for g_i, (g_key, g_lbl, g_col) in enumerate(group_defs):
            arr = np.asarray(groups_data.get(g_key, {}).get(m_key, []), dtype=float)
            arr = arr[np.isfinite(arr)]
            vals_list.append(arr)
            colors.append(g_col)
            positions.append(g_i)
            x_Tick_lbls.append(f"{g_lbl}\n(n={arr.size:,})")

        non_empty = [a for a in vals_list if a.size > 0]
        if not non_empty:
            ax.axis("off")
            continue

        # Compute robust display bounds (1st..99th percentile across groups) for clean violin/bracket scaling
        concat_all = np.concatenate(non_empty)
        q01 = float(np.percentile(concat_all, 0.8))
        q99 = float(np.percentile(concat_all, 98.8))
        span = max(q99 - q01, 1e-4)
        clip_lo = q01 - 0.12 * span
        if m_key in ("L_aa", "GC3s", "Nc", "GARP_frac", "FYMINK_frac", "Aromo", "comp_dist"):
            clip_lo = max(0.0, clip_lo)
        clip_hi = q99 + 0.10 * span

        medians_x, medians_y = [], []
        for g_i, arr in enumerate(vals_list):
            if arr.size == 0:
                continue
            col = colors[g_i]
            clipped = arr[(arr >= clip_lo) & (arr <= clip_hi)]
            if clipped.size < 4:
                clipped = arr

            # Right-half violin density
            if clipped.size >= 5 and np.ptp(clipped) > 0:
                vp = ax.violinplot([clipped], positions=[g_i], widths=0.62, showmeans=False, showextrema=False, showmedians=False)
                for body in vp["bodies"]:
                    m_path = body.get_paths()[0]
                    verts = m_path.vertices
                    verts[:, 0] = np.maximum(verts[:, 0], g_i)  # Right-sided half-violin
                    body.set_facecolor(col)
                    body.set_edgecolor(col)
                    body.set_linewidth(0.7)
                    body.set_alpha(0.36)

            # Subsampled jittered points on left side of center
            sub = clipped if clipped.size <= 320 else rng.choice(clipped, size=320, replace=False)
            jx = g_i - rng.uniform(0.05, 0.24, size=sub.size)
            ax.scatter(jx, sub, s=4.5, color=col, alpha=0.22, edgecolors="none", rasterized=True, zorder=2)

            # Clean narrow IQR boxplot at center
            bp = ax.boxplot(
                [arr], positions=[g_i], widths=0.18, patch_artist=True,
                showfliers=False, manage_ticks=False, zorder=4,
            )
            bp["boxes"][0].set_facecolor(col)
            bp["boxes"][0].set_edgecolor("#0f172a")
            bp["boxes"][0].set_linewidth(0.8)
            bp["boxes"][0].set_alpha(0.82)
            for elem in ("whiskers", "caps"):
                for item in bp[elem]:
                    item.set_color("#1e293b")
                    item.set_linewidth(0.75)
            bp["medians"][0].set_color("#ffffff")
            bp["medians"][0].set_linewidth(1.4)

            med_v = float(np.median(arr))
            mean_v = float(np.mean(arr))
            q25, q75 = np.percentile(arr, [25, 75])
            medians_x.append(g_i)
            medians_y.append(med_v)
            ax.scatter([g_i], [med_v], s=22, marker="D", facecolor="#ffffff", edgecolor="#0f172a", linewidth=0.8, zorder=6)

            stat_rows.append({
                "metric": m_key,
                "group": group_defs[g_i][0],
                "n": int(arr.size),
                "mean": f"{mean_v:.6f}",
                "median": f"{med_v:.6f}",
                "iqr_25": f"{q25:.6f}",
                "iqr_75": f"{q75:.6f}",
                "comparison": "descriptive",
                "u_stat": "NA",
                "p_two_sided": "NA",
            })

        # Connect group medians with subtle trajectory dashed line
        if len(medians_x) >= 2:
            ax.plot(medians_x, medians_y, color="#0f172a", lw=1.0, ls="--", alpha=0.65, zorder=5)

        # Pairwise two-sided Mann-Whitney U significance brackets on FULL unclipped arrays
        base_top = clip_hi
        tier_step = span * 0.105
        tier_idx = 0
        for i1, i2 in bracket_pairs:
            a1, a2 = vals_list[i1], vals_list[i2]
            if a1.size < 3 or a2.size < 3:
                continue
            try:
                u_stat, p_val = scipy_stats.mannwhitneyu(a1, a2, alternative="two-sided")
            except ValueError:
                continue
            stat_rows.append({
                "metric": m_key,
                "group": f"{group_defs[i1][0]}_vs_{group_defs[i2][0]}",
                "n": f"{a1.size}_vs_{a2.size}",
                "mean": "NA",
                "median": "NA",
                "iqr_25": "NA",
                "iqr_75": "NA",
                "comparison": "MannWhitneyU_two_sided",
                "u_stat": f"{u_stat:.2f}",
                "p_two_sided": f"{p_val:.4e}",
            })
            by = base_top + tier_idx * tier_step
            h_tick = span * 0.022
            ax.plot([i1, i1, i2, i2], [by - h_tick, by, by, by - h_tick], color="#334155", lw=0.75, zorder=7)
            lbl_p = f"{_fmt_p_clause(p_val, compact=True)} ({_p_stars(p_val)})"
            ax.text(0.5 * (i1 + i2), by + span * 0.008, lbl_p, ha="center", va="bottom",
                    fontsize=6.8, color="#0f172a", fontweight=("bold" if p_val < 0.05 else "normal"))
            tier_idx += 1

        ax.set_ylim(clip_lo, base_top + max(1, tier_idx) * tier_step + span * 0.06)
        ax.set_xlim(-0.48, len(group_defs) - 0.35)
        ax.set_xticks(positions)
        ax.set_xticklabels(x_Tick_lbls, fontsize=7.3)
        ax.set_ylabel(y_lbl, fontsize=8.2)
        ax.set_title(p_title, fontsize=9.5, fontweight="bold", loc="left", pad=6, color="#0f172a")
        ax.text(-0.11, 1.04, p_let, transform=ax.transAxes, fontsize=12.5, fontweight="bold", color="#0f172a")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        "Three-Way Codon & Sequence Domestication Trajectory: Host CORE vs. Ancient/Recent HGT vs. Donor Homologs",
        fontsize=11.5, fontweight="bold", y=0.965, color="#0f172a",
    )

    with open(stats_tsv_path, "w", encoding="utf-8", newline="") as sf:
        fields = ["metric", "group", "n", "mean", "median", "iqr_25", "iqr_75", "comparison", "u_stat", "p_two_sided"]
        writer = csv.DictWriter(sf, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in stat_rows:
            writer.writerow(r)

    return save_pub_figure(fig, out_base, dpi=300)


def run_skill_codonadaptation(
    ds,
    tax,
    outdir: str,
    feature_table: Optional[str] = None,
    max_points: int = 8000,
    seed: int = 42,
    receptor_mode: str = "strict",
    echarts_js: str = DEFAULT_ECHARTS_JS,
) -> dict:
    """Reproduce upgraded Figure S10B + Reviewer 3 Three-Way Domestication validation figure."""
    apply_pub_style()
    os.makedirs(outdir, exist_ok=True)
    random.seed(seed)
    np.random.seed(seed)

    feat_bundle = load_gene_features(ds, feature_table=feature_table)
    by_sp_gene = feat_bundle["by_sp_gene"]
    by_bare_acc = feat_bundle["by_bare_acc"]
    donor_rows = feat_bundle["donor_rows"]
    donor_hog_medlen = feat_bundle["donor_hog_medlen"]

    sp_tree, resolve_rtime, _ = _build_node_age_resolver(ds, tax)
    canon_rec = _canonical_receptor_records_by_species(ds, tax=tax, receptor_mode=receptor_mode)
    sp_clade_map = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in ds.species_list}

    # 1) Per-species Host CORE means & uniform 4D protein compositional centroids
    # Using the exact same 4D standardized Euclidean distance ||(v - mu_CORE(host_sp)) / sd_CORE||_2 across ALL 4 groups
    # ensures 100% mathematical apples-to-apples comparability between Host CORE, HGT, and Donor Homologs (MSMH_OUT)!
    sp_core_means: Dict[str, Dict[str, float]] = defaultdict(dict)
    codon_comp_keys = ["GC3s", "Nc", "GRAVY", "Aromo"]
    aa_comp_keys = ["GARP_frac", "FYMINK_frac", "GRAVY", "Aromo"]
    sp_core_codon_vecs: Dict[str, np.ndarray] = {}
    sp_core_aa_vecs: Dict[str, np.ndarray] = {}
    all_core_codon_rows = []
    all_core_aa_rows = []

    core_rows_by_sp: Dict[str, List[dict]] = defaultdict(list)
    for (sp, _sn), fdict in by_sp_gene.items():
        if fdict.get("gene_type") == "core":
            core_rows_by_sp[sp].append(fdict)

    for sp, rows in core_rows_by_sp.items():
        for idx_name in CODON_INDICES:
            vals = [r[idx_name] for r in rows if idx_name in r and r[idx_name] > 0]
            if vals:
                sp_core_means[sp][idx_name] = float(statistics.mean(vals))
        cvecs_cod, cvecs_aa = [], []
        for r in rows:
            if all(k in r for k in codon_comp_keys):
                v = [r[k] for k in codon_comp_keys]
                cvecs_cod.append(v)
                all_core_codon_rows.append(v)
            if all(k in r for k in aa_comp_keys):
                va = [r[k] for k in aa_comp_keys]
                cvecs_aa.append(va)
                all_core_aa_rows.append(va)
        if cvecs_cod:
            sp_core_codon_vecs[sp] = np.mean(cvecs_cod, axis=0)
        if cvecs_aa:
            sp_core_aa_vecs[sp] = np.mean(cvecs_aa, axis=0)

    codon_sd = np.std(all_core_codon_rows, axis=0) + 1e-6 if all_core_codon_rows else np.ones(len(codon_comp_keys))
    global_codon_mu = np.mean(all_core_codon_rows, axis=0) if all_core_codon_rows else np.zeros(len(codon_comp_keys))
    aa_sd = np.std(all_core_aa_rows, axis=0) + 1e-6 if all_core_aa_rows else np.ones(len(aa_comp_keys))
    global_aa_mu = np.mean(all_core_aa_rows, axis=0) if all_core_aa_rows else np.zeros(len(aa_comp_keys))

    def _comp_dist_to_host(fdict: dict, host_sp: str) -> Optional[float]:
        if all(k in fdict for k in codon_comp_keys) and all_core_codon_rows:
            mu = sp_core_codon_vecs.get(host_sp, global_codon_mu)
            vec = np.array([fdict[k] for k in codon_comp_keys], dtype=float)
            return float(np.linalg.norm((vec - mu) / codon_sd))
        if all(k in fdict for k in aa_comp_keys) and all_core_aa_rows:
            mu = sp_core_aa_vecs.get(host_sp, global_aa_mu)
            vec = np.array([fdict[k] for k in aa_comp_keys], dtype=float)
            return float(np.linalg.norm((vec - mu) / aa_sd))
        if "aa_dist_to_core" in fdict:
            return float(fdict["aa_dist_to_core"])
        if "rscu_dist" in fdict:
            return float(fdict["rscu_dist"])
        return None

    # 2) Collect temporal normalized ratios per ReceptorNode for Figure S10B + 4-group vectors for Figure R3
    data_by_node: Dict[str, Dict[str, Dict[str, List[float]]]] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    node_rtime: Dict[str, float] = {}
    observed_rtimes: List[float] = []

    threeway_metrics = ["L_aa", "GC", "GC3s", "Nc", "CAI", "Fop", "GRAVY", "Aromo"]
    groups_r3: Dict[str, Dict[str, List[float]]] = {
        g: defaultdict(list) for g in ("CORE", "Ancient_HGT", "Recent_HGT", "Donor_Homologs")
    }

    # Populate Host CORE group for R3
    for sp, rows in core_rows_by_sp.items():
        for r in rows:
            for m in threeway_metrics:
                if m in r:
                    groups_r3["CORE"][m].append(float(r[m]))
            cd = _comp_dist_to_host(r, sp)
            if cd is not None:
                groups_r3["CORE"]["comp_dist"].append(cd)

    # First pass over canonical HGT records to determine dynamic max_age & age split threshold
    resolved_hgt_items = []
    for sp in ds.species_list:
        for sn, rec in canon_rec.get(sp, {}).items():
            bare_sn = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sn)
            fdict = by_sp_gene.get((sp, bare_sn)) or by_sp_gene.get((sp, sn))
            rt = resolve_rtime(rec)
            if rt is not None:
                observed_rtimes.append(rt)
            resolved_hgt_items.append((sp, sn, rec, fdict, rt))

    max_obs_age = max(observed_rtimes) if observed_rtimes else 1500.0
    # Clean dynamic X-axis ceiling without any hardcoded 1500 Mya truncation!
    nice_step = 100.0 if max_obs_age <= 1200 else 200.0
    max_age = max(100.0, math.ceil((max_obs_age * 1.03) / nice_step) * nice_step)

    # Adaptive Ancient vs Recent threshold: default 300 Mya (per Reviewer 3 spec), or median if whole clade < 300 Mya
    age_split = 300.0 if max_obs_age > 300.0 else max(10.0, round(max_obs_age * 0.4, 1))

    # Populate explicit donor_homolog rows if present in feature_table / mmsh_features.tsv / MMSH_codon_features.tsv
    has_explicit_donors = len(donor_rows) >= 20
    seen_donor_keys: Set[Tuple[str, str]] = set()
    for drow in donor_rows:
        dsp = drow.get("species", "")
        dsn = drow.get("shortname", "")
        dmm = drow.get("mmsh_name") or dsn
        seen_donor_keys.add((dsp, str(dmm)))
        for m in threeway_metrics:
            if m in drow:
                groups_r3["Donor_Homologs"][m].append(float(drow[m]))
        cd = _comp_dist_to_host(drow, dsp)
        if cd is not None:
            groups_r3["Donor_Homologs"]["comp_dist"].append(cd)

    # Second pass: populate S10B ratios & R3 HGT + Donor homolog features
    for sp, sn, rec, fdict, rt in resolved_hgt_items:
        grp_dom = _donor_domain_group(tax, rec)
        rnode = (rec.get("receptor_node") or f"sp_{sp}").strip()
        if rt is not None and fdict is not None and grp_dom in ("Pr", "Eu"):
            node_rtime.setdefault(rnode, rt)
            c_means = sp_core_means.get(sp, {})
            for idx_name in CODON_INDICES:
                if idx_name in fdict and c_means.get(idx_name, 0.0) > 0:
                    ratio = float(fdict[idx_name]) / c_means[idx_name]
                    if math.isfinite(ratio) and ratio > 0:
                        data_by_node[grp_dom][idx_name][rnode].append(ratio)

        # Populate Ancient vs Recent HGT for Figure R3
        if fdict is not None:
            r3_bucket = "Ancient_HGT" if (rt is not None and rt > age_split) else "Recent_HGT"
            for m in threeway_metrics:
                if m in fdict:
                    groups_r3[r3_bucket][m].append(float(fdict[m]))
            cd_h = _comp_dist_to_host(fdict, sp)
            if cd_h is not None:
                groups_r3[r3_bucket]["comp_dist"].append(cd_h)

        # Match donor homologs against feature table (cross-clade when explicit donor_rows exist) + hog.tsv external L_aa
        matched_full_donor = False
        mmsh_str = rec.get("msmh_out") or ""
        for tok in mmsh_str.split(","):
            tok = tok.strip()
            if not tok:
                continue
            cand_sn = derive_shortname(tok)
            cand_bare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", cand_sn)
            hit = by_bare_acc.get(cand_bare) or by_bare_acc.get(cand_sn)
            if hit is not None:
                donor_sp, donor_fdict = hit
                if donor_sp != sp and (sp, cand_bare) not in seen_donor_keys:
                    if has_explicit_donors and sp_clade_map.get(donor_sp) == sp_clade_map.get(sp):
                        continue
                    seen_donor_keys.add((sp, cand_bare))
                    matched_full_donor = True
                    for m in threeway_metrics:
                        if m in donor_fdict:
                            groups_r3["Donor_Homologs"][m].append(float(donor_fdict[m]))
                    cd_d = _comp_dist_to_host(donor_fdict, sp)
                    if cd_d is not None:
                        groups_r3["Donor_Homologs"]["comp_dist"].append(cd_d)
        if not matched_full_donor and sn in donor_hog_medlen and (sp, f"hog_{sn}") not in seen_donor_keys:
            seen_donor_keys.add((sp, f"hog_{sn}"))
            groups_r3["Donor_Homologs"]["L_aa"].append(float(donor_hog_medlen[sn]))

    # Build payload & regression summary for Figure S10B
    active_indices = [ix for ix in CODON_INDICES if ix in feat_bundle["available_cols"]] or ["L_aa"]
    payload = {}
    html_payload = {}
    reg_tsv_rows = []
    rng_sub = np.random.default_rng(seed)

    for grp in ("Pr", "Eu"):
        for ix in active_indices:
            key = f"{grp}_{ix}"
            nodes = data_by_node[grp][ix]
            all_pts = []
            for rnode, ratios in sorted(nodes.items()):
                t = -float(node_rtime[rnode])
                for r in ratios:
                    all_pts.append([round(t, 3), round(float(r), 5)])
            n_total = len(all_pts)
            all_x = [p[0] for p in all_pts]
            all_y = [p[1] for p in all_pts]

            if n_total > max_points:
                sel_idx = sorted(int(k) for k in rng_sub.choice(n_total, size=max_points, replace=False))
                sub_pts = [all_pts[k] for k in sel_idx]
            else:
                sub_pts = list(all_pts)

            reg = None
            if n_total >= 3 and len(set(all_x)) >= 2:
                lr = scipy_stats.linregress(all_x, all_y)
                reg = {
                    "slope": float(lr.slope),
                    "intercept": float(lr.intercept),
                    "r": float(lr.rvalue),
                    "r2": float(lr.rvalue ** 2),
                    "p": float(lr.pvalue),
                }
            # Node median line (nodes with >=3 genes; >=5 when total > 500)
            min_node_n = 5 if n_total >= 500 else 2
            medline_by_t = defaultdict(list)
            for rnode, ratios in nodes.items():
                if len(ratios) >= min_node_n:
                    medline_by_t[round(-float(node_rtime[rnode]), 2)].extend(ratios)
            medline = sorted(
                [[t_k, round(float(statistics.median(rs)), 5)] for t_k, rs in medline_by_t.items()],
                key=lambda p: p[0],
            )

            payload[key] = {
                "points": sub_pts,
                "all_x": all_x,
                "all_y": all_y,
                "n_total": n_total,
                "reg": reg,
                "medline": medline,
            }
            html_payload[key] = {
                "points": sub_pts,
                "n_total": n_total,
                "reg": reg,
                "medline": medline,
            }
            reg_tsv_rows.append({
                "index": ix,
                "donor_group": "Prokaryotic_HGT" if grp == "Pr" else "Eukaryotic_HGT",
                "n_genes": n_total,
                "n_nodes": len(nodes),
                "slope": f"{reg['slope']:.6e}" if reg else "NA",
                "intercept": f"{reg['intercept']:.6f}" if reg else "NA",
                "r": f"{reg['r']:.6f}" if reg else "NA",
                "r_squared": f"{reg['r2']:.6f}" if reg else "NA",
                "p_value": f"{reg['p']:.4e}" if reg else "NA",
            })
            print(f"  [codonadaptation] {ix:5s}-{grp}: n={n_total:5d} genes across {len(nodes):2d} nodes"
                  + (f" (R2={reg['r2']:.4f}, P={reg['p']:.2e})" if reg else ""))

    reg_tsv = os.path.join(outdir, "codon_adaptation_regression_summary.tsv")
    with open(reg_tsv, "w", encoding="utf-8", newline="") as rf:
        writer = csv.DictWriter(
            rf,
            fieldnames=["index", "donor_group", "n_genes", "n_nodes", "slope", "intercept", "r", "r_squared", "p_value"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for r in reg_tsv_rows:
            writer.writerow(r)

    milestones = _select_milestone_nodes(sp_tree, max_age=max_age, max_milestones=8)
    s10b_paths = _render_figure_s10b(
        payload=payload,
        indices=active_indices,
        max_age=max_age,
        milestones=milestones,
        out_base=os.path.join(outdir, "Figure_S10B_Codon_Adaptation"),
        n_species=len(ds.species_list),
    )

    # Interactive HTML for Figure S10B
    html_str = CODON_HTML_TEMPLATE.replace("__ECHARTS_JS__", _inline_js_tag(echarts_js, "echarts"))
    html_str = html_str.replace("__DATA__", json.dumps(html_payload, ensure_ascii=False))
    html_str = html_str.replace("__INDICES__", json.dumps(active_indices, ensure_ascii=False))
    html_str = html_str.replace("__XMIN__", str(int(-max_age)))
    html_str = html_str.replace("__NSPECIES__", str(len(ds.species_list)))
    html_path = os.path.join(outdir, "codonadaptation.html")
    with open(html_path, "w", encoding="utf-8") as hf:
        hf.write(html_str)

    # Reviewer 3 Three-Way Domestication flagship figure
    r3_stats_tsv = os.path.join(outdir, "threeway_domestication_stats.tsv")
    r3_paths = _render_figure_r3_threeway(
        groups_data=groups_r3,
        age_split_mya=age_split,
        out_base=os.path.join(outdir, "Figure_R3_ThreeWay_Domestication"),
        stats_tsv_path=r3_stats_tsv,
        seed=seed,
    )

    return {
        "figures_s10b": s10b_paths,
        "figures_r3": r3_paths,
        "html": html_path,
        "regression_tsv": reg_tsv,
        "threeway_stats_tsv": r3_stats_tsv,
        "max_age_mya": max_age,
    }


# ===========================================================================
# SKILL 3: Gene Structure, Flanking TE/Virus & Transcriptome Expression
# ===========================================================================

def _draw_half_box(ax, vals: np.ndarray, x_center: float, side: str, color: str, width: float = 0.16):
    """Draw clean outward-facing half-boxplot + whisker on left ('left') or right ('right') of paired dots."""
    if vals.size < 3:
        return
    q25, med, q75 = np.percentile(vals, [25, 50, 75])
    iqr = q75 - q25
    lo_w = float(np.min(vals[vals >= q25 - 1.5 * iqr])) if np.any(vals >= q25 - 1.5 * iqr) else float(np.min(vals))
    hi_w = float(np.max(vals[vals <= q75 + 1.5 * iqr])) if np.any(vals <= q75 + 1.5 * iqr) else float(np.max(vals))

    if side == "left":
        x0, x1 = x_center - width, x_center
        xw = x_center - 0.5 * width
    else:
        x0, x1 = x_center, x_center + width
        xw = x_center + 0.5 * width

    ax.plot([xw, xw], [lo_w, q25], color=color, lw=0.85, zorder=4)
    ax.plot([xw, xw], [q75, hi_w], color=color, lw=0.85, zorder=4)
    ax.plot([x0 + 0.2 * width, x1 - 0.2 * width], [lo_w, lo_w], color=color, lw=0.85, zorder=4)
    ax.plot([x0 + 0.2 * width, x1 - 0.2 * width], [hi_w, hi_w], color=color, lw=0.85, zorder=4)
    rect = Rectangle((x0, q25), x1 - x0, max(q75 - q25, 1e-6), facecolor=color, edgecolor=color, alpha=0.22, lw=1.0, zorder=4)
    ax.add_patch(rect)
    ax.plot([x0, x1], [med, med], color=color, lw=1.6, zorder=5)


def _render_figure_s11_paired(
    ds,
    by_sp_gene: Dict[Tuple[str, str], dict],
    outdir: str,
) -> Tuple[List[str], str, str, Dict[str, Tuple[float, float, float, float]]]:
    """Render Figure_S11_GC_and_Length_Paired.{pdf,svg,png} + paired species means & Wilcoxon TSVs."""
    gc_specs = [
        ("CDS", "CDS_GC"),
        ("EXON", "EXON_GC"),
        ("GENE", "GENE_GC"),
        ("INTRON", "INTRON_GC"),
        ("TSSUP", "TSSUP_GC"),
        ("TSSDOWN", "TSSDOWN_GC"),
    ]
    has_tss_len = any("TSSUP_Len" in d for d in by_sp_gene.values()) and any("TSSDOWN_Len" in d for d in by_sp_gene.values())
    if has_tss_len:
        len_specs = [
            ("CDS", "CDS_Len"),
            ("EXON", "EXON_Len"),
            ("GENE", "GENE_Len"),
            ("INTRON", "INTRON_Len"),
            ("TSSUP", "TSSUP_Len"),
            ("TSSDOWN", "TSSDOWN_Len"),
        ]
    else:
        len_specs = [
            ("CDS", "CDS_Len"),
            ("EXON", "EXON_Len"),
            ("GENE", "GENE_Len"),
            ("INTRON", "INTRON_Len"),
            ("SINGLE EXON", "SingleExon_Len"),
            ("EXON COUNT", "ExonCount"),
        ]

    # Aggregate per-species means for CORE and HGT
    sp_bucket_vals: Dict[str, Dict[str, Dict[str, List[float]]]] = defaultdict(
        lambda: {"core": defaultdict(list), "hgt": defaultdict(list)}
    )
    all_keys = {k for _, k in gc_specs + len_specs}
    for (sp, _sn), fdict in by_sp_gene.items():
        gt = fdict.get("gene_type")
        if gt not in ("core", "hgt"):
            continue
        for k in all_keys:
            if k in fdict and math.isfinite(fdict[k]):
                # Exclude zero intron length on intronless genes when computing mean intron length
                if k == "INTRON_Len" and fdict[k] <= 0:
                    continue
                sp_bucket_vals[sp][gt][k].append(float(fdict[k]))

    paired_means: Dict[str, List[Tuple[str, float, float]]] = defaultdict(list)
    sp_summary_itol: Dict[str, Tuple[float, float, float, float]] = {}

    paired_tsv = os.path.join(outdir, "species_gc_length_paired_means.tsv")
    with open(paired_tsv, "w", encoding="utf-8") as pf:
        cols_order = [k for _, k in gc_specs + len_specs]
        hdr_cols = ["species"] + [f"{k}_{gt}" for k in cols_order for gt in ("CORE", "HGT")]
        pf.write("\t".join(hdr_cols) + "\n")
        for sp in ds.species_list:
            b = sp_bucket_vals.get(sp)
            if not b:
                continue
            row_out = [sp]
            for k in cols_order:
                c_vs = b["core"].get(k, [])
                h_vs = b["hgt"].get(k, [])
                cm = float(statistics.mean(c_vs)) if c_vs else None
                hm = float(statistics.mean(h_vs)) if h_vs else None
                row_out.append(f"{cm:.6f}" if cm is not None else "NA")
                row_out.append(f"{hm:.6f}" if hm is not None else "NA")
                if cm is not None and hm is not None:
                    paired_means[k].append((sp, cm, hm))
            pf.write("\t".join(row_out) + "\n")

            c_cds_gc = statistics.mean(b["core"]["CDS_GC"]) if b["core"]["CDS_GC"] else 0.0
            h_cds_gc = statistics.mean(b["hgt"]["CDS_GC"]) if b["hgt"]["CDS_GC"] else 0.0
            c_cds_ln = statistics.mean(b["core"]["CDS_Len"]) if b["core"]["CDS_Len"] else 0.0
            h_cds_ln = statistics.mean(b["hgt"]["CDS_Len"]) if b["hgt"]["CDS_Len"] else 0.0
            sp_summary_itol[sp] = (c_cds_gc, h_cds_gc, c_cds_ln, h_cds_ln)

    # Render Figure S11: Left 3x2 (GC ratio) | Right 3x2 (Length / Structure)
    fig = plt.figure(figsize=(13.2, 8.6))
    outer = gridspec.GridSpec(1, 2, figure=fig, wspace=0.18, left=0.065, right=0.98, top=0.92, bottom=0.07)
    gs_left = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=outer[0], hspace=0.34, wspace=0.24)
    gs_right = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=outer[1], hspace=0.34, wspace=0.28)

    core_col = "#b91c1c"
    hgt_col = "#2563eb"
    wilcoxon_rows = []

    def _populate_block(gs_sub, specs, block_name):
        for idx, (strip_lbl, k) in enumerate(specs):
            ax = fig.add_subplot(gs_sub[idx // 2, idx % 2])
            pairs = paired_means.get(k, [])
            if pairs:
                c_arr = np.array([p[1] for p in pairs], dtype=float)
                h_arr = np.array([p[2] for p in pairs], dtype=float)
                segs = [[(0.0, c_v), (1.0, h_v)] for c_v, h_v in zip(c_arr, h_arr)]
                ax.add_collection(LineCollection(segs, colors="#64748b", linewidths=0.55, alpha=0.36, zorder=2))
                ax.scatter(np.zeros_like(c_arr), c_arr, s=11, color=core_col, alpha=0.72, edgecolors="none", zorder=3)
                ax.scatter(np.ones_like(h_arr), h_arr, s=11, color=hgt_col, alpha=0.72, edgecolors="none", zorder=3)

                _draw_half_box(ax, c_arr, x_center=-0.08, side="left", color=core_col, width=0.18)
                _draw_half_box(ax, h_arr, x_center=1.08, side="right", color=hgt_col, width=0.18)

                p_val = None
                stat_w = None
                diffs = c_arr - h_arr
                if np.count_nonzero(np.abs(diffs) > 1e-12) >= 3:
                    try:
                        res = scipy_stats.wilcoxon(c_arr, h_arr, alternative="two-sided")
                        stat_w, p_val = float(res.statistic), float(res.pvalue)
                    except ValueError:
                        pass

                all_v = np.concatenate([c_arr, h_arr])
                ylo, yhi = float(np.min(all_v)), float(np.max(all_v))
                yspan = max(yhi - ylo, 1e-4)
                ax.set_ylim(ylo - 0.08 * yspan, yhi + 0.22 * yspan)

                p_txt = f"Wilcoxon {_fmt_p_clause(p_val)} ({_p_stars(p_val)}), n = {len(pairs)}"
                ax.text(0.5, 0.94, p_txt, transform=ax.transAxes, ha="center", va="top",
                        fontsize=6.9, fontweight="bold", color="#0f172a",
                        bbox={"boxstyle": "round,pad=0.15", "facecolor": "#ffffff", "edgecolor": "#cbd5e1", "lw": 0.4, "alpha": 0.88},
                        zorder=6)

                wilcoxon_rows.append({
                    "panel_group": block_name,
                    "region": strip_lbl,
                    "feature_key": k,
                    "n_paired_species": len(pairs),
                    "core_species_mean": f"{float(np.mean(c_arr)):.6f}",
                    "hgt_species_mean": f"{float(np.mean(h_arr)):.6f}",
                    "core_species_median": f"{float(np.median(c_arr)):.6f}",
                    "hgt_species_median": f"{float(np.median(h_arr)):.6f}",
                    "wilcoxon_stat": f"{stat_w:.2f}" if stat_w is not None else "NA",
                    "p_two_sided": f"{p_val:.4e}" if p_val is not None else "NA",
                })
            else:
                ax.text(0.5, 0.5, "No paired species data", transform=ax.transAxes, ha="center", va="center",
                        fontsize=8, color="#94a3b8")

            ax.set_xlim(-0.42, 1.42)
            ax.set_xticks([0.0, 1.0])
            ax.set_xticklabels(["CORE", "HGT"], fontsize=7.8, fontweight="bold")
            ax.grid(axis="y", color="#e2e8f0", lw=0.45, zorder=0)

            # Grey facet banner matching Figure S11 visual aesthetic
            banner = Rectangle((0.0, 1.0), 1.0, 0.135, transform=ax.transAxes, clip_on=False,
                               facecolor="#d8dee9", edgecolor="#64748b", linewidth=0.65, zorder=7)
            ax.add_patch(banner)
            ax.text(0.5, 1.067, strip_lbl, transform=ax.transAxes, ha="center", va="center",
                    fontsize=8.2, fontweight="bold", color="#0f172a", zorder=8)

    _populate_block(gs_left, gc_specs, "GC_ratio")
    _populate_block(gs_right, len_specs, "Length_structure")

    fig.text(0.018, 0.50, "Species Mean GC Ratio (CORE vs HGT)", rotation=90, va="center", ha="center",
             fontsize=9.8, fontweight="bold", color="#0f172a")
    fig.text(0.518, 0.50, "Species Mean Length / Exon Structure (CORE vs HGT)", rotation=90, va="center", ha="center",
             fontsize=9.8, fontweight="bold", color="#0f172a")

    stats_tsv = os.path.join(outdir, "gc_length_wilcoxon_stats.tsv")
    with open(stats_tsv, "w", encoding="utf-8", newline="") as sf:
        fields = [
            "panel_group", "region", "feature_key", "n_paired_species",
            "core_species_mean", "hgt_species_mean", "core_species_median", "hgt_species_median",
            "wilcoxon_stat", "p_two_sided",
        ]
        writer = csv.DictWriter(sf, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in wilcoxon_rows:
            writer.writerow(r)

    paths = save_pub_figure(fig, os.path.join(outdir, "Figure_S11_GC_and_Length_Paired"), dpi=300)
    return paths, paired_tsv, stats_tsv, sp_summary_itol


def _build_s11_itol_bundle(ds, tax, sp_tree, sp_summary_itol: dict, outdir: str) -> Optional[str]:
    """Emit Track A iTOL v6 DATASET_MULTIBAR bundle for per-species CORE vs HGT GC & Length."""
    if sp_tree is None or not sp_summary_itol:
        return None
    itol_dir = os.path.join(outdir, "itol_gc_length")
    builder = ITOLBundleBuilder(itol_dir, "Figure_S11_GC_Length", tree_newick_str=sp_tree.write(format=1))
    labels = {
        sp: clean_species_display(sp, tax.sci_name(ds.species_taxid.get(sp, ""), ""))
        for sp in ds.species_list
    }
    builder.add_labels(labels)
    clade_map = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in ds.species_list}
    clade_cols = assign_clade_colors(list(clade_map.values()))
    builder.add_colorstrip(
        "Focal_Clade", "#2ca25f",
        {sp: (clade_cols.get(clade_map[sp], "#888888"), clade_map[sp]) for sp in ds.species_list},
    )
    builder.add_multibar(
        "CDS_GC_CORE_vs_HGT",
        ["CORE_CDS_GC", "HGT_CDS_GC"],
        ["#b91c1c", "#2563eb"],
        {sp: [round(v[0], 4), round(v[1], 4)] for sp, v in sp_summary_itol.items()},
        align_fields=1,
    )
    builder.add_multibar(
        "CDS_Length_CORE_vs_HGT",
        ["CORE_CDS_Len", "HGT_CDS_Len"],
        ["#dc2626", "#3b82f6"],
        {sp: [round(v[2], 1), round(v[3], 1)] for sp, v in sp_summary_itol.items()},
        align_fields=1,
    )
    zip_path, _ = builder.finalize()
    return zip_path


# ---------------------------------------------------------------------------
# Optional Hook Renderers: Expression (Fig 5A, S10C, S12), TE (S10D, S13, S14), Virus (S15 + iTOL)
# ---------------------------------------------------------------------------

def _render_expression_hooks(ds, tax, sp_tree, resolve_rtime, canon_rec, expr_table: str, outdir: str) -> List[str]:
    """Generate Fig 5A, Fig S10C (corrected Mean/CV/Specificity headers!), and Fig S12 from `expr_table`."""
    generated: List[str] = []
    if not os.path.isfile(expr_table):
        return generated

    # Flexible TSV reader supporting gene-level (species, shortname/gene_id, mean_tpm, cv, unexpressed/specificity, ks, go)
    # or GO-matrix-level (species, go_term, mean_ratio, cv_ratio, spec_ratio)
    gene_expr = {}
    go_Precomp = defaultdict(dict)  # {metric: {(go, sp): log2_ratio}}
    with open(expr_table, encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#").strip() for c in fh.readline().rstrip("\n").split("\t")]
        c_map = {c.lower(): i for i, c in enumerate(hdr)}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 3:
                continue

            def _g(*nms):
                for nm in nms:
                    idx = c_map.get(nm.lower())
                    if idx is not None and idx < len(p):
                        return p[idx].strip()
                return ""

            sp = _g("species", "genome")
            go_t = _g("go_term", "go")
            if go_t and _g("mean_ratio") != "":
                mr = _to_float(_g("mean_ratio"))
                cr = _to_float(_g("cv_ratio"))
                sr = _to_float(_g("spec_ratio", "specificity_ratio"))
                if sp and mr is not None:
                    go_Precomp["Mean"][(go_t, sp)] = mr
                if sp and cr is not None:
                    go_Precomp["CV"][(go_t, sp)] = cr
                if sp and sr is not None:
                    go_Precomp["Specificity"][(go_t, sp)] = sr
                continue

            sn = _g("shortname", "gene_id", "protein_id", "id")
            if not sn:
                continue
            if not sp:
                m = re.match(r"^(A\d{3}|[A-Z]\d{2,4})_", sn)
                if m:
                    for cand_sp in ds.species_list:
                        if cand_sp.startswith(m.group(1) + "_"):
                            sp = cand_sp
                            break
            gene_expr[(sp, sn)] = {
                "mean": _to_float(_g("mean_tpm", "mean", "tpm", "fpkm", "expr")),
                "cv": _to_float(_g("cv", "expr_cv")),
                "spec": _to_float(_g("specificity", "unexpressed_flag", "is_unexpressed")),
                "ks": _to_float(_g("ks", "ds")),
                "go": _g("go", "goterm", "go_terms"),
                "gene_type": (_g("gene_type", "type") or "").lower(),
            }

    # --- Fig 5A: Expression (Mean TPM) vs HGT Obtained Time (Mya) ---
    age_bins: Dict[int, List[float]] = defaultdict(list)
    all_age_x, all_expr_y = [], []
    for sp in ds.species_list:
        for sn, rec in canon_rec.get(sp, {}).items():
            ex = gene_expr.get((sp, sn))
            if not ex or ex["mean"] is None:
                continue
            rt = resolve_rtime(rec)
            if rt is None or rt <= 0:
                continue
            val = float(ex["mean"])
            age_b = int(round(rt))
            age_bins[age_b].append(val)
            all_age_x.append(float(rt))
            all_expr_y.append(val)

    if len(age_bins) >= 2:
        sorted_ages = sorted(k for k, vs in age_bins.items() if len(vs) >= 2) or sorted(age_bins.keys())
        if len(sorted_ages) > 24:
            # Bin into ~20 quantile age nodes if hundreds of distinct ages exist
            qs = np.linspace(0, len(sorted_ages) - 1, 22, dtype=int)
            merged_bins = defaultdict(list)
            anchors = [sorted_ages[q] for q in sorted(set(qs))]
            for a_k, vs in age_bins.items():
                nearest = min(anchors, key=lambda x: abs(x - a_k))
                merged_bins[nearest].extend(vs)
            sorted_ages = sorted(merged_bins.keys())
            age_bins = merged_bins

        fig5, ax5 = plt.subplots(figsize=(6.8, 4.6))
        pos = np.arange(len(sorted_ages))
        box_data = [age_bins[a] for a in sorted_ages]
        cmap = plt.cm.Spectral(np.linspace(0.15, 0.88, len(sorted_ages)))
        bp = ax5.boxplot(box_data, positions=pos, widths=0.58, patch_artist=True, showfliers=False)
        for patch, col in zip(bp["boxes"], cmap):
            patch.set_facecolor(col)
            patch.set_alpha(0.75)
            patch.set_edgecolor("#1e293b")
            patch.set_linewidth(0.7)
        means = [float(np.mean(v)) for v in box_data]
        ax5.scatter(pos, means, s=22, color="#dc2626", zorder=5, label="Age-bin mean")

        lr = scipy_stats.linregress(np.arange(len(sorted_ages), dtype=float), means) if len(sorted_ages) >= 3 else None
        if lr is not None:
            xs = np.array([0.0, float(len(sorted_ages) - 1)])
            ax5.plot(xs, lr.slope * xs + lr.intercept, color="#1d4ed8", ls="--", lw=1.4, zorder=6)
            ax5.text(0.04, 0.93, f"$R^2$ = {lr.rvalue**2:.3f}\n{_fmt_p_clause(lr.pvalue)}",
                     transform=ax5.transAxes, ha="left", va="top", fontsize=8.5, color="#1e3a8a", fontweight="bold")

        ax5.set_xticks(pos)
        ax5.set_xticklabels([str(a) for a in sorted_ages], rotation=55, ha="right", fontsize=7.0)
        ax5.set_xlabel("Obtained time (Mya)", fontsize=9.0, fontweight="bold")
        ax5.set_ylabel("Mean Expression (log2 TPM / FPKM)", fontsize=9.0, fontweight="bold")
        ax5.set_title("Figure 5A — Expression Domestication Across HGT Integration Ages", fontsize=9.8, fontweight="bold")
        ax5.spines["top"].set_visible(False)
        ax5.spines["right"].set_visible(False)
        generated.extend(save_pub_figure(fig5, os.path.join(outdir, "Figure_5A_Expression_vs_Time"), dpi=300))

    # --- Fig S10C: ~1000 GO terms Mean / CV / Specificity heatmaps (Reviewer 3 label mismatch FIXED!) ---
    if not go_Precomp and gene_expr:
        # Aggregate per-(species, GO) for CORE vs HGT (>=5 genes per group as in STAR Methods)
        sp_go_vals = defaultdict(lambda: {"core": [], "hgt": []})
        for sp in ds.species_list:
            cids = ds.species_core_ids.get(sp, set())
            hgt_go = {sn: r.get("go", "") for sn, r in canon_rec.get(sp, {}).items()}
            for (g_sp, sn), ex in gene_expr.items():
                if g_sp != sp or ex["mean"] is None:
                    continue
                gt = ex["gene_type"] or ("core" if sn in cids else ("hgt" if sn in hgt_go else ""))
                if gt not in ("core", "hgt"):
                    continue
                go_raw = ex["go"] or hgt_go.get(sn, "")
                for go_tok in re.findall(r"GO:\d{7}", go_raw):
                    sp_go_vals[(go_tok, sp)][gt].append(ex)

        for (go_tok, sp), buckets in sp_go_vals.items():
            c_l, h_l = buckets["core"], buckets["hgt"]
            if len(c_l) < 5 or len(h_l) < 5:
                continue
            cm = statistics.mean(x["mean"] for x in c_l)
            hm = statistics.mean(x["mean"] for x in h_l)
            if hm > 0 and cm > 0:
                go_Precomp["Mean"][(go_tok, sp)] = math.log2((cm + 1e-3) / (hm + 1e-3))
            c_cv = [x["cv"] for x in c_l if x["cv"] is not None]
            h_cv = [x["cv"] for x in h_l if x["cv"] is not None]
            if c_cv and h_cv:
                go_Precomp["CV"][(go_tok, sp)] = math.log2((statistics.mean(c_cv) + 1e-3) / (statistics.mean(h_cv) + 1e-3))
            c_sp = [1.0 if (x["spec"] if x["spec"] is not None else (x["mean"] < 1.0)) else 0.0 for x in c_l]
            h_sp = [1.0 if (x["spec"] if x["spec"] is not None else (x["mean"] < 1.0)) else 0.0 for x in h_l]
            go_Precomp["Specificity"][(go_tok, sp)] = math.log2((statistics.mean(c_sp) + 1e-2) / (statistics.mean(h_sp) + 1e-2))

    if go_Precomp.get("Mean"):
        leaves = [lf.name for lf in sp_tree.get_leaves()] if sp_tree else list(ds.species_list)
        all_gos = sorted({g for (g, _s) in go_Precomp["Mean"].keys()})[:1000]
        if all_gos:
            fig10c, axes10c = plt.subplots(1, 3, figsize=(12.6, 7.5), sharey=True)
            # Corrected titles explicitly matching caption: Mean, CV, Specificity!
            titles_fixed = [
                "Mean Expression\nlog2(CORE / HGT)",
                "Expression CV\nlog2(CV_CORE / CV_HGT)",
                "Expression Specificity\nlog2(Spec_CORE / Spec_HGT)",
            ]
            for idx, (m_key, m_title) in enumerate(zip(("Mean", "CV", "Specificity"), titles_fixed)):
                ax = axes10c[idx]
                mat = np.full((len(all_gos), len(leaves)), np.nan)
                d_map = go_Precomp.get(m_key, {})
                for r_i, g_id in enumerate(all_gos):
                    for c_i, sp in enumerate(leaves):
                        if (g_id, sp) in d_map:
                            mat[r_i, c_i] = d_map[(g_id, sp)]
                cmap = plt.cm.RdBu_r.copy()
                cmap.set_bad("#f8fafc")
                im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
                ax.set_title(m_title, fontsize=9.0, fontweight="bold")
                ax.set_xlabel(f"{len(leaves)} Species (Phylogenetic Order)", fontsize=8.0)
                ax.set_xticks([])
                if idx == 0:
                    ax.set_ylabel(f"Shared GO Terms (n = {len(all_gos)})", fontsize=8.8)
                    ax.set_yticks([])
            fig10c.colorbar(im, ax=axes10c.ravel().tolist(), shrink=0.55, pad=0.02, label="log2(CORE / HGT)")
            generated.extend(save_pub_figure(fig10c, os.path.join(outdir, "Figure_S10C_GO_Expression_Heatmaps"), dpi=300))

    # --- Fig S12: Ks vs Mean Expression grouped by Donor Kingdom ---
    ks_by_grp: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    for sp in ds.species_list:
        for sn, rec in canon_rec.get(sp, {}).items():
            ex = gene_expr.get((sp, sn))
            if not ex or ex["ks"] is None or ex["mean"] is None:
                continue
            kt = tax.classify_high_taxon(rec.get("donor_node", ""), rec.get("msmh_out", ""))
            if kt and kt != "Unknown":
                ks_by_grp[kt].append((float(ex["ks"]), float(ex["mean"])))

    if ks_by_grp:
        fig12, ax12 = plt.subplots(figsize=(7.6, 5.4))
        fig12.subplots_adjust(right=0.72)
        stat_text_y = 0.62
        for kt in sorted(ks_by_grp.keys()):
            pts = ks_by_grp[kt]
            if len(pts) < 3:
                continue
            col = KINGDOM_COLORS.get(kt, "#334155")
            xs = np.array([p[0] for p in pts])
            ys = np.array([p[1] for p in pts])
            ax12.scatter(xs, ys, s=4, color=col, alpha=0.25, edgecolors="none", rasterized=True)
            lr = scipy_stats.linregress(xs, ys)
            x_line = np.array([float(xs.min()), float(xs.max())])
            ax12.plot(x_line, lr.slope * x_line + lr.intercept, color=col, lw=1.8, label=kt)
            fig12.text(
                0.74, stat_text_y,
                f"{kt}: R\u00B2={lr.rvalue**2:.3f}, slope={lr.slope:.2f}, {_fmt_p_clause(lr.pvalue, compact=True)}",
                fontsize=7.2, color=col, fontweight="bold",
            )
            stat_text_y -= 0.045
        ax12.set_xlabel("Synonymous Substitution Rate (Ks)", fontsize=9.2, fontweight="bold")
        ax12.set_ylabel("Transcriptome Mean Expression", fontsize=9.2, fontweight="bold")
        ax12.set_title("Figure S12 — Ks vs Transcriptome Expression by Donor Kingdom", fontsize=9.8, fontweight="bold")
        ax12.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, title="Donor Kingdom")
        generated.extend(save_pub_figure(fig12, os.path.join(outdir, "Figure_S12_Ks_vs_Expression"), dpi=300))

    return generated


def _render_te_hooks(ds, sp_tree, te_table: str, outdir: str) -> List[str]:
    """Generate Figures S10D, S13, and S14 from `te_table`."""
    generated: List[str] = []
    if not os.path.isfile(te_table):
        return generated

    # Expected columns: species, te_type (e.g. LTR/Gypsy), gene_type (core/hgt) OR core_slope, hgt_slope, core_r2, hgt_r2, core_p, hgt_p
    records = defaultdict(dict)  # {(te_type, sp): {'core_slope', 'hgt_slope', 'core_r2', 'hgt_r2', 'sig'}}
    with open(te_table, encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#").strip() for c in fh.readline().rstrip("\n").split("\t")]
        cmap = {c.lower(): i for i, c in enumerate(hdr)}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 4:
                continue

            def _g(*nms):
                for nm in nms:
                    idx = cmap.get(nm.lower())
                    if idx is not None and idx < len(p):
                        return p[idx].strip()
                return ""

            sp = _g("species", "genome")
            te = _g("te_type", "te", "repeat_type")
            if not sp or not te:
                continue
            gt = _g("gene_type", "type").lower()
            entry = records[(te, sp)]
            if gt in ("core", "hgt"):
                sl = _to_float(_g("slope"))
                r2 = _to_float(_g("r_square", "r2"))
                pv = _to_float(_g("p_value", "p", "pvalue"))
                if sl is not None:
                    entry[f"{gt}_slope"] = sl
                if r2 is not None:
                    entry[f"{gt}_r2"] = r2
                if pv is not None and pv < 0.05:
                    entry[f"{gt}_sig"] = True
            else:
                for k_src, k_dst in (
                    ("core_slope", "core_slope"), ("hgt_slope", "hgt_slope"),
                    ("core_r2", "core_r2"), ("hgt_r2", "hgt_r2"),
                ):
                    v = _to_float(_g(k_src))
                    if v is not None:
                        entry[k_dst] = v
                if (_to_float(_g("hgt_p")) or 1.0) < 0.05 or (_to_float(_g("core_p")) or 1.0) < 0.05:
                    entry["hgt_sig"] = True

    if not records:
        return generated

    leaves = [lf.name for lf in sp_tree.get_leaves()] if sp_tree else list(ds.species_list)
    te_types = sorted({te for (te, _sp) in records.keys()})
    n_t, n_s = len(te_types), len(leaves)

    c_sl = np.full((n_t, n_s), np.nan)
    h_sl = np.full((n_t, n_s), np.nan)
    c_r2 = np.full((n_t, n_s), np.nan)
    h_r2 = np.full((n_t, n_s), np.nan)
    sig_m = np.zeros((n_t, n_s), dtype=bool)

    for ti, te in enumerate(te_types):
        for si, sp in enumerate(leaves):
            e = records.get((te, sp), {})
            if "core_slope" in e:
                c_sl[ti, si] = e["core_slope"]
            if "hgt_slope" in e:
                h_sl[ti, si] = e["hgt_slope"]
            if "core_r2" in e:
                c_r2[ti, si] = e["core_r2"]
            if "hgt_r2" in e:
                h_r2[ti, si] = e["hgt_r2"]
            sig_m[ti, si] = bool(e.get("hgt_sig") or e.get("core_sig"))

    # --- Fig S10D: Slope Ratio of HGT / CORE + right proportion < 1 barplot ---
    with np.errstate(divide="ignore", invalid="ignore"):
        sl_ratio = np.where((np.abs(c_sl) > 1e-9) & np.isfinite(h_sl), np.abs(h_sl) / np.abs(c_sl), np.nan)
        log_sl_ratio = np.log2(np.clip(sl_ratio, 1e-3, 1e3))

    fig10d = plt.figure(figsize=(11.2, 7.6))
    gs10d = gridspec.GridSpec(1, 2, width_ratios=[4.4, 1.05], wspace=0.10)
    ax_hm = fig10d.add_subplot(gs10d[0])
    ax_br = fig10d.add_subplot(gs10d[1], sharey=ax_hm)
    cmap_div = plt.cm.RdBu_r.copy()
    cmap_div.set_bad("#ffffff")
    im = ax_hm.imshow(log_sl_ratio, aspect="auto", cmap=cmap_div, vmin=-5.0, vmax=5.0, interpolation="nearest")
    ax_hm.set_title("Slope Ratio of HGT / CORE (100-kbp Flanking TEs)", fontsize=9.8, fontweight="bold")
    ax_hm.set_ylabel("TE Superfamily / Type", fontsize=9.0)
    ax_hm.set_xlabel(f"{n_s} Focal Species (Phylogenetic Order)", fontsize=8.5)
    ax_hm.set_xticks([])
    if n_t <= 60:
        ax_hm.set_yticks(np.arange(n_t))
        ax_hm.set_yticklabels(te_types, fontsize=6.0)
    else:
        ax_hm.set_yticks([])

    prop_lt1 = [
        float(np.mean(sl_ratio[i, np.isfinite(sl_ratio[i])] < 1.0)) if np.any(np.isfinite(sl_ratio[i])) else 0.0
        for i in range(n_t)
    ]
    ax_br.barh(np.arange(n_t), prop_lt1, color="#2b5c8f", height=0.85)
    ax_br.set_xlim(0.0, 1.0)
    ax_br.set_xlabel("Prop. (<1)", fontsize=8.0)
    plt.setp(ax_br.get_yticklabels(), visible=False)
    fig10d.colorbar(im, ax=[ax_hm, ax_br], fraction=0.024, pad=0.03, label="log2(|Slope_HGT| / |Slope_CORE|)")
    generated.extend(save_pub_figure(fig10d, os.path.join(outdir, "Figure_S10D_TE_Slope_Ratio"), dpi=300))

    # --- Fig S13: Slope of CORE (A), Slope of HGT (B), and Gypsy Histograms (C, D) ---
    fig13, axes13 = plt.subplots(2, 2, figsize=(12.4, 9.6))
    for ax, mat, ttl in ((axes13[0, 0], c_sl, "A   Slope of CORE"), (axes13[0, 1], h_sl, "B   Slope of HGT")):
        im13 = ax.imshow(mat, aspect="auto", cmap=cmap_div, vmin=-0.008, vmax=0.010, interpolation="nearest")
        ax.set_title(ttl, loc="left", fontsize=9.5, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_ylabel("TE Type")
    fig13.colorbar(im13, ax=[axes13[0, 0], axes13[0, 1]], shrink=0.6, label="Slope")

    gypsy_idx = next((i for i, nm in enumerate(te_types) if "gypsy" in nm.lower()), 0)
    gypsy_lbl = te_types[gypsy_idx]
    for ax, vec, ttl in (
        (axes13[1, 0], np.nan_to_num(c_sl[gypsy_idx], nan=0.0), f"C   Slope per Species — CORE ({gypsy_lbl})"),
        (axes13[1, 1], np.nan_to_num(h_sl[gypsy_idx], nan=0.0), f"D   Slope per Species — HGT ({gypsy_lbl})"),
    ):
        ax.bar(np.arange(n_s), vec, color="#3182bd", width=0.8)
        ax.axhline(0.0, color="#334155", lw=0.7)
        ax.set_title(ttl, loc="left", fontsize=9.2, fontweight="bold")
        ax.set_xlabel("Species (Phylogenetic Order)")
        ax.set_ylabel("Slope")
        ax.set_xticks([])
    generated.extend(save_pub_figure(fig13, os.path.join(outdir, "Figure_S13_TE_Slope_CORE_vs_HGT"), dpi=300))

    # --- Fig S14: R_square of CORE & HGT (A) + R_square Ratio of HGT/CORE (B) ---
    with np.errstate(divide="ignore", invalid="ignore"):
        r2_ratio = np.where((c_r2 > 1e-9) & np.isfinite(h_r2), h_r2 / c_r2, np.nan)
        log_r2_ratio = np.log2(np.clip(r2_ratio, 1e-3, 1e3))

    fig14 = plt.figure(figsize=(11.8, 9.6))
    gs14 = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.1], hspace=0.25, wspace=0.14)
    ax14_c = fig14.add_subplot(gs14[0, 0])
    ax14_h = fig14.add_subplot(gs14[0, 1])
    cmap_r2 = plt.cm.coolwarm.copy()
    cmap_r2.set_bad("#ffffff")
    for ax, mat, ttl in ((ax14_c, c_r2, "A   R_square of CORE"), (ax14_h, h_r2, "R_square of HGT")):
        im14 = ax.imshow(mat, aspect="auto", cmap=cmap_r2, vmin=0.0, vmax=0.01, interpolation="nearest")
        ax.set_title(ttl, loc="left", fontsize=9.5, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
    fig14.colorbar(im14, ax=[ax14_c, ax14_h], shrink=0.65, label="R_square")

    gs14_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs14[1, :], width_ratios=[4.4, 1.05], wspace=0.10)
    ax14_b = fig14.add_subplot(gs14_bot[0])
    ax14_bar = fig14.add_subplot(gs14_bot[1], sharey=ax14_b)
    im14b = ax14_b.imshow(log_r2_ratio, aspect="auto", cmap=cmap_div, vmin=-5.0, vmax=5.0, interpolation="nearest")
    ax14_b.set_title("B   R_square Ratio of HGT / CORE", loc="left", fontsize=9.5, fontweight="bold")
    ax14_b.set_xticks([])
    ax14_b.set_yticks([])
    r2_lt1 = [
        float(np.mean(r2_ratio[i, np.isfinite(r2_ratio[i])] < 1.0)) if np.any(np.isfinite(r2_ratio[i])) else 0.0
        for i in range(n_t)
    ]
    ax14_bar.barh(np.arange(n_t), r2_lt1, color="#2b5c8f", height=0.85)
    ax14_bar.set_xlim(0.0, 1.0)
    ax14_bar.set_xlabel("Prop. (<1)", fontsize=8.0)
    plt.setp(ax14_bar.get_yticklabels(), visible=False)
    fig14.colorbar(im14b, ax=[ax14_b, ax14_bar], fraction=0.024, pad=0.03, label="log2(R2_HGT / R2_CORE)")
    generated.extend(save_pub_figure(fig14, os.path.join(outdir, "Figure_S14_TE_R2_CORE_vs_HGT"), dpi=300))

    return generated


def _render_virus_hook(ds, tax, sp_tree, virus_table: str, outdir: str) -> Tuple[List[str], Optional[str]]:
    """Generate Figure S15 (species tree + Slope & R_square bars) + Track A iTOL DATASET_MULTIBAR bundle."""
    if not os.path.isfile(virus_table):
        return [], None

    vdata = defaultdict(lambda: {"core_slope": 0.0, "hgt_slope": 0.0, "core_r2": 0.0, "hgt_r2": 0.0, "core_sig": False, "hgt_sig": False})
    with open(virus_table, encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#").strip() for c in fh.readline().rstrip("\n").split("\t")]
        cmap = {c.lower(): i for i, c in enumerate(hdr)}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 3:
                continue

            def _g(*nms):
                for nm in nms:
                    idx = cmap.get(nm.lower())
                    if idx is not None and idx < len(p):
                        return p[idx].strip()
                return ""

            sp = _g("species", "genome")
            if not sp:
                continue
            gt = _g("gene_type", "type").lower()
            d = vdata[sp]
            if gt in ("core", "hgt"):
                sl = _to_float(_g("slope"))
                r2 = _to_float(_g("r_square", "r2"))
                pv = _to_float(_g("p_value", "p", "pvalue"))
                if sl is not None:
                    d[f"{gt}_slope"] = sl
                if r2 is not None:
                    d[f"{gt}_r2"] = r2
                if pv is not None and pv < 0.001:
                    d[f"{gt}_sig"] = True
            else:
                for k in ("core_slope", "hgt_slope", "core_r2", "hgt_r2"):
                    v = _to_float(_g(k))
                    if v is not None:
                        d[k] = v
                if (_to_float(_g("core_p")) or 1.0) < 0.001:
                    d["core_sig"] = True
                if (_to_float(_g("hgt_p")) or 1.0) < 0.001:
                    d["hgt_sig"] = True

    if not vdata:
        return [], None

    leaves = [lf.name for lf in sp_tree.get_leaves()] if sp_tree else list(ds.species_list)
    clade_map = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in leaves}
    clade_cols = assign_clade_colors(list(clade_map.values()))

    fig15 = plt.figure(figsize=(10.6, max(7.5, len(leaves) * 0.095)))
    gs15 = gridspec.GridSpec(1, 3, width_ratios=[1.35, 1.15, 1.15], wspace=0.06, left=0.04, right=0.97, top=0.92, bottom=0.08)
    ax_t = fig15.add_subplot(gs15[0])
    ax_s = fig15.add_subplot(gs15[1])
    ax_r = fig15.add_subplot(gs15[2])

    if sp_tree is not None:
        rc = RectTreeCanvas(ax_t, sp_tree, leaf_order=leaves, use_age=False)
        rc.draw_tree(leaf_clade_map=clade_map, clade_colors=clade_cols, lw=0.85)
        ax_t.set_xlim(-rc.max_x * 0.05, rc.max_x * 1.04)
        ax_t.set_ylim(len(leaves) - 0.3, -0.7)
        ax_t.axis("off")

    ys = np.arange(len(leaves), dtype=float)
    c_sl = np.array([vdata[sp]["core_slope"] for sp in leaves])
    h_sl = np.array([vdata[sp]["hgt_slope"] for sp in leaves])
    c_r2 = np.array([vdata[sp]["core_r2"] for sp in leaves])
    h_r2 = np.array([vdata[sp]["hgt_r2"] for sp in leaves])

    core_c, hgt_c = "#991b1b", "#2b6cb0"
    ax_s.barh(ys - 0.18, c_sl, height=0.36, color=core_c, label="CORE")
    ax_s.barh(ys + 0.18, -np.abs(h_sl) if np.all(h_sl >= 0) and np.all(c_sl >= 0) else h_sl, height=0.36, color=hgt_c, label="HGT")
    ax_s.axvline(0.0, color="#0f172a", lw=0.75)
    ax_s.set_ylim(len(leaves) - 0.3, -0.7)
    ax_s.set_yticks([])
    ax_s.set_title("Slope", fontsize=10.5, fontweight="bold")
    ax_s.xaxis.tick_top()

    ax_r.barh(ys - 0.18, c_r2, height=0.36, color=core_c, label="CORE")
    ax_r.barh(ys + 0.18, -h_r2, height=0.36, color=hgt_c, label="HGT")
    ax_r.axvline(0.0, color="#0f172a", lw=0.75)
    ax_r.set_ylim(len(leaves) - 0.3, -0.7)
    ax_r.set_yticks([])
    ax_r.set_title("R_square", fontsize=10.5, fontweight="bold")
    ax_r.xaxis.tick_top()

    for i, sp in enumerate(leaves):
        if vdata[sp]["core_sig"]:
            ax_s.text(c_sl[i], i - 0.18, " *", va="center", ha="left", fontsize=7.5, fontweight="bold")
            ax_r.text(c_r2[i], i - 0.18, " *", va="center", ha="left", fontsize=7.5, fontweight="bold")
        if vdata[sp]["hgt_sig"]:
            ax_s.text(-abs(h_sl[i]), i + 0.18, "* ", va="center", ha="right", fontsize=7.5, fontweight="bold")
            ax_r.text(-h_r2[i], i + 0.18, "* ", va="center", ha="right", fontsize=7.5, fontweight="bold")

    if len(leaves) >= 3 and np.ptp(c_sl) > 0 and np.ptp(h_sl) > 0:
        r_s, p_s = scipy_stats.pearsonr(c_sl, h_sl)
        ax_s.set_xlabel(f"cor={r_s:.4f}, {_fmt_p_clause(p_s, symbol='p', compact=True)}", fontsize=8.5, fontweight="bold")
    if len(leaves) >= 3 and np.ptp(c_r2) > 0 and np.ptp(h_r2) > 0:
        r_r, p_r = scipy_stats.pearsonr(c_r2, h_r2)
        ax_r.set_xlabel(f"cor={r_r:.4f}, {_fmt_p_clause(p_r, symbol='p', compact=True)}", fontsize=8.5, fontweight="bold")

    ax_t.legend(
        handles=[Patch(facecolor=core_c, label="core"), Patch(facecolor=hgt_c, label="hgt")],
        loc="lower left", title="Type", frameon=True,
    )
    fig_paths = save_pub_figure(fig15, os.path.join(outdir, "Figure_S15_Virus_Flank_Correlation"), dpi=300)

    # Track A iTOL DATASET_MULTIBAR bundle for Figure S15
    itol_zip = None
    if sp_tree is not None:
        itol_dir = os.path.join(outdir, "itol_virus_multibar")
        b = ITOLBundleBuilder(itol_dir, "Figure_S15_Virus", tree_newick_str=sp_tree.write(format=1))
        b.add_labels({sp: clean_species_display(sp, tax.sci_name(ds.species_taxid.get(sp, ""), "")) for sp in leaves})
        b.add_multibar(
            "Virus_Flank_Slope",
            ["CORE_Slope", "HGT_Slope"],
            [core_c, hgt_c],
            {sp: [round(vdata[sp]["core_slope"], 5), round(vdata[sp]["hgt_slope"], 5)] for sp in leaves},
            align_fields=1,
        )
        b.add_multibar(
            "Virus_Flank_R2",
            ["CORE_R2", "HGT_R2"],
            [core_c, hgt_c],
            {sp: [round(vdata[sp]["core_r2"], 5), round(vdata[sp]["hgt_r2"], 5)] for sp in leaves},
            align_fields=1,
        )
        itol_zip, _ = b.finalize()

    return fig_paths, itol_zip


def run_skill_structure_te_expr(
    ds,
    tax,
    outdir: str,
    feature_table: Optional[str] = None,
    expr_table: Optional[str] = None,
    te_table: Optional[str] = None,
    virus_table: Optional[str] = None,
) -> dict:
    """Reproduce Figure S11 (species-paired GC & Length) + optional Fig 5A, S10C-D, S12-S15 & iTOL bundles."""
    apply_pub_style()
    os.makedirs(outdir, exist_ok=True)

    feat_bundle = load_gene_features(ds, feature_table=feature_table)
    sp_tree, resolve_rtime, _ = _build_node_age_resolver(ds, tax)
    canon_rec = _canonical_receptor_records_by_species(ds, tax=tax, receptor_mode="strict")

    s11_paths, paired_tsv, stats_tsv, sp_summary_itol = _render_figure_s11_paired(
        ds=ds,
        by_sp_gene=feat_bundle["by_sp_gene"],
        outdir=outdir,
    )
    print(f"  [structure_te_expr] Figure S11 paired GC & Length exported -> {s11_paths[0]}")

    s11_itol_zip = _build_s11_itol_bundle(ds, tax, sp_tree, sp_summary_itol, outdir)

    extra_figs: List[str] = []
    virus_itol_zip = None
    if expr_table:
        ef = _render_expression_hooks(ds, tax, sp_tree, resolve_rtime, canon_rec, expr_table, outdir)
        extra_figs.extend(ef)
        print(f"  [structure_te_expr] Expression hooks generated {len(ef)} files.")
    if te_table:
        tf = _render_te_hooks(ds, sp_tree, te_table, outdir)
        extra_figs.extend(tf)
        print(f"  [structure_te_expr] Flanking TE hooks generated {len(tf)} files.")
    if virus_table:
        vf, virus_itol_zip = _render_virus_hook(ds, tax, sp_tree, virus_table, outdir)
        extra_figs.extend(vf)
        print(f"  [structure_te_expr] Flanking Virus hook generated {len(vf)} files + iTOL zip={virus_itol_zip}.")

    return {
        "figures_s11": s11_paths,
        "paired_means_tsv": paired_tsv,
        "wilcoxon_stats_tsv": stats_tsv,
        "itol_s11_zip": s11_itol_zip,
        "optional_figures": extra_figs,
        "itol_virus_zip": virus_itol_zip,
    }
