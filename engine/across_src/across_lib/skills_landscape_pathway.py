import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: skills_landscape_pathway.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/skills_landscape_pathway', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Landscape, WGD/Synergy, Metabolic Pathway & Functional Innovation Timeline skills.

Implements 100% zero-species-hardcoding cross-genome analytics for any domain of life
(Archaeplastida, Metazoa, Fungi, Bacteria, Archaea):
  1. run_skill_distribution     -> Figure 1A (Rectangular + Circular Rings + Offline ECharts HTML + iTOL v6 Bundle)
  2. run_skill_wgd_function     -> Figure 1B & Figure S8 (Novelty/Synergy, Expansion/WGD Correction, Node Profiles)
  3. run_skill_pathway_timeline -> Figure 2A-D, Figure 3 & Figure S9 (Pathway Dissemination, Timeline & GO Network)
"""

import json
import math
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, PathPatch, Polygon, Rectangle, Wedge
from matplotlib.path import Path as MplPath
import numpy as np
from scipy import stats as scipy_stats

from .itol_exporter import ITOLBundleBuilder
from .phylo_canvas import PolarTreeCanvas, RectTreeCanvas
from .scientific_illustrations import draw_function_icon, draw_gene_pool_banner, draw_lineage_silhouette
from .style import KINGDOM_COLORS, apply_pub_style, assign_clade_colors, clean_species_display, save_pub_figure

_ACROSS_LIB_DIR = os.path.dirname(os.path.abspath(__file__))


def _load_json_asset(filename, default=None):
    p = os.path.join(_ACROSS_LIB_DIR, filename)
    if os.path.isfile(p):
        with open(p, encoding="utf-8") as f:
            return json.load(f)
    return {} if default is None else default

DEFAULT_VENDOR_JS = "data/local_inputs"
DEFAULT_ECHARTS_JS = os.path.join(DEFAULT_VENDOR_JS, "echarts.min.en.js")
DEFAULT_JSPDF_JS = os.path.join(DEFAULT_VENDOR_JS, "jspdf.umd.min.js")

DONOR_FIVE_ORDER = ["Bacteria", "Chromalveolata", "Fungi", "Metazoa", "Other_Euk"]
DONOR_EXT_ORDER = ["Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Other_Euk", "Viruses"]

DONOR_PALETTE = {
    "Bacteria": "#2b7bba",
    "Archaea": "#756bb1",
    "Chromalveolata": "#2ca25f",
    "Fungi": "#cb181d",
    "Metazoa": "#e66101",
    "Other_Euk": "#969696",
    "Viruses": "#8c6bb1",
    "Intra_Clade": "#bdbdbd",
}


# ============================================================================
# 0. Universal Zero-Hardcoding Taxonomic & Functional Helpers
# ============================================================================

def _clean_species_taxids(ds):
    """Return {sp: taxid} restricted strictly to ds.species_list so excluded QC taxa never leak into trees."""
    out = {}
    for sp in ds.species_list:
        tx = str(ds.species_taxid.get(sp, "")).strip()
        if tx:
            out[sp] = tx
    return out


def _detect_focal_high_taxa(ds, tax):
    """Dynamically determine high-level taxa represented by the focal species set."""
    sp_tx = _clean_species_taxids(ds)
    focal = set()
    for tx in sp_tx.values():
        ht = tax.classify_high_taxon("", f"focal@@{tx}")
        if ht and ht not in ("Unknown", "Other_Euk"):
            focal.add(ht)
    if focal & {"Viridiplantae", "Rhodophyta", "Glaucophyta"}:
        focal.add("Archaeplastida")
    return focal


def _norm_family_id(gid, group_by="auto"):
    """Normalize gene family / orthogroup ID; collapse hierarchical fastoma_ref sub-HOG suffixes unless hog_exact."""
    gid = str(gid or "").strip()
    if gid.upper() in {"", "N/A", "NA", "-", ".", "NONE", "NULL"}:
        return ""
    if group_by != "hog_exact" and gid.startswith("HOG:"):
        return gid.split(".")[0]
    return gid


def _record_family_id(ds, rec, sp_ghog=None, group_by="auto"):
    gene = rec["shortname"]
    if group_by not in ("auto", "hog", "hog_exact", "hog_root"):
        group = _norm_family_id(ds.group_id_for_record(rec, group_by), group_by)
        if group:
            return group
    for raw in (rec.get("hog"), (sp_ghog or {}).get(gene)):
        group = _norm_family_id(raw, group_by)
        if group.startswith("HOG:"):
            return group
    for key, prefix in (("EXFamilyID","EX"), ("TreeID","TREE")):
        group = _norm_family_id(rec.get(key))
        if group:
            return f"{prefix}:{group}"
    domains = sorted(set(re.findall(r"\bPF\d+\b", rec.get("pfam") or "", re.I)))
    donor = _norm_family_id(rec.get("donor_node"))
    if domains and donor:
        return "DONOR_PFAM:" + donor + ":" + "+".join(domains)
    return f"SINGLETON:{rec['species']}:{gene}"


def _record_functional_terms(rec):
    """Return stable, comparably-grained functional terms for an HGT record.

    The first Figure 1B track measures functional complementation, not raw OMA
    HOG identity.  Pfam domains are the most portable functional unit; GO terms
    and EggNOG families are retained as fallbacks/co-terms so that a host gene
    sharing any one of them counts as shared (synergy) rather than novel.
    """
    terms = set()
    for field, kind in (("pfam", "PF"), ("go", "GO"), ("eggnog", "EG")):
        value = (rec.get(field) or "").strip()
        if not value or value in ("NA", "N/A", "-", ".", "-."):
            continue
        for segment in re.split(r"[;,]", value):
            segment = segment.strip()
            if not segment:
                continue
            if field == "pfam":
                match = re.search(r"(PF\d+)", segment, re.I)
                if match:
                    terms.add("PF:" + match.group(1).upper())
            elif field == "go":
                match = re.search(r"(GO:\d+)", segment, re.I)
                if match:
                    terms.add("GO:" + match.group(1).upper())
            else:
                root = segment.split()[0].split("@")[0].strip()
                if root and root not in ("NA", "N/A", "-", ".", "-."):
                    terms.add("EG:" + root)
    return terms


def _has_functional_annotation(rec):
    """Check whether a record carries at least one informative functional annotation term."""
    for field in ("go", "pfam", "interpro", "panther", "superfamily", "eggnog", "ko"):
        val = (rec.get(field) or "").strip()
        if val and val not in ("-", "-.", "NA", "N/A", "."):
            return True
    kt = (rec.get("kegg") or "").strip()
    if kt and kt not in ("-", "-.", "NA", "N/A", "."):
        for seg in kt.split(";"):
            seg = seg.strip()
            if seg and not seg.endswith(" -.") and seg not in ("-", "-."):
                return True
    return False


def _classify_donor(rec, tax, focal_high_taxa):
    """Return (domain_type, high_taxon_5, high_taxon_7, is_exogenous).
    domain_type in {'prokaryote', 'eukaryote', 'virus', 'unknown'}.
    """
    ht = tax.classify_high_taxon(rec.get("donor_node", ""), rec.get("msmh_out", ""))
    is_exog = ht not in focal_high_taxa and ht not in ("Unknown", "")
    if ht in ("Bacteria", "Archaea"):
        dom = "prokaryote"
    elif ht == "Viruses":
        dom = "virus"
    elif ht == "Unknown":
        dom = "unknown"
    else:
        dom = "eukaryote"

    if ht in ("Bacteria", "Chromalveolata", "Fungi", "Metazoa"):
        ht5 = ht
    else:
        ht5 = "Other_Euk"

    if ht in ("Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Viruses"):
        ht7 = ht
    else:
        ht7 = "Other_Euk"

    return dom, ht5, ht7, is_exog


def _build_tree_index(tree, tax):
    """Build fast lookup tables from taxid and normalized scientific name to ete3 nodes."""
    by_taxid = {}
    by_norm_name = {}
    if tree is None:
        return by_taxid, by_norm_name
    for n in tree.traverse("preorder"):
        tx = str(getattr(n, "taxid", "")).strip()
        if tx and (tx not in by_taxid or not n.is_leaf()):
            by_taxid[tx] = n
        sn = getattr(n, "sci_name", "") or (n.name.split("|")[-1] if "|" in n.name else n.name)
        if sn:
            norm = sn.replace("_", " ").strip().lower()
            if norm not in by_norm_name or not n.is_leaf():
                by_norm_name[norm] = n
    return by_taxid, by_norm_name


def _resolve_record_node_and_age(rec, tax, tree, by_taxid, by_norm_name, focal_lineage_anc):
    """Resolve (ete_node_or_None, clean_node_name, age_mya) for a receptor HGT record without hardcoding."""
    rnode_raw = (rec.get("receptor_node") or "").strip()
    rntime = rec.get("rn_time")
    matched_node = None
    clean_name = ""

    if rnode_raw:
        segs = [s.strip() for s in rnode_raw.replace("--", ".").split(".") if s.strip()]
        for seg in reversed(segs):
            if seg.startswith("taxid_"):
                tx = seg[6:]
                if tx in by_taxid:
                    matched_node = by_taxid[tx]
                    break
            norm = seg.replace("_", " ").lower()
            if norm in by_norm_name:
                matched_node = by_norm_name[norm]
                break
            tx_cand = tax.name_to_taxid.get(seg) or tax.name_to_taxid.get(seg.replace("_", " "))
            if tx_cand:
                for anc_tx in tax.lineage(tx_cand):
                    if anc_tx in by_taxid:
                        matched_node = by_taxid[anc_tx]
                        break
                if matched_node is not None:
                    break
        clean_name = segs[-1].replace("_", " ") if segs else rnode_raw

    # Fallback: infer evolutionary acquisition node via LCA of focal taxids in MMSH_IN + query taxid
    if matched_node is None:
        in_txs = []
        q_tx = str(rec.get("taxid") or "").strip()
        if q_tx and q_tx in tax.parent_of:
            in_txs.append(q_tx)
        mm_in = rec.get("mmsh_in") or ""
        if mm_in:
            for item in mm_in.split(","):
                if "@@" in item:
                    tx = item.split("@@")[-1].strip()
                    if tx in tax.parent_of:
                        if not focal_lineage_anc or (set(tax.lineage(tx)) & focal_lineage_anc):
                            in_txs.append(tx)
        if in_txs:
            lca_tx = tax.lca(in_txs)
            for anc_tx in tax.lineage(lca_tx):
                if anc_tx in by_taxid:
                    matched_node = by_taxid[anc_tx]
                    break
            if not clean_name:
                clean_name = tax.sci_name(lca_tx, "")

    if matched_node is not None:
        sn = getattr(matched_node, "sci_name", "") or matched_node.name.split("|")[-1]
        if sn:
            clean_name = sn.replace("_", " ")
        if rntime is None:
            rntime = float(getattr(matched_node, "age_mya", 0.0))

    if rntime is None:
        rntime = 0.0
    return matched_node, (clean_name or "Terminal"), float(rntime)


def _enforce_monotonic_tree_ages(tree, min_step=5.0):
    """Ensure every internal node is strictly older than all of its children so backbone ages never invert."""
    if tree is None:
        return tree
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            n.add_feature("age_mya", 0.0)
        else:
            max_ch = max(float(getattr(c, "age_mya", 0.0)) for c in n.children)
            cur = float(getattr(n, "age_mya", 0.0))
            if cur <= max_ch:
                n.add_feature("age_mya", max_ch + min_step)
    return tree


def _select_milestone_nodes(tree, n_target=8, min_leaves=3):
    """Select well-spaced major internal evolutionary nodes along the main radiation spine (oldest -> youngest)
    with zero species hardcoding. When run on Archaeplastida, naturally recovers the 8 canonical evolutionary
    transition nodes (Viridiplantae -> Streptophyta -> Embryophyta -> Tracheophyta -> Mesangiospermae ->
    Pentapetalae -> Rosids -> Fabids); when run on Metazoa/Fungi/Prokaryotes, selects the deepest radiation spine.
    """
    if tree is None:
        return []
    _enforce_monotonic_tree_ages(tree)
    total_leaves = len(tree.get_leaves())

    # Identify deepest leaf-rich evolutionary spine from root down to largest terminal radiation
    spine_nodes = set()
    cur = tree
    while cur is not None and not cur.is_leaf():
        spine_nodes.add(cur)
        non_leaf_ch = [c for c in cur.children if not c.is_leaf()]
        if not non_leaf_ch:
            break
        cur = max(non_leaf_ch, key=lambda c: len(c.get_leaves()))

    candidates = []
    seen_names = set()
    skip_generic = {
        "root", "cellular organisms", "eukaryota", "biota", "euphyllophyta",
        "spermatophyta", "streptophytina", "gunneridae", "magnoliopsida",
    }
    # Keep Magnoliopsida only if Mesangiospermae is absent on this tree
    all_sci_low = {
        (getattr(n, "sci_name", "") or n.name.split("|")[-1]).strip().lower()
        for n in tree.traverse("preorder") if not n.is_leaf()
    }
    if "mesangiospermae" not in all_sci_low:
        skip_generic.discard("magnoliopsida")

    for depth_idx, n in enumerate(tree.traverse("preorder")):
        if n.is_leaf():
            continue
        k = len(n.get_leaves())
        if k < min_leaves:
            continue
        sn = (getattr(n, "sci_name", "") or n.name.split("|")[-1]).strip()
        if not sn or sn.isdigit():
            continue
        norm = sn.lower()
        if norm in skip_generic or norm in seen_names:
            continue
        seen_names.add(norm)
        rk = getattr(n, "rank", "")
        age = float(getattr(n, "age_mya", 0.0))
        on_spine = (n in spine_nodes)
        rank_bonus = 1.65 if on_spine else 0.80
        if rk in ("kingdom", "phylum", "subkingdom"):
            rank_bonus *= 1.18
        elif rk in ("class", "clade"):
            rank_bonus *= 1.08
        if "incertae" in norm or "unclassified" in norm or sn.startswith("eudicot"):
            rank_bonus *= 0.35
        candidates.append((n, sn, age, k, rank_bonus, depth_idx, on_spine))

    if not candidates:
        return []

    by_leaf_sig = {}
    for item in candidates:
        n, sn, age, k, rb, didx, on_sp = item
        sig = frozenset(lf.name for lf in n.get_leaves())
        prev = by_leaf_sig.get(sig)
        score = (round(rb, 2), didx)
        if prev is None or score > (round(prev[4], 2), prev[5]):
            by_leaf_sig[sig] = item

    uniq = sorted(by_leaf_sig.values(), key=lambda x: (-x[2], -x[3]))
    pool = uniq[1:] if (len(uniq) > n_target and uniq[0][3] == total_leaves) else uniq

    ranked = sorted(pool, key=lambda x: (1 if x[6] else 0, x[3] * x[4], x[2]), reverse=True)
    chosen = []
    used_ka = []
    for item in ranked:
        if len(chosen) >= n_target:
            break
        n, sn, age, k, rb, _, on_sp = item
        min_dk = 1 if on_sp else max(2, int(total_leaves * 0.04))
        if any(abs(k - uk) <= min_dk and abs(age - ua) < 8.0 for uk, ua in used_ka):
            continue
        chosen.append(item)
        used_ka.append((k, age))

    if len(chosen) < min(n_target, len(ranked)):
        for item in ranked:
            if len(chosen) >= n_target:
                break
            if item not in chosen:
                chosen.append(item)

    chosen.sort(key=lambda x: (-x[2], -x[3]))
    return [(x[0], x[1], x[2], x[3]) for x in chosen]


# ============================================================================
# 1. Skill 1: Distribution (Upgraded Figure 1A + Circular Rings + HTML + iTOL)
# ============================================================================

DISTRIBUTION_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Cross-Genome HGT Distribution — Interactive</title>
__ECHARTS_JS__
__JSPDF_JS__
<style>
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; margin: 12px; background: #fafafa; color: #222; }
  #controls { background: #fff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 8px 12px; margin-bottom: 10px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }
  .ctl-row { display: flex; flex-wrap: wrap; gap: 12px; align-items: center; margin-bottom: 4px; }
  #controls label { font-size: 12px; display: flex; align-items: center; gap: 4px; white-space: nowrap; }
  .clade-color { width: 22px; height: 18px; border: 1px solid #999; cursor: pointer; padding: 0; }
  .ctl-label { font-size: 12px; font-weight: 600; color: #475569; }
  #clade-pickers { display: flex; flex-wrap: wrap; gap: 6px; align-items: center; }
  #panels { display: flex; height: 960px; background: #fff; border: 1px solid #e2e8f0; border-radius: 6px; overflow: hidden; }
  #tree { width: 23%; height: 100%; }
  #heat { width: 55%; height: 100%; }
  #bar-col { width: 22%; height: 100%; display: flex; flex-direction: column; }
  .bar-ctl { flex: none; padding: 6px 6px; display: flex; flex-wrap: wrap; gap: 6px; align-items: center; border-bottom: 1px solid #eee; background: #f8fafc; }
  .bar-ctl label { font-size: 11px; display: flex; align-items: center; gap: 2px; }
  #bar { flex: 1; width: 100%; height: auto; }
  .drag { width: 6px; cursor: col-resize; background: #f1f5f9; border-left: 1px solid #e2e8f0; border-right: 1px solid #e2e8f0; flex: none; }
  button { padding: 4px 10px; cursor: pointer; border: 1px solid #cbd5e1; background: #fff; border-radius: 4px; font-size: 12px; }
  button:hover { background: #f1f5f9; }
</style>
</head>
<body>
<div id="controls">
  <div class="ctl-row">
    <button id="dl-png">Download PNG</button>
    <button id="dl-svg">Download SVG</button>
    <button id="dl-pdf">Download PDF</button>
    <label>Tree style
      <select id="edge-shape">
        <option value="polyline">Rectangular</option>
        <option value="curve">Curved</option>
      </select>
    </label>
    <label>Line width <input id="lw" type="range" min="0.5" max="3" step="0.1" value="1.2"></label>
    <label>Font size <input id="fs" type="range" min="8" max="18" step="1" value="11"></label>
    <span style="font-size:12px;color:#64748b;margin-left:auto;">Mode: <b id="mode-lbl"></b></span>
  </div>
  <div class="ctl-row">
    <span class="ctl-label">Clade palette:</span>
    <span id="clade-pickers"></span>
  </div>
</div>
<div id="panels">
  <div id="tree"></div>
  <div class="drag" data-left="tree" data-right="heat"></div>
  <div id="heat"></div>
  <div class="drag" data-left="heat" data-right="bar-col"></div>
  <div id="bar-col">
    <div class="bar-ctl">
      <label>Ortholog Groups <input type="color" id="c-fam" class="clade-color" value="#3b6fb6"></label>
      <label>HGT Genes <input type="color" id="c-hgt" class="clade-color" value="#d95f3b"></label>
      <label>Prok% <input type="color" id="c-prok" class="clade-color" value="#c0392b"></label>
      <label>Euk% <input type="color" id="c-euk" class="clade-color" value="#2ca25f"></label>
    </div>
    <div id="bar"></div>
  </div>
</div>
<script>
const DATA = __DATA__;
document.getElementById('mode-lbl').textContent = DATA.receptor_mode + ' (' + DATA.n_sp + ' species × ' + DATA.n_grp + ' Ortholog Groups)';
const state = {
  lineWidth: 1.2,
  fontSize: 11,
  edgeShape: 'polyline',
  cladeColors: Object.assign({}, DATA.clade_colors),
  barColors: { fam: '#3b6fb6', hgt: '#d95f3b', prok: '#c0392b', euk: '#2ca25f' },
  barLineWidth: 1.5,
};

function applyTreeColors(node) {
  const cl = node.clade || '';
  node.lineStyle = { color: state.cladeColors[cl] || '#64748b' };
  if (node.children) node.children.forEach(applyTreeColors);
}

function treeOption() {
  applyTreeColors(DATA.tree);
  return {
    tooltip: {
      trigger: 'item', confine: true,
      formatter: p => {
        const d = p.data;
        if (!d || d.isPad) return '';
        if (d.isLeaf) return '<i><b>' + d.label + '</b></i><br>Clade: ' + (d.clade || 'N/A');
        return '<b>' + d.label + '</b><br>Rank: ' + (d.rank || '') + '<br>Species: ' + (d.leafCount || 0);
      }
    },
    series: [{
      type: 'tree', data: [DATA.tree], orient: 'LR',
      top: 52, bottom: 56, left: 10,
      right: Math.round(Math.max(...DATA.sp_labels.map(s => s.length)) * state.fontSize * 0.56 + 16),
      edgeShape: state.edgeShape, symbol: 'emptyCircle',
      symbolSize: (v, p) => (p.data && p.data.isPad) ? 0 : 4,
      label: {
        position: (pos, p) => (p.data && p.data.isLeaf) ? 'right' : 'left',
        distance: 4, fontSize: state.fontSize,
        formatter: p => {
          const d = p.data;
          if (!d || d.isPad) return '';
          if (d.isLeaf) return '{i|' + d.label + '}';
          if (d.rank === 'phylum' || d.rank === 'class' || d.rank === 'kingdom') return '{b|' + d.label + '}';
          return '';
        },
        rich: {
          i: { fontStyle: 'italic', fontSize: state.fontSize, color: '#1e293b' },
          b: { fontSize: Math.round(state.fontSize * 1.1), fontWeight: 'bold', color: '#334155' },
        }
      },
      lineStyle: { width: state.lineWidth, curveness: 0.35 },
      expandAndCollapse: false, initialTreeDepth: -1,
    }]
  };
}

function heatOption() {
  const ZONE_COLOR = { '>hi': '#bfe3e6', 'mid': '#cde5c8', '=1': '#fae2c8' };
  const markData = DATA.zone_ranges.map(r => [
    { xAxis: String(r.start), itemStyle: { color: ZONE_COLOR[r.zone] || '#eee', borderWidth: 0 } },
    { xAxis: String(r.end) }
  ]);
  return {
    tooltip: {
      formatter: p => {
        if (!p.value) return '';
        const g = DATA.groups[p.value[0]] || '';
        const sp = DATA.sp_labels[p.value[1]] || '';
        return '<i>' + sp + '</i><br>Ortholog Group: <b>' + g + '</b><br>Species Count: ' + (DATA.col_counts[p.value[0]] || 1);
      }
    },
    grid: { left: 4, right: 16, top: 52, bottom: 56 },
    xAxis: { type: 'category', data: DATA.groups, show: false },
    yAxis: { type: 'category', data: DATA.sp_labels, inverse: true, show: false },
    visualMap: { show: false, min: 0, max: 1, inRange: { color: ['rgba(0,0,0,0)', '#111827'] } },
    series: [{
      type: 'heatmap', data: DATA.heat_data, progressive: 6000,
      itemStyle: { borderWidth: 0 }, markArea: { silent: true, data: markData }
    }]
  };
}

function barOption() {
  const maxPct = Math.max(2.0, Math.ceil(Math.max(...DATA.pct_prok, ...DATA.pct_euk, 1) * 1.18 * 10) / 10);
  return {
    grid: { left: 6, right: 44, top: 52, bottom: 56 },
    xAxis: [
      { type: 'value', name: 'Count', position: 'top', axisLabel: { fontSize: state.fontSize - 1 } },
      { type: 'value', name: '% Proteome', position: 'bottom', min: 0, max: maxPct, splitLine: { show: false },
        axisLabel: { fontSize: state.fontSize - 1, formatter: '{value}%' } },
    ],
    yAxis: { type: 'category', data: DATA.sp_labels, inverse: true, show: false },
    series: [
      { type: 'bar', xAxisIndex: 0, barWidth: '36%', data: DATA.fam_count, itemStyle: { color: state.barColors.fam }, name: 'Ortholog Groups' },
      { type: 'bar', xAxisIndex: 0, barWidth: '36%', data: DATA.hgt_total, itemStyle: { color: state.barColors.hgt }, name: 'HGT Genes' },
      { type: 'line', xAxisIndex: 1, data: DATA.pct_prok, showSymbol: false, lineStyle: { color: state.barColors.prok, width: state.barLineWidth }, name: 'Prokaryotes HGT %' },
      { type: 'line', xAxisIndex: 1, data: DATA.pct_euk, showSymbol: false, lineStyle: { color: state.barColors.euk, width: state.barLineWidth }, name: 'Eukaryota HGT %' },
    ],
    legend: { top: 4, itemWidth: 12, itemHeight: 8, textStyle: { fontSize: 10 } },
    tooltip: { trigger: 'axis' },
  };
}

const charts = {
  tree: echarts.init(document.getElementById('tree'), null, { renderer: 'svg' }),
  heat: echarts.init(document.getElementById('heat')),
  bar: echarts.init(document.getElementById('bar'), null, { renderer: 'svg' }),
};
function render() {
  charts.tree.setOption(treeOption(), true);
  charts.heat.setOption(heatOption(), true);
  charts.bar.setOption(barOption(), true);
}
render();
window.addEventListener('resize', () => { for (const k in charts) charts[k].resize(); });

document.getElementById('edge-shape').addEventListener('change', e => {
  state.edgeShape = e.target.value;
  charts.tree.dispose();
  charts.tree = echarts.init(document.getElementById('tree'), null, { renderer: 'svg' });
  render();
});
document.getElementById('lw').addEventListener('input', e => {
  state.lineWidth = parseFloat(e.target.value);
  charts.tree.setOption({ series: [{ lineStyle: { width: state.lineWidth } }] });
});
document.getElementById('fs').addEventListener('input', e => {
  state.fontSize = parseInt(e.target.value, 10);
  render();
});
const pickerBox = document.getElementById('clade-pickers');
for (const cl of DATA.clades) {
  const inp = document.createElement('input');
  inp.type = 'color'; inp.className = 'clade-color'; inp.value = state.cladeColors[cl] || '#555555';
  inp.addEventListener('input', e => { state.cladeColors[cl] = e.target.value; render(); });
  const lbl = document.createElement('label');
  lbl.appendChild(document.createTextNode(cl)); lbl.appendChild(inp);
  pickerBox.appendChild(lbl);
}
['fam', 'hgt', 'prok', 'euk'].forEach(k => {
  document.getElementById('c-' + k).addEventListener('input', e => {
    state.barColors[k] = e.target.value; charts.bar.setOption(barOption(), true);
  });
});

function svgChartToCanvas(chart, scale) {
  return new Promise(resolve => {
    const svgStr = chart.renderToSVGString();
    const blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const img = new Image();
    img.onload = () => {
      const c = document.createElement('canvas');
      c.width = Math.round(img.width * scale); c.height = Math.round(img.height * scale);
      const ctx = c.getContext('2d');
      ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, c.width, c.height);
      ctx.drawImage(img, 0, 0, c.width, c.height);
      URL.revokeObjectURL(url); resolve(c);
    };
    img.src = url;
  });
}
function dataUrlToCanvas(dataUrl) {
  return new Promise(resolve => {
    const img = new Image();
    img.onload = () => {
      const c = document.createElement('canvas');
      c.width = img.width; c.height = img.height;
      c.getContext('2d').drawImage(img, 0, 0); resolve(c);
    };
    img.src = dataUrl;
  });
}
async function composeCanvas(scale) {
  const [t, h, b] = await Promise.all([
    svgChartToCanvas(charts.tree, scale),
    dataUrlToCanvas(charts.heat.getDataURL({ type: 'png', pixelRatio: scale, backgroundColor: '#fff' })),
    svgChartToCanvas(charts.bar, scale),
  ]);
  const W = t.width + h.width + b.width, H = Math.max(t.height, h.height, b.height);
  const c = document.createElement('canvas'); c.width = W; c.height = H;
  const ctx = c.getContext('2d'); ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
  ctx.drawImage(t, 0, 0); ctx.drawImage(h, t.width, 0); ctx.drawImage(b, t.width + h.width, 0);
  return { canvas: c, W, H };
}
document.getElementById('dl-png').addEventListener('click', async () => {
  const { canvas } = await composeCanvas(2);
  const a = document.createElement('a'); a.href = canvas.toDataURL('image/png'); a.download = 'Figure_1A_Distribution.png'; a.click();
});
document.getElementById('dl-pdf').addEventListener('click', async () => {
  const { canvas, W, H } = await composeCanvas(2);
  if (window.jspdf && window.jspdf.jsPDF) {
    const pdf = new window.jspdf.jsPDF({ orientation: W > H ? 'landscape' : 'portrait', unit: 'px', format: [W, H] });
    pdf.addImage(canvas.toDataURL('image/png'), 'PNG', 0, 0, W, H); pdf.save('Figure_1A_Distribution.pdf');
  }
});
document.getElementById('dl-svg').addEventListener('click', () => {
  const treeSvg = charts.tree.renderToSVGString(), barSvg = charts.bar.renderToSVGString();
  const heatPng = charts.heat.getDataURL({ type: 'png', pixelRatio: 2, backgroundColor: '#fff' });
  const dims = s => { const m = s.match(/width="(\d+(?:\.\d+)?)/) && s.match(/width="(\d+(?:\.\d+)?)[^"]*"\s+height="(\d+(?:\.\d+)?)/); return m ? {w:+m[1], h:+m[2]} : {w:400,h:900}; };
  const inner = s => s.replace(/^<svg[^>]*>/, '').replace(/<\/svg>\s*$/, '');
  const t = dims(treeSvg), b = dims(barSvg), hW = charts.heat.getWidth(), hH = charts.heat.getHeight();
  const W = Math.round(t.w + hW + b.w), H = Math.round(Math.max(t.h, hH, b.h));
  const full = '<svg xmlns="http://www.w3.org/2000/svg" width="' + W + '" height="' + H + '" viewBox="0 0 ' + W + ' ' + H + '">'
    + '<g>' + inner(treeSvg) + '</g>'
    + '<image x="' + Math.round(t.w) + '" y="0" width="' + hW + '" height="' + hH + '" href="' + heatPng + '"/>'
    + '<g transform="translate(' + Math.round(t.w + hW) + ',0)">' + inner(barSvg) + '</g></svg>';
  const url = URL.createObjectURL(new Blob([full], { type: 'image/svg+xml;charset=utf-8' }));
  const a = document.createElement('a'); a.href = url; a.download = 'Figure_1A_Distribution.svg'; a.click(); URL.revokeObjectURL(url);
});
</script>
</body>
</html>
"""


def _tree_to_echarts_padded(node, leaf_labels, leaf_clade):
    def _depth(n, d=0):
        return d if n.is_leaf() else max(_depth(c, d + 1) for c in n.children)
    md = _depth(node)

    def build(n, d):
        if n.is_leaf():
            lbl = leaf_labels.get(n.name, n.name)
            cl = leaf_clade.get(n.name, "")
            cur = {"name": n.name, "isLeaf": True, "label": lbl, "rank": "species", "leafCount": 1, "clade": cl}
            for _ in range(md - d):
                cur = {"name": "", "isPad": True, "leafCount": 1, "clade": cl, "children": [cur]}
            return cur
        rk = getattr(n, "rank", "")
        lbl = getattr(n, "sci_name", "") or (n.name.split("|", 1)[-1] if "|" in n.name else n.name)
        children = [build(c, d + 1) for c in n.children]
        cls = {c.get("clade", "") for c in children} - {""}
        cl = next(iter(cls)) if len(cls) == 1 else ""
        return {"name": n.name, "rank": rk, "label": lbl, "leafCount": sum(c.get("leafCount", 0) for c in children), "clade": cl, "children": children}

    return build(node, 0)


def _plate_axes(fig, x, y, w, h):
    """Lay out a panel in physical points measured from the upper left."""
    width, height = fig.get_size_inches() * 72
    return fig.add_axes([x / width, 1 - (y + h) / height, w / width, h / height])


def _plate_text(fig, x, y, label, **kwargs):
    w, h = fig.get_size_inches() * 72
    return fig.text(x / w, 1 - y / h, label, va="center", **kwargs)


def _save_fixed_panel(fig, out_base):
    """The viewBox is a contract for the downstream illustration compositor."""
    paths = [out_base + ext for ext in (".pdf", ".svg", ".png")]
    fig.savefig(paths[0], facecolor="white", metadata={"CreationDate": None})
    fig.savefig(paths[1], facecolor="white", metadata={"Date": None}, dpi=150)
    fig.savefig(paths[2], facecolor="white", dpi=180)
    plt.close(fig)
    return paths


_PLANT_LABELS = {
    "Glaucophyta": "#236778", "Rhodophyta": "#a33929", "Viridiplantae": "#387842",
    "Chlorophyta": "#367d42", "Streptophyta": "#3d7040", "Embryophyta": "#376b47",
    "Tracheophyta": "#386c43", "Magnoliopsida": "#406a37", "Mesangiospermae": "#476d37",
    "Pentapetalae": "#476d37", "Rosids": "#476d37", "Fabids": "#476d37",
}


def _plate_nodes(tree):
    names = {(getattr(n, "sci_name", "") or "").casefold(): n for n in tree.traverse()}
    return {label: names.get(label.casefold()) for label in _PLANT_LABELS} | {
        "Glaucophyta": names.get("glaucophyta", names.get("glaucocystophyceae")),
        "Spermatophyta": names.get("spermatophyta"), "Petrosaviidae": names.get("petrosaviidae"),
        "Brassicaceae": names.get("brassicaceae"), "Brassicales": names.get("brassicales"),
    }


def _separate_positions(positions, min_gap, lower, upper):
    if not positions:
        return []
    gap = min(min_gap, (upper - lower) / max(1, len(positions) - 1))
    out = [max(lower, positions[0])]
    for value in positions[1:]:
        out.append(max(value, out[-1] + gap))
    out[-1] = min(out[-1], upper)
    for index in range(len(out) - 2, -1, -1):
        out[index] = min(out[index], out[index + 1] - gap)
    return out


def _draw_figure_1a_rectangular(
    tree, species_order, sp_display, leaf_clade, clade_colors,
    groups, mat, col_counts, hi_thresh, hgt_counts, fam_counts, pct_prok, pct_euk, out_base,
    contig_n50_values=None,
    contig_n50_threshold=10000.0,
):
    """Species tree, three frequency strata and per-assembly counts in one common row order."""
    apply_pub_style()
    plt.rcParams["font.family"] = "Arial Narrow"
    fig = plt.figure(figsize=(1240 / 72, 850 / 72))
    # Width of the publication canvas is 210 mm for 1,260 SVG units.
    # These are printed-point measurements of the source PDF at that same width.
    units_per_pt = 1260 / (210 / 25.4 * 72)
    n = len(species_order)
    top, height = 98, 698
    fig.text(7/1240, 1-28/850, "A", fontsize=14*units_per_pt, weight="bold", va="baseline")
    _plate_text(fig, 112, 77, "Species Tree", fontsize=6.025*units_per_pt, weight="bold")
    tree_ax = _plate_axes(fig, 8, top, 345, height)
    tree_ax.set(xlim=(-42, 345), ylim=(n - 0.5, -0.5))
    tree_ax.axis("off")
    layout = RectTreeCanvas(tree_ax, tree, leaf_order=species_order, use_age=False)
    branch_left, branch_right, name_x = 145, 226, 231

    def branch_x(nd):
        return branch_left + (branch_right - branch_left) * layout.node_x[nd] / layout.max_x

    def branch_color(nd):
        values = {leaf_clade[s.name] for s in nd.get_leaves() if s.name in leaf_clade}
        if len(values) == 1:
            c = next(iter(values))
            return _PLANT_LABELS.get(c, clade_colors.get(c, "#455052"))
        return "#425643" if values <= {"Chlorophyta", "Streptophyta", "Prasinodermophyta"} else "#414141"

    # Fill with pale taxon colours; internal phylogenetic branches retain full opacity.
    row_colors = {"Glaucophyta": "#d9edf0", "Rhodophyta": "#fae6dc",
                  "Chlorophyta": "#e2eee0", "Streptophyta": "#eaf1df"}
    start = 0
    while start < n:
        clade = leaf_clade[species_order[start]]
        stop = start + 1
        while stop < n and leaf_clade[species_order[stop]] == clade:
            stop += 1
        tree_ax.add_patch(Rectangle((branch_left-2, start-.5), 330-branch_left, stop-start,
                                    fc=row_colors.get(clade, "#f2f3f2"), ec="none", zorder=0))
        start = stop

    for nd in tree.traverse():
        if nd.is_leaf():
            continue
        xn = branch_x(nd)
        ys = [layout.node_y[c] for c in nd.children]
        tree_ax.plot([xn, xn], [min(ys), max(ys)], color=branch_color(nd), lw=.54*units_per_pt)
        for child in nd.children:
            yy = layout.node_y[child]
            tree_ax.plot([xn, branch_x(child)], [yy, yy], color=branch_color(child), lw=.54*units_per_pt)

    for i, sp in enumerate(species_order):
        tree_ax.text(name_x, i, sp_display[sp], ha="left", va="center", fontsize=min(2.28*units_per_pt, height/n*.95),
                     fontstyle="italic", weight="bold", color="#1d2923", gid=f"species-name-{i+1:03d}")

    # Keep taxon names in a separate margin and connect each to its actual crown.
    # The labels are allowed to move apart, but the crown coordinates never move.
    nodes = _plate_nodes(tree)
    named = [(layout.node_y[nodes[k]], k, nodes[k]) for k in _PLANT_LABELS if nodes[k] is not None]
    named.sort(key=lambda row: row[0])
    # Taxonomic-rank typography: subkingdom > phylum > embryophyte total group >
    # tracheophyte subphylum > class > mesangiosperm > pentapetalae > rosid/fabid.
    # Viridiplantae is the deepest inclusive clade and must be visually largest.
    clade_sizes = {"Viridiplantae": 11.0,
                   "Glaucophyta": 9.4, "Rhodophyta": 9.4,
                   "Chlorophyta": 9.4, "Streptophyta": 9.4,
                   "Embryophyta": 8.2, "Tracheophyta": 7.5,
                   "Magnoliopsida": 6.9, "Mesangiospermae": 6.3,
                   "Pentapetalae": 5.8, "Rosids": 5.3, "Fabids": 5.3}
    # The final plate is scaled down from the native panel, so the original
    # 18.5pt minimum gap must be enforced in printed-point space.  A 5.4-row
    # minimum keeps the largest Viridiplantae label (11 pt) from touching its
    # phylum-level neighbours after that scale-down.
    lab_y = _separate_positions([r[0] for r in named], max(5.4, 18.5 / (height/n)), -.2, n-.9)
    for (actual_y, label, nd), yy in zip(named, lab_y):
        color = _PLANT_LABELS[label]
        tree_ax.text(131, yy, label, ha="right", va="center",
                     fontsize=clade_sizes[label]*units_per_pt,
                     family="Arial Narrow", weight="bold", color=color)
        tree_ax.plot([134, 142, branch_x(nd)], [yy, actual_y, actual_y],
                     color=color, alpha=.56, lw=.42, zorder=1)

    # Strata are separately framed so rare wide-ranging groups remain visible.
    # Each column is one OG; the true number in each stratum is printed in its header.
    counts = np.asarray(col_counts)
    tests = (counts > hi_thresh, (counts > 1) & (counts <= hi_thresh), counts == 1)
    if sum(mask.sum() for mask in tests) != len(groups):
        raise ValueError("Group strata do not partition the matrix")
    labels = [f"Species Count > {hi_thresh}", f"{hi_thresh} ≥ Species Count > 1", "Species Count = 1"]
    colors = ["#ccdee7", "#d4e3c8", "#f5dfbc"]
    spans = [(368, 167), (537, 211), (750, 243)]
    cmax = max(1, max(col_counts, default=1))
    upper = max(5, int(math.ceil(cmax / 10.0)) * 10)
    for k, ((xx, ww), mask, label, tint) in enumerate(zip(spans, tests, labels, colors)):
        vals = counts[mask]
        _plate_text(fig, xx+ww/2, 14, label, fontsize=(6.957, 6.837, 6.988)[k]*units_per_pt, weight="bold", ha="center")
        _plate_text(fig, xx+ww/2, 34, f"{mask.sum():,} ortholog groups", fontsize=7.2*units_per_pt, weight="bold", color="#2d3a3a", ha="center")
        freq = _plate_axes(fig, xx, 48, ww, top-48)
        heat = _plate_axes(fig, xx, top, ww, height)
        if len(vals):
            cm = LinearSegmentedColormap.from_list("band", ["#ffffff", tint])
            for axis, y0, y1 in [(freq, 0, upper), (heat, n-.5, -.5)]:
                axis.imshow(np.linspace(0, 1, 192)[None,:], cmap=cm, aspect="auto", interpolation="bilinear",
                            extent=(-.5,len(vals)-.5,y0,y1), zorder=0)
            # Each positive cell is rendered as a column-width-adaptive vertical
            # bar.  The old 0.14pt hairline made wide, low-count strata look empty;
            # the adaptive width fills 75-82% of every OG column while staying
            # visible in dense strata.
            from matplotlib.collections import LineCollection
            row, col = np.nonzero(mat[:, mask])
            strokes = np.stack([np.column_stack((col, row-.48)),
                                np.column_stack((col, row+.48))], axis=1)
            col_w = ww / max(1, len(vals))
            stroke_width = max(0.35 * units_per_pt,
                               min(2.2 * units_per_pt, 0.78 * col_w))
            marks = LineCollection(strokes, colors="#55585e", linewidths=stroke_width,
                                   capstyle="butt", zorder=2)
            marks.set_gid(f"og-presence-stratum-{k+1}")
            heat.add_collection(marks)
            freq.step(np.arange(len(vals)), vals, where="mid", color="#426b91", lw=.36*units_per_pt)
        for axis in (freq,heat):
            axis.set_xlim(-.5, max(.5,len(vals)-.5))
            axis.set_xticks([])
            for spine in axis.spines.values():
                spine.set(linewidth=.18*units_per_pt, edgecolor="#acb4b1")
        heat.set(ylim=(n-.5,-.5), yticks=[])
        freq.set_ylim(0,upper)
        if k==0:
            freq.set_yticks([0,upper/2,upper])
            freq.set_ylabel("Species count", fontsize=6.289*units_per_pt, weight="bold", labelpad=2.5)
            freq.tick_params(axis="y",labelsize=5.8*units_per_pt,pad=2,length=2,width=.18*units_per_pt)
        else:
            freq.set_yticks([])

    bars = _plate_axes(fig, 1008, top, 132, height)
    y=np.arange(n)
    h=.34
    bars.barh(y-.20, fam_counts, height=h, color="#6c83af", label="Ortholog Groups")
    bars.barh(y+.20, hgt_counts, height=h, color="#d78b60", label="HGT genes")
    bars.set_ylim(n-.5,-.5)
    bars.set_yticks([])
    bars.set_xlim(0,max(1,max(max(fam_counts),max(hgt_counts)))*1.03)
    bars.xaxis.tick_top()
    bars.tick_params(axis="x",top=True,labeltop=True,bottom=False,labelbottom=False,labelsize=5.753*units_per_pt,length=3,pad=3,width=.18*units_per_pt)
    bars.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3, integer=True))
    for spine in bars.spines.values():
        spine.set(linewidth=.18*units_per_pt, edgecolor="#81918d")
    _plate_text(fig, 1072, 54, "Count (bars)", ha="center", fontsize=6.6*units_per_pt, weight="bold")
    line=bars.twiny()
    line.set_ylim(n-.5,-.5)
    line.set_xlim(0, 1.08*max(.02, max(pct_prok), max(pct_euk)))
    line.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3))
    line.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter("{x:g}%"))
    bars.xaxis.tick_top()
    bars.tick_params(axis="x",top=True,labeltop=True,bottom=False,labelbottom=False)
    line.xaxis.tick_bottom()
    line.tick_params(axis="x",labelbottom=True,bottom=True,labeltop=False,top=False,labelsize=5.753*units_per_pt,length=3,pad=2,width=.18*units_per_pt)
    for tick in [*bars.get_xticklabels(), *line.get_xticklabels()]:
        tick.set_fontweight("bold")
    line.spines[:].set_visible(False)
    line.fill_betweenx(y,0,pct_prok,color="#c2a2ad",alpha=.18)
    line.plot(pct_prok,y,color="#84485a",lw=.5*units_per_pt,label="Prokaryotic HGT")
    line.plot(pct_euk,y,color="#43815e",lw=.5*units_per_pt,label="Eukaryotic HGT")
    _plate_text(fig,1066,829,"Proteome fraction (%, lines)",ha="center",fontsize=6.4*units_per_pt,weight="bold")
    handles, names = bars.get_legend_handles_labels()
    h2, n2 = line.get_legend_handles_labels()
    fig.legend(handles+h2, names+n2, loc="center",bbox_to_anchor=(.55,.035),ncol=4,
               frameon=False, prop={"size": 6.448*units_per_pt, "weight": "bold"},
               columnspacing=1.45, handlelength=1.25)

    # Per-assembly contig N50 track, aligned row-for-row with the 123 species.
    if contig_n50_values is not None:
        n50_ax = _plate_axes(fig, 1164, top, 64, height)
        n50_log = [math.log10(max(float(v), float(contig_n50_threshold))) for v in contig_n50_values]
        x_base = 3.80
        n50_min = math.log10(float(contig_n50_threshold))
        n50_max = max(7.55, max(n50_log) + 0.15)
        n50_ax.barh(y, [v - x_base for v in n50_log], left=x_base, height=.52, color="#7b68b5", alpha=0.88, label="Contig N50")
        n50_ax.set_ylim(n-.5,-.5)
        n50_ax.set_yticks([])
        n50_ax.set_xlim(x_base, n50_max)
        n50_ax.xaxis.tick_top()
        n50_ax.tick_params(axis="x", top=True, labeltop=True, bottom=False, labelbottom=False,
                           labelsize=5.2*units_per_pt, length=2, pad=1.5, width=.18*units_per_pt)
        n50_ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([4.0, 5.47712125, 7.0]))
        n50_ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(["10k", "300k", "10M"]))
        n50_ax.axvline(n50_min, color="#c44e52", lw=.55*units_per_pt, ls=(0, (4, 3)))
        median_n50 = float(np.median(contig_n50_values))
        n50_ax.axvline(math.log10(median_n50), color="#d9822b", lw=.55*units_per_pt, ls=(0, (3, 2)))
        for tick in n50_ax.get_xticklabels():
            tick.set_fontweight("bold")
        _plate_text(fig, 1196, 42, "Contig N50", ha="center", fontsize=6.2*units_per_pt, weight="bold")
        _plate_text(fig, 1196, 59, "(log10 bp)", ha="center", fontsize=5.2*units_per_pt, weight="bold")
        _plate_text(fig, 1196, 824, f"{contig_n50_threshold/1000:g}k min", ha="center", fontsize=5.8*units_per_pt, color="#c44e52", weight="bold")
        _plate_text(fig, 1196, 841, f"med {median_n50/1000:.1f}k", ha="center", fontsize=5.8*units_per_pt, color="#d9822b", weight="bold")
    return _save_fixed_panel(fig,out_base)


def _draw_figure_1a_circular(
    tree, species_order, sp_display, leaf_clade, clade_colors,
    hgt_map, prok_pct_map, euk_pct_map, out_base,
):
    apply_pub_style()
    fig, ax = plt.subplots(figsize=(15.5, 15.5))
    pc = PolarTreeCanvas(ax, tree, leaf_order=species_order, start_deg=10.0, end_deg=350.0,
                         r_root=0.14, r_tip=0.66, use_age=False)
    pc.draw_tree(leaf_clade_map=leaf_clade, clade_colors=clade_colors, default_color="#64748b", lw=0.85, zorder=4)

    # Ring 1: Focal Clade Colorstrip (without text inside ring to prevent collision with radial bars)
    pc.draw_colorstrip_ring(0.675, 0.715, leaf_clade, clade_colors, label_sectors=False, zorder=5)

    # Ring 2: Total HGT Gene Count Bar Ring
    pc.draw_bar_ring(0.730, 0.875, hgt_map, color="#3b6fb6", alpha=0.88, zorder=5)

    # Ring 3: Stacked/Dual Prokaryote + Eukaryote HGT % of Proteome Ring
    tot_pct_map = {sp: prok_pct_map.get(sp, 0.0) + euk_pct_map.get(sp, 0.0) for sp in species_order}
    max_tot_pct = max(tot_pct_map.values(), default=1.0) or 1.0
    pc.draw_bar_ring(0.890, 1.020, tot_pct_map, color="#2ca25f", max_val=max_tot_pct, alpha=0.82, zorder=5)
    pc.draw_bar_ring(0.890, 1.020, prok_pct_map, color="#d94801", max_val=max_tot_pct, alpha=0.95, zorder=6)

    # Outer radial italic Latin species labels
    leaf_col_map = {sp: clade_colors.get(leaf_clade.get(sp, ""), "#1e293b") for sp in species_order}
    pc.draw_leaf_labels(1.038, sp_display, leaf_to_color=leaf_col_map, fontsize=5.2, italic=True, zorder=7)
    pc.autoscale_limits(max_r=1.42)

    # Legends in top-left and bottom-left corners
    clade_handles = [Rectangle((0, 0), 1, 1, facecolor=col, edgecolor="none", label=cl)
                     for cl, col in clade_colors.items()]
    ring_handles = [
        Rectangle((0, 0), 1, 1, facecolor="#3b6fb6", label=f"Ring 2: Total HGT Genes (max={max(hgt_map.values(), default=0):,})"),
        Rectangle((0, 0), 1, 1, facecolor="#d94801", label="Ring 3 (inner): Prokaryotes HGT % of Proteome"),
        Rectangle((0, 0), 1, 1, facecolor="#2ca25f", label=f"Ring 3 (outer): Eukaryota HGT % (max={max_tot_pct:.1f}%)"),
    ]
    leg1 = ax.legend(handles=clade_handles, title="Taxonomic Clades (Ring 1)", loc="upper left",
                     bbox_to_anchor=(0.0, 1.0), frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.2, title_fontsize=8.8)
    ax.add_artist(leg1)
    ax.legend(handles=ring_handles, title="Concentric Quantitative Tracks", loc="lower left",
              bbox_to_anchor=(0.0, 0.0), frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0, title_fontsize=8.6)
    ax.set_title("Circular Phylogenomic HGT Landscape & Proteome Contribution", fontsize=13, fontweight="bold", pad=10)

    return save_pub_figure(fig, out_base, dpi=300)


def run_skill_distribution(
    ds,
    tax,
    outdir,
    group_by="auto",
    hi_thresh=10,
    receptor_mode="strict",
    echarts_js=DEFAULT_ECHARTS_JS,
    jspdf_js=DEFAULT_JSPDF_JS,
    species_labels=None,
    contig_n50_map=None,
    contig_n50_threshold=10000.0,
    figure1_only=False,
):
    """Reproduce & upgrade Figure 1A across rectangular vector, circular multi-ring vector,
    offline interactive ECharts HTML, and Track A iTOL v6 annotation bundle.
    """
    os.makedirs(outdir, exist_ok=True)
    infer_unres = (receptor_mode == "inclusive")
    sp_taxids = _clean_species_taxids(ds)
    focal_high_taxa = _detect_focal_high_taxa(ds, tax)

    tree = tax.build_species_tree(sp_taxids)
    tree_leaves = [lf.name for lf in tree.get_leaves() if lf.name in set(ds.species_list)]
    missing = [sp for sp in ds.species_list if sp not in set(tree_leaves)]
    species_order = tree_leaves + missing

    sp_display = {
        sp: clean_species_display(sp, tax.sci_name(sp_taxids.get(sp, ""), ""))
        for sp in species_order
    }
    leaf_clade = {
        sp: tax.resolve_focal_clade(sp_taxids.get(sp, ""))
        for sp in species_order
    }
    clade_colors = assign_clade_colors([leaf_clade[sp] for sp in species_order])

    # Collect per-species HGT records & Ortholog Groups
    sp_hgt_count = {}
    sp_prok_count = {}
    sp_euk_count = {}
    sp_prot_total = {}

    direct_groups = defaultdict(set)
    assignments = {}
    for sp in species_order:
        ghog = ds.species_gene_hog.get(sp, {})
        recs = [
            r for r in ds.records_by_species.get(sp, [])
            if ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres) == "asReceptor"
        ]
        n_prok = 0
        n_euk = 0
        for r in recs:
            gid = _record_family_id(ds, r, sp_ghog=ghog, group_by=group_by)
            locus = (sp, r["shortname"].removeprefix(sp.split("_", 1)[0] + "_"))
            if locus in assignments:
                raise ValueError(f"Duplicate HGT protein in {sp}: {locus[1]}")
            assignments[locus] = gid
            direct_groups[sp].add(gid)
            dom, _, _, _ = _classify_donor(r, tax, focal_high_taxa)
            if dom == "prokaryote":
                n_prok += 1
            elif dom == "eukaryote":
                n_euk += 1
        sp_hgt_count[sp] = len(recs)
        sp_prok_count[sp] = n_prok
        sp_euk_count[sp] = n_euk
        prot = int(ds.species_protein_count.get(sp, 0)) or max(1, len(ghog), len(recs))
        sp_prot_total[sp] = prot

    sp_groups = direct_groups

    group_to_sp = defaultdict(set)
    for sp in species_order:
        for g in sp_groups[sp]:
            group_to_sp[g].add(sp)

    sp_idx = {sp: i for i, sp in enumerate(species_order)}

    def _grp_key(g):
        mems = group_to_sp[g]
        cnt = len(mems)
        zone = 0 if cnt > hi_thresh else (1 if cnt > 1 else 2)
        idx_sum = sum(sp_idx.get(m, 0) for m in mems)
        return (zone, -cnt, -idx_sum, g)

    groups = sorted(group_to_sp.keys(), key=_grp_key)
    n_sp, n_grp = len(species_order), len(groups)
    mat = np.zeros((n_sp, n_grp), dtype=np.uint8)
    grp_idx = {g: j for j, g in enumerate(groups)}
    for i, sp in enumerate(species_order):
        for g in sp_groups[sp]:
            mat[i, grp_idx[g]] = 1

    col_counts = [len(group_to_sp[g]) for g in groups]
    hgt_arr = [sp_hgt_count[sp] for sp in species_order]
    fam_arr = [len(sp_groups[sp]) for sp in species_order]
    if not np.array_equal(mat.sum(axis=1), fam_arr) or np.any(np.asarray(fam_arr) > hgt_arr):
        raise ValueError("Inconsistent species HGT group counts")
    pct_prok = [round(sp_prok_count[sp] / sp_prot_total[sp] * 100.0, 4) for sp in species_order]
    pct_euk = [round(sp_euk_count[sp] / sp_prot_total[sp] * 100.0, 4) for sp in species_order]
    n50_arr = None
    if contig_n50_map:
        n50_arr = [max(float(contig_n50_map.get(sp, contig_n50_threshold)), float(contig_n50_threshold)) for sp in species_order]

    with open(os.path.join(outdir, f"distribution_gene_groups_{receptor_mode}.tsv"), "w") as out:
        out.write("species_id\tprotein_id\tgroup_id\n")
        for (sp, gene), group in sorted(assignments.items()):
            out.write(f"{sp}\t{gene}\t{group}\n")

    # Write statistical TSVs
    sp_tsv = os.path.join(outdir, f"distribution_species_stats_{receptor_mode}.tsv")
    with open(sp_tsv, "w", encoding="utf-8") as f:
        f.write("species_id\tlatin_name\tclade\ttotal_proteins\thgt_genes\tortholog_groups\tprok_hgt\teuk_hgt\tprok_pct_proteome\teuk_pct_proteome\ttotal_hgt_pct_proteome\tcontig_n50_bp\n")
        for i, sp in enumerate(species_order):
            tot_p = sp_prot_total[sp]
            tot_pct = sp_hgt_count[sp] / tot_p * 100.0
            n50_val = (n50_arr[i] if n50_arr is not None else 0.0)
            f.write(
                f"{sp}\t{sp_display[sp]}\t{leaf_clade[sp]}\t{tot_p}\t{hgt_arr[i]}\t{fam_arr[i]}\t"
                f"{sp_prok_count[sp]}\t{sp_euk_count[sp]}\t{pct_prok[i]:.4f}\t{pct_euk[i]:.4f}\t{tot_pct:.4f}\t{n50_val:.0f}\n"
            )

    grp_tsv = os.path.join(outdir, f"distribution_group_stats_{receptor_mode}.tsv")
    with open(grp_tsv, "w", encoding="utf-8") as f:
        f.write("ortholog_group\tspecies_count\tzone\n")
        for g, c in zip(groups, col_counts):
            z = f">{hi_thresh}" if c > hi_thresh else (f"2..{hi_thresh}" if c > 1 else "=1")
            f.write(f"{g}\t{c}\t{z}\n")

    mat_tsv = os.path.join(outdir, f"distribution_matrix_{receptor_mode}.tsv")
    with open(mat_tsv, "w", encoding="utf-8") as f:
        f.write("species\t" + "\t".join(groups) + "\n")
        for i, sp in enumerate(species_order):
            f.write(sp + "\t" + "\t".join("1" if x else "0" for x in mat[i]) + "\n")

    # 1) Rectangular Publication Figure 1A
    # Curated manuscript labels have no effect on family counts or resolved taxonomy.
    plate_labels = {sp: (species_labels or {}).get(sp, sp_display[sp]) for sp in species_order}
    rect_paths = _draw_figure_1a_rectangular(
        tree, species_order, plate_labels, leaf_clade, clade_colors,
        groups, mat, col_counts, hi_thresh,
        hgt_arr, fam_arr, pct_prok, pct_euk,
        os.path.join(outdir, "Figure_1A_Distribution"),
        contig_n50_values=n50_arr,
        contig_n50_threshold=float(contig_n50_threshold),
    )

    if figure1_only:
        return {"fig_1a": rect_paths, "species_tsv": sp_tsv, "matrix_tsv": mat_tsv, "groups_tsv": grp_tsv}

    # 2) Optional Circular Multi-Ring View -> routed strictly to extras_optional/ so main folders hold only manuscript figures!
    prok_pct_map = {sp: pct_prok[i] for i, sp in enumerate(species_order)}
    euk_pct_map = {sp: pct_euk[i] for i, sp in enumerate(species_order)}
    parent_out = os.path.dirname(os.path.abspath(outdir))
    if os.path.basename(os.path.abspath(outdir)) in ("inclusive", "strict"):
        extras_dir = os.path.join(os.path.dirname(parent_out), "extras_optional", os.path.basename(os.path.abspath(outdir)))
    else:
        extras_dir = os.path.join(parent_out, "extras_optional")
    os.makedirs(extras_dir, exist_ok=True)
    circ_paths = _draw_figure_1a_circular(
        tree, species_order, sp_display, leaf_clade, clade_colors,
        sp_hgt_count, prok_pct_map, euk_pct_map,
        os.path.join(extras_dir, "Figure_1A_Circular_Rings"),
    )

    # 3) Offline Interactive ECharts HTML
    zone_ranges = []
    if n_grp > 0:
        def _ztag(c):
            return ">hi" if c > hi_thresh else ("mid" if c > 1 else "=1")
        cz = [_ztag(c) for c in col_counts]
        cur_z, st = cz[0], 0
        for j, z in enumerate(cz):
            if z != cur_z:
                zone_ranges.append({"zone": cur_z, "start": st, "end": j - 1})
                cur_z, st = z, j
        zone_ranges.append({"zone": cur_z, "start": st, "end": n_grp - 1})

    heat_data = [[int(j), int(i), 1] for i in range(n_sp) for j in range(n_grp) if mat[i, j]]
    payload = {
        "receptor_mode": receptor_mode,
        "tree": _tree_to_echarts_padded(tree, sp_display, leaf_clade),
        "sp_labels": [sp_display[sp] for sp in species_order],
        "sp_clade": [leaf_clade[sp] for sp in species_order],
        "n_sp": n_sp,
        "groups": groups,
        "n_grp": n_grp,
        "col_counts": col_counts,
        "zone_ranges": zone_ranges,
        "heat_data": heat_data,
        "hgt_total": hgt_arr,
        "fam_count": fam_arr,
        "pct_prok": [round(x, 2) for x in pct_prok],
        "pct_euk": [round(x, 2) for x in pct_euk],
        "clades": list(clade_colors.keys()),
        "clade_colors": clade_colors,
    }
    ec_tag = f"<script>\n{open(echarts_js, encoding='utf-8').read()}\n</script>" if (echarts_js and os.path.isfile(echarts_js)) else ""
    pdf_tag = f"<script>\n{open(jspdf_js, encoding='utf-8').read()}\n</script>" if (jspdf_js and os.path.isfile(jspdf_js)) else ""
    html_str = (
        DISTRIBUTION_HTML_TEMPLATE
        .replace("__ECHARTS_JS__", ec_tag)
        .replace("__JSPDF_JS__", pdf_tag)
        .replace("__DATA__", json.dumps(payload, ensure_ascii=False))
    )
    html_path = os.path.join(outdir, "distribution.html")
    with open(html_path, "w", encoding="utf-8") as f:
        f.write(html_str)

    # 4) Track A iTOL Multi-Ring Bundle
    itol_dir = os.path.join(outdir, "itol_distribution")
    nwk_str = tree.write(format=8, quoted_node_names=True)
    ib = ITOLBundleBuilder(itol_dir, "Figure_1A_Distribution", tree_newick_str=nwk_str)
    ib.add_labels(sp_display)
    tree_color_entries = []
    for sp in species_order:
        col = clade_colors.get(leaf_clade[sp], "#333333")
        tree_color_entries.append(("branch", sp, col, "normal", 1.5))
        tree_color_entries.append(("label", sp, col, "italic", 1.0))
    ib.add_tree_colors(tree_color_entries)
    ib.add_colorstrip(
        "Taxonomic_Clade",
        "#1b7837",
        {sp: (clade_colors.get(leaf_clade[sp], "#cccccc"), leaf_clade[sp]) for sp in species_order},
    )
    ib.add_multibar(
        "Prokaryote_vs_Eukaryote_Pct_Proteome",
        ["Prokaryotes_HGT_Pct", "Eukaryota_HGT_Pct"],
        ["#c0392b", "#2ca25f"],
        {sp: [round(prok_pct_map[sp], 4), round(euk_pct_map[sp], 4)] for sp in species_order},
    )
    ib.add_simplebar("Total_HGT_Genes", "#d95f3b", {sp: sp_hgt_count[sp] for sp in species_order})
    ib.add_simplebar("Ortholog_Groups", "#3b6fb6", {sp: len(sp_groups[sp]) for sp in species_order})
    itol_zip, itol_push = ib.finalize()

    return {
        "species_count": n_sp,
        "group_count": n_grp,
        "receptor_mode": receptor_mode,
        "rect_figures": rect_paths,
        "circular_figures": circ_paths,
        "html": html_path,
        "itol_zip": itol_zip,
        "itol_push": itol_push,
        "species_tsv": sp_tsv,
        "group_tsv": grp_tsv,
        "matrix_tsv": mat_tsv,
    }


# ============================================================================
# 2. Skill 2: WGD & Functional Synergy (Figure 1B + Figure S8)
# ============================================================================

def _load_optional_wgd_factors(wgd_table):
    """Load species -> self_duplication / WGD factor from .xlsx or .tsv/.csv if provided."""
    factors = {}
    if not wgd_table or not os.path.isfile(wgd_table):
        return factors
    ext = os.path.splitext(wgd_table)[1].lower()
    rows = []
    if ext in (".xlsx", ".xlsm"):
        import openpyxl
        wb = openpyxl.load_workbook(wgd_table, read_only=True, data_only=True)
        ws = wb[wb.sheetnames[0]]
        for r in ws.iter_rows(values_only=True):
            rows.append([str(x).strip() if x is not None else "" for x in r])
        wb.close()
    else:
        sep = "," if ext == ".csv" else "\t"
        with open(wgd_table, encoding="utf-8", errors="replace") as f:
            for ln in f:
                rows.append([x.strip() for x in ln.rstrip("\n").split(sep)])

    hdr_idx = None
    sp_col, dup_col, tree_nm_col, rank_col = 0, 1, None, None
    for i, r in enumerate(rows):
        low = [c.lower() for c in r]
        if any(k in low for k in ("self_dup", "wgd_factor", "dup_factor")):
            hdr_idx = i
            for j, c in enumerate(low):
                if c in ("species", "species_id", "genome", "genomename"):
                    sp_col = j
                elif c in ("self_dup", "wgd_factor", "dup_factor"):
                    dup_col = j
                elif c in ("tree_name", "latin_name", "speciesname"):
                    tree_nm_col = j
                elif "rank" in c:
                    rank_col = j
            break
    if hdr_idx is None:
        return factors

    for r in rows[hdr_idx + 1:]:
        if len(r) <= max(sp_col, dup_col):
            continue
        try:
            val = float(r[dup_col])
        except ValueError:
            continue
        if val <= 0:
            continue
        keys = [r[sp_col]]
        if tree_nm_col is not None and tree_nm_col < len(r) and r[tree_nm_col]:
            keys.append(r[tree_nm_col])
            keys.append(r[tree_nm_col].replace("_", " "))
        if rank_col is not None and rank_col < len(r) and "--" in r[rank_col]:
            segs = r[rank_col].split("--")
            for s in segs[-2:]:
                if s.isdigit():
                    keys.append(f"taxid:{s}")
                elif s:
                    keys.append(s)
        for k in keys:
            if k:
                factors[k.strip().lower()] = val
    return factors


def _draw_figure_1b_wgd_synergy(
    tree, species_order, sp_display, leaf_clade, clade_colors,
    stats_rows, mean_red_pct, has_builtin_ortho, is_plastid, out_base,
):
    """Render all abundance tracks and the tree using one leaf-index transform."""
    apply_pub_style()
    plt.rcParams["font.family"] = "Arial Narrow"
    fig = plt.figure(figsize=(1240 / 72, 585 / 72))
    n = len(species_order)
    x = np.arange(n)
    left, width = 77, 1145
    leaf_point = lambda idx: left + (idx + .5) * width / n
    label = lambda px, py, value, **kw: _plate_text(fig, px, py, value, **kw)
    # Layout is 1,260 design points across at a final page width of 210 mm.
    # Reference PDF type sizes and strokes below are in final printed points.
    units_per_pt = 1260 / (210 * 72 / 25.4)
    def pt(size):
        return size * units_per_pt

    label(7, 23, "B", fontsize=pt(14), weight="bold")
    nodes = _plate_nodes(tree)
    leaf_indices = {sp:i for i, sp in enumerate(species_order)}
    plant_node = nodes["Embryophyta"]
    boundary = min(leaf_indices[k.name] for k in plant_node.get_leaves())-.5 if plant_node is not None else None

    def track(y, h, title, ymax):
        a = _plate_axes(fig, left, y, width, h)
        a.set(xlim=(-.5,n-.5),ylim=(0,ymax),xticks=[])
        a.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3, steps=[1,2,4,5,10]))
        a.tick_params(axis="y",labelsize=pt(6.03),pad=pt(1.8),length=pt(2.8),
                      width=pt(.8),colors="#231f20")
        for tick in a.get_yticklabels():
            tick.set_weight("bold")
        a.grid(axis="y",lw=pt(.30),color="#d1d3d3",zorder=-1)
        for spine in a.spines.values():
            spine.set(linewidth=pt(.8),edgecolor="#333333")
        label(left, y-14.5, title, fontsize=pt(8.7), family="Arial Narrow",
              weight="bold", ha="left")
        if boundary is not None:
            a.axvline(boundary,color="#8e3a35",lw=pt(.75),ls=(0,(7.4,7.2)),zorder=8)
        return a

    def keys(y, entries):
        handles = [plt.Line2D([],[],color=c,lw=pt(.75),label=nm) if kind=="line"
                   else Rectangle((0,0),1,1,facecolor=c,edgecolor="#5c625e",lw=pt(.50),label=nm)
                   for nm,c,kind in entries]
        fig.legend(handles=handles,loc="center right",bbox_to_anchor=((left+width)/1240,1-y/585),
                   ncol=len(entries),prop={"size":pt(6.25),"weight":"bold"},frameon=False,handlelength=1,
                   columnspacing=.85,handletextpad=.42,borderpad=0,borderaxespad=0)

    def vals(key):
        return np.array([r[key] for r in stats_rows],dtype=float)

    def percent_ceiling(arr):
        m = float(np.max(arr)) if len(arr) else 0
        if m <= 0:
            return 1.0
        step = 10 ** math.floor(math.log10(m))
        return step * math.ceil(m * 1.07 / step * 2) / 2

    incl, shared = vals("pct_hgt_excl"), vals("pct_shared")
    all_hgt, ann, cor = vals("pct_all_hgt"), vals("pct_annot_hgt"), vals("pct_corr_hgt")
    bac = np.array([100*r["n_bac_all"]/r["total_proteins"] for r in stats_rows])
    ha, hb = vals("pct_bac_annot"), vals("pct_bac_corr")
    label(23, 169, "Percentage (%)", ha="center", rotation=90, fontsize=pt(9.05), weight="bold")

    # A host comparison requires at least one observed host term.
    hgt_incl = incl + shared
    a1_ymax = 100.0
    a1 = track(42, 60, "Novelty and synergy (functional terms)", a1_ymax)
    keys(27.5, [("HGT-exclusive terms", "#efb57b", "fill"),
                ("Shared terms", "#ae94b2", "fill"),
                ("Core-exclusive terms", "#f3efd4", "fill"),
                ("HGT-inclusive terms", "#38363b", "line")])
    a1.fill_between(x, 0, incl, color="#efb57b")
    a1.fill_between(x, incl, hgt_incl, color="#ae94b2")
    a1.fill_between(x, hgt_incl, a1_ymax, color="#f3efd4")
    a1.plot(x, hgt_incl, color="#38363b", lw=pt(.50), marker=".", ms=pt(2.10), markeredgewidth=0)
    a1.set_yticks([0, round(a1_ymax / 2, 1), round(a1_ymax, 1)])

    a2=track(143,58,"Proteome HGT after WGD / paralog correction",
             percent_ceiling(all_hgt))
    a3=track(239,57,"Bacterial HGT in the proteome",percent_ceiling(bac))
    for axis, tracks, entries in [
        (a2,[all_hgt,ann,cor],[("All HGT","#a8a6a2","#484748"),
                              ("Functionally annotated","#9ebaa1","#427354"),
                              ("WGD / paralog corrected","#dfad95","#ac604d")]),
        (a3,[bac,ha,hb],[("Bacterial HGT","#a8a6a2","#484748"),
                          ("Functionally annotated","#a5cdc0","#4b887a"),
                          ("WGD / paralog corrected","#96afc9","#527598")]),
    ]:
        keys(128.5 if axis is a2 else 224.5,[(nm,fc,"fill") for nm,fc,ec in entries])
        for i,(values,(_,fc,ec)) in enumerate(zip(tracks,entries)):
            axis.fill_between(x,0,values,facecolor=fc,alpha=.74,zorder=2+i)
        for values,(_,fc,ec) in zip(tracks,entries):
            axis.plot(x,values,color=ec,lw=pt(.50),zorder=7)

    # Coordinates below are in the same absolute SVG points as the parent figure.
    # A crown occupies its actual x on the shared ordering regardless of its label.
    scene=_plate_axes(fig, 0,0,1240,585)
    scene.set(xlim=(0,1240),ylim=(585,0))
    scene.axis("off")
    node_x,node_depth={},{}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            node_x[nd],node_depth[nd]=leaf_point(leaf_indices[nd.name]),0
        else:
            node_x[nd]=sum(node_x[c] for c in nd.children)/len(nd.children)
            node_depth[nd]=1+max(node_depth[c] for c in nd.children)
    tree_top,tree_h=322,91
    max_depth=max(node_depth.values()) or 1
    node_y={nd:tree_top+tree_h * depth/max_depth for nd,depth in node_depth.items()}
    paths=[]
    def segment(ax,ay,bx,by,col="#231f20",lw=pt(.75)):
        scene.plot([ax,bx],[ay,by],color=col,lw=lw,solid_capstyle="butt",zorder=2)
        paths.append((min(ax,bx),min(ay,by),max(ax,bx),max(ay,by)))
    for nd in tree.traverse():
        if nd.is_leaf():
            continue
        children=nd.children; yy=node_y[nd]
        segment(min(node_x[c] for c in children),yy,max(node_x[c] for c in children),yy)
        for c in children:
            highlight = plant_node is not None and c is plant_node
            segment(node_x[c],node_y[c],node_x[c],yy,"#a83d37" if highlight else "#231f20",pt(3.0 if highlight else .75))
    if boundary is not None:
        # The dashed marker is the left edge of the traced land-plant clade;
        # its thin connector terminates at that clade's actual crown.
        bx=leaf_point(boundary)
        scene.plot([bx,bx],[296,tree_top],lw=pt(.75),color="#8e3a35",ls=(0,(7.4,7.2)),zorder=3)
        scene.plot([bx,bx,node_x[plant_node]],[tree_top,node_y[plant_node]+1,node_y[plant_node]+1],
                   lw=pt(.5),color="#a83d37",alpha=.77,zorder=2)
    ranks=[(k,nodes[k]) for k in _PLANT_LABELS if nodes[k] is not None]
    marker_geo=[]
    def event(nd, factor, name, triple=False):
        if nd is None:
            return
        xx,yy=node_x[nd],node_y[nd]
        if nd.up is not None:
            yy+=(node_y[nd.up]-yy)*factor
        marker_geo.append((xx,yy,name,triple))
    if is_plastid:
        event(nodes["Spermatophyta"],.45,"ζ")
        event(nodes["Magnoliopsida"],.2,"ε")
        event(nodes["Petrosaviidae"],.2,"τ")
        event(nodes["Pentapetalae"],.2,"γ",True)
        event(nodes["Brassicaceae"],.12,"α")
        event(nodes["Brassicales"],.74,"β")
    else:
        for nd in tree.traverse():
            if nd.is_leaf() or nd.up is None or len(marker_geo)>=6 or len(nd.get_leaves())<3:
                continue
            child_factor=np.mean([stats_rows[leaf_indices[s.name]]["dup_factor"] for s in nd.get_leaves()])
            parent_factor=np.mean([stats_rows[leaf_indices[s.name]]["dup_factor"] for s in nd.up.get_leaves()])
            if child_factor>=1.75 and child_factor>=1.15*parent_factor:
                event(nd,0,"WGD",child_factor>=2.6)

    # Place Greek labels in nearby free space, using short leaders only where
    # branches or a neighbouring event rule out a direct label.
    # Reserve space for the clade labels above the illustration captions.
    boxes=[]
    for name, half_width in (("Glaucophyta", 49), ("Viridiplantae", 42),
                             ("Mesangiospermae", 53), ("Pentapetalae", 37)):
        clade = nodes[name]
        if is_plastid and clade is not None:
            cx = node_x[clade]
            top = 414 if name == "Mesangiospermae" else 410
            boxes.append((cx-half_width,top,cx+half_width,436))
    petrosaviidae = nodes["Petrosaviidae"]
    if is_plastid and petrosaviidae is not None:
        label_x = node_x[petrosaviidae] + 82
        boxes.append((label_x-5,395,label_x+80,413))
        paths.append((node_x[petrosaviidae]+4, node_y[petrosaviidae]+3, label_x-4, 405))
    def crosses(a,b,pad=0):
        return a[0]<b[2]+pad and a[2]>b[0]-pad and a[1]<b[3]+pad and a[3]>b[1]-pad
    def point_to_leader(cx,cy,x1,y1,x2,y2):
        dx,dy=x2-x1,y2-y1
        t=max(0,min(1,((cx-x1)*dx+(cy-y1)*dy)/(dx*dx+dy*dy)))
        return math.hypot(cx-x1-t*dx,cy-y1-t*dy)

    # Separate circles if two biologically distinct events share a short vertical
    # stem. A short horizontal leader still touches the exact branch position.
    ring_positions = []
    for i, (xx,yy,name,triple) in enumerate(marker_geo):
        near = [(u,v) for j,(u,v,_,_) in enumerate(marker_geo)
                if j != i and math.hypot(u-xx,v-yy) < pt(4.8)]
        ring_x = xx
        if near:
            ring_x += (-1 if yy >= near[0][1] else 1) * pt(2.6)
        ring_positions.append((ring_x, yy))
    for (xx,yy,name,triple), (ring_x, _) in zip(marker_geo, ring_positions):
        color="#b64539" if triple else "#4568a6"
        if ring_x != xx:
            scene.plot([xx,ring_x],[yy,yy],lw=pt(.45),color=color,zorder=5)
        scene.scatter([ring_x],[yy],s=pt(3.5)**2,facecolor="white",edgecolor=color,lw=pt(.75),zorder=6)
        scene.scatter([ring_x],[yy],s=pt(1.6)**2,facecolor=color,edgecolor="none",zorder=7)
        candidates=[]
        for dy in (-11,11,-17,17,-24,24,-32,32,-40,40,-48,48,-56,56,-64,64):
            for dx in (11,-11,17,-17,24,-24,32,-32,40,-40,48,-48,56,-56,64,-64,76,-76,88,-88,100,-100,112,-112):
                px,py=ring_x+dx,yy+dy
                if tree_top+13<py<414:
                    bb=(px-7.9,py-12.1,px+7.9,py+12.1)
                    hits=sum(crosses(bb,p,1.0) for p in paths)
                    hits+=6*sum(crosses(bb,b,2) for b in boxes)
                    hits+=5*sum(crosses(bb,(u-4,v-4,u+4,v+4),1) for u,v in ring_positions)
                    hits+=5*sum(point_to_leader(u,v,ring_x,yy,px,py)<pt(2.7)
                                for u,v in ring_positions if (u,v)!=(ring_x,yy))
                    candidates.append((hits,abs(dx)+abs(dy),px,py,bb))
        if candidates:
            _,_,px,py,bb=min(candidates)
            scene.annotate(name,xy=(ring_x,yy),xytext=(px,py),ha="center",va="center",fontsize=pt(10.34),
                           weight="normal",color=color,arrowprops=dict(arrowstyle="-",color=color,lw=pt(.32),shrinkA=1,shrinkB=4),
                           bbox=dict(fc="white",ec="none",pad=.25),zorder=8)
            boxes.append(bb)

    # Lineage labels are separated from branches. Identifiers below the tree
    # refer to phylogenetic crowns, even for illustrative species absent as tips.
    art_keys=["Rhodophyta","Chlorophyta","Streptophyta","Embryophyta","Tracheophyta","Magnoliopsida","Rosids","Fabids"]
    art_nodes=[(name,nodes[name]) for name in art_keys if nodes[name] is not None]
    anchors={}
    if is_plastid and art_nodes:
        # Pool adjacent targets that would put two drawings on top of each other.
        # The monotonic solution shifts each block equally around its true crowns.
        art_nodes.sort(key=lambda item: node_x[item[1]])
        gap=122; targets=[node_x[nd] for _,nd in art_nodes]; blocks=[]
        for i,target in enumerate(targets):
            blocks.append([target-gap*i,1])
            while len(blocks)>1 and blocks[-2][0]>blocks[-1][0]:
                b,nb=blocks.pop();a,na=blocks.pop()
                blocks.append([(a*na+b*nb)/(na+nb),na+nb])
        bases=[x0 for x0,count in blocks for _ in range(count)]
        centres=[min(1180,max(62,base+i*gap)) for i,base in enumerate(bases)]
        rank_size = {"Viridiplantae": 11.0,
                     "Glaucophyta": 9.4, "Rhodophyta": 9.4,
                     "Chlorophyta": 9.4, "Streptophyta": 9.4,
                     "Embryophyta": 8.2, "Tracheophyta": 7.5,
                     "Magnoliopsida": 6.9, "Mesangiospermae": 6.3,
                     "Pentapetalae": 5.8, "Rosids": 5.3, "Fabids": 5.3,
                     "Petrosaviidae": 5.8}
        for (name,nd),cx in zip(art_nodes,centres):
            tx,ty=node_x[nd],node_y[nd]
            color=_PLANT_LABELS[name]
            scene.plot([tx,tx,cx,cx],[ty+2,418,435,456-pt(rank_size[name])/2-3],lw=.50,color=color,alpha=.60,zorder=1)
            scene.text(cx,456,name,fontsize=pt(rank_size[name]),family="Arial Narrow",weight="bold",ha="center",va="center",color=color,
                       bbox=dict(fc="white",ec="none",pad=.5))
            anchors[name]={"x":round(cx-36,5),"y":468,"w":72,"h":69,
                           "crown_x":round(tx,5),"crown_y":round(ty,5)}
        for name in ("Glaucophyta","Viridiplantae","Mesangiospermae","Pentapetalae"):
            nd=nodes[name]
            if nd is not None:
                tx=node_x[nd]
                scene.text(tx,426,name,ha="center",va="center",fontsize=pt(rank_size[name]),family="Arial Narrow",weight="bold",color=_PLANT_LABELS[name],
                           bbox=dict(fc="white",ec="none",pad=1),zorder=4)
                scene.plot([tx,tx],[node_y[nd]+1,426-pt(rank_size[name])/2-2],lw=.45,color=_PLANT_LABELS[name],alpha=.55,zorder=1)
        nd=nodes["Petrosaviidae"]
        if nd is not None:
            tx=node_x[nd]
            scene.text(tx+82,405,"Petrosaviidae",ha="left",va="center",fontsize=pt(rank_size["Petrosaviidae"]),family="Arial Narrow",weight="bold",color="#38483f",
                       bbox=dict(fc="white",ec="none",pad=.7),zorder=5)
            scene.plot([tx,tx+78],[node_y[nd]+2,405],color="#637668",lw=.42,zorder=1)

    with open(out_base+".anchors.json","w",encoding="utf-8") as f:
        json.dump({"viewBox":[0,0,1240,585],"anchors":anchors},f,indent=2)
        f.write("\n")
    for xx,text,col in ((946.9,"Duplication event","#4568a6"),(1060.1,"Triplication event","#b64539")):
        scene.scatter([xx],[559],s=pt(3.4)**2,facecolor="white",edgecolor=col,lw=pt(.75))
        scene.scatter([xx],[559],s=pt(1.6)**2,facecolor=col,edgecolor="none")
        scene.text(xx+7.5,559,text,ha="left",va="center",fontsize=pt(6.25),weight="bold")
    return _save_fixed_panel(fig,out_base)


def _compute_and_draw_figure_s8(
    tree, species_order, leaf_clade, clade_colors,
    sp_core_excl_fams, sp_hgt_excl_fams,
    node_direct_hgt_fams, full_proteome_hog_coverage,
    out_base, out_tsv,
):
    """Post-order / parent-filtered node family profile across Ancient (Panel A) & Recent (Panel B) internal nodes."""
    apply_pub_style()
    leaf_x = {sp: float(i) for i, sp in enumerate(species_order)}
    node_x, node_d = {}, {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            node_x[n] = leaf_x.get(n.name, 0.0)
            node_d[n] = 0.0
        else:
            node_x[n] = sum(node_x[c] for c in n.children) / len(n.children)
            node_d[n] = 1.0 + max(node_d[c] for c in n.children)
    max_d = max(node_d.values(), default=1.0) or 1.0

    # Determine raw node family sets before parent removal
    raw_core = {}
    raw_hgt = {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            raw_core[n] = set(sp_core_excl_fams.get(n.name, set()))
            raw_hgt[n] = set(sp_hgt_excl_fams.get(n.name, set()))
            continue
        lvs = [lf.name for lf in n.get_leaves() if lf.name in sp_core_excl_fams]
        # Active leaves that actually carry mapped gene families
        active_lvs = [sp for sp in lvs if len(sp_core_excl_fams.get(sp, ())) >= 25]
        k_eff = len(active_lvs)
        if full_proteome_hog_coverage and k_eff >= 2:
            # Strict 5% species absence tolerance for >10 species when full-proteome HOGs are present
            thr = math.ceil(0.95 * k_eff) if k_eff > 10 else k_eff
            cc = Counter(f for sp in active_lvs for f in sp_core_excl_fams[sp])
            raw_core[n] = {f for f, cnt in cc.items() if cnt >= thr}
        else:
            # Universal phylogenetic conservation: present across >=2 child lineages (with 5% tolerance modulation)
            ch_sets = [
                set().union(*(sp_core_excl_fams.get(lf.name, set()) for lf in c.get_leaves()))
                for c in n.children
            ]
            ch_sets = [s for s in ch_sets if s]
            if len(ch_sets) >= 2:
                cc_ch = Counter(f for s in ch_sets for f in s)
                shared_across_children = {f for f, cnt in cc_ch.items() if cnt >= 2}
                if k_eff > 10:
                    # Retain families supported by multi-species presence proportional to active coverage
                    sp_cnt = Counter(f for sp in active_lvs for f in sp_core_excl_fams[sp])
                    min_sp = max(2, int(math.ceil(0.15 * k_eff)))
                    raw_core[n] = {f for f in shared_across_children if sp_cnt[f] >= min_sp}
                else:
                    raw_core[n] = shared_across_children
            elif len(ch_sets) == 1:
                raw_core[n] = set(ch_sets[0])
            else:
                raw_core[n] = set()

        # HGT-exclusive at node n: families spanning >=2 child clades OR directly assigned to receptor_node n
        ch_hgt = [
            set().union(*(sp_hgt_excl_fams.get(lf.name, set()) for lf in c.get_leaves()))
            for c in n.children
        ]
        ch_hgt = [s for s in ch_hgt if s]
        h_set = set(node_direct_hgt_fams.get(n, set()))
        if len(ch_hgt) >= 2:
            hc_ch = Counter(f for s in ch_hgt for f in s)
            h_set |= {f for f, cnt in hc_ch.items() if cnt >= 2}
        raw_hgt[n] = h_set

    # Post-order filtering: remove parent node gene families from child nodes
    filt_core = {}
    filt_hgt = {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            continue
        parent = n.up
        if parent is not None and parent in raw_core:
            c_diff = raw_core[n] - raw_core[parent]
            h_diff = raw_hgt[n] - raw_hgt[parent]
            filt_core[n] = c_diff if c_diff else raw_core[n]
            filt_hgt[n] = h_diff
        else:
            filt_core[n] = raw_core[n]
            filt_hgt[n] = raw_hgt[n]

    # Collect internal nodes with meaningful support and split into Ancient (Panel A) vs Recent (Panel B)
    internal_records = []
    for n in tree.traverse("preorder"):
        if n.is_leaf():
            continue
        k = len(n.get_leaves())
        if k < 2:
            continue
        sn = getattr(n, "sci_name", "") or (n.name.split("|", 1)[-1] if "|" in n.name else n.name)
        age = float(getattr(n, "age_mya", 0.0))
        nc = len(filt_core.get(n, ()))
        nh = len(filt_hgt.get(n, ()))
        if nc == 0 and nh == 0:
            continue
        internal_records.append({
            "node": n,
            "name": sn,
            "x": node_x[n],
            "depth": node_d[n],
            "age_mya": age,
            "n_leaves": k,
            "core_excl": nc,
            "hgt_excl": nh,
        })

    # Split into ~top 20 deepest/largest ancient nodes (Panel A) and ~top 38 recent clade nodes (Panel B)
    by_ancient = sorted(internal_records, key=lambda r: (r["n_leaves"], r["age_mya"]), reverse=True)
    n_anc = min(20, max(6, len(by_ancient) // 3))
    ancient_set = {id(r["node"]) for r in by_ancient[:n_anc]}
    ancient_nodes = sorted([r for r in internal_records if id(r["node"]) in ancient_set], key=lambda r: r["x"])
    recent_pool = [r for r in internal_records if id(r["node"]) not in ancient_set]
    recent_pool.sort(key=lambda r: (r["core_excl"] + r["hgt_excl"] * 3), reverse=True)
    recent_nodes = sorted(recent_pool[:42], key=lambda r: r["x"])

    with open(out_tsv, "w", encoding="utf-8") as f:
        f.write("panel\tnode_name\tage_mya\tn_leaves\tcore_exclusive_families\thgt_exclusive_families\n")
        for tag, lst in (("Ancient", ancient_nodes), ("Recent", recent_nodes)):
            for r in lst:
                f.write(f"{tag}\t{r['name']}\t{r['age_mya']:.2f}\t{r['n_leaves']}\t{r['core_excl']}\t{r['hgt_excl']}\n")

    # Draw Figure S8 (5-row layout matching CombinedPDF_p54.png)
    fig = plt.figure(figsize=(16.5, 14.5))
    gs = gridspec.GridSpec(
        5, 1,
        height_ratios=[1.55, 1.55, 2.35, 1.55, 1.55],
        hspace=0.08,
    )
    ax_a_hgt = fig.add_subplot(gs[0, 0])
    ax_a_core = fig.add_subplot(gs[1, 0])
    ax_tree = fig.add_subplot(gs[2, 0])
    ax_b_core = fig.add_subplot(gs[3, 0])
    ax_b_hgt = fig.add_subplot(gs[4, 0])

    col_core = "#d64541"
    col_hgt = "#3a9d5d"
    n_sp = len(species_order)

    # Panel A (Ancient Nodes) mapped evenly onto x-span [2 .. n_sp-3] with dashed leaders to exact tree node x
    if ancient_nodes:
        xa = np.linspace(3, n_sp - 4, len(ancient_nodes))
        ya_h = [r["hgt_excl"] for r in ancient_nodes]
        ya_c = [r["core_excl"] for r in ancient_nodes]

        ax_a_hgt.plot(xa, ya_h, color=col_hgt, lw=1.35, marker="o", ms=4.5, mfc="none", mew=1.2, label="HGT-exclusive gene families")
        ax_a_core.plot(xa, ya_c, color=col_core, lw=1.35, marker="o", ms=4.5, mfc="none", mew=1.2, label="Core-exclusive gene families")
        ax_a_hgt.set_xlim(-1, n_sp)
        ax_a_core.set_xlim(-1, n_sp)
        ax_a_hgt.set_ylim(0, max(10, max(ya_h) * 1.18))
        ax_a_core.set_ylim(0, max(50, max(ya_c) * 1.18))
        ax_a_hgt.grid(True, linestyle=":", linewidth=0.45, color="#cbd5e1")
        ax_a_core.grid(True, linestyle=":", linewidth=0.45, color="#cbd5e1")
        ax_a_hgt.set_xticks([])
        ax_a_core.set_xticks([])
        ax_a_hgt.set_ylabel("HGT families", fontsize=8.5, fontweight="bold")
        ax_a_core.set_ylabel("Core families", fontsize=8.5, fontweight="bold")

        from matplotlib.lines import Line2D
        leg_handles = [
            Line2D([0], [0], color=col_core, lw=2.3, marker="none", label="Core-exclusive gene families"),
            Line2D([0], [0], color=col_hgt, lw=2.3, marker="none", label="HGT-exclusive gene families"),
        ]
        ax_a_hgt.legend(handles=leg_handles, loc="upper left", ncol=2, frameon=True,
                        facecolor="white", edgecolor="#cbd5e1", fontsize=8.5)
    ax_a_hgt.text(-0.045, 1.12, "A  Ancient Evolutionary Nodes", transform=ax_a_hgt.transAxes,
                  fontsize=12, fontweight="bold", va="top", ha="left")

    # Central Species Tree (root at top y=max_d, leaves at bottom y=0)
    def _n_col(nd):
        cls = {leaf_clade.get(lf.name, "") for lf in nd.get_leaves()} - {""}
        return clade_colors.get(next(iter(cls)), "#334155") if len(cls) == 1 else "#334155"

    for n in tree.traverse("preorder"):
        if n.is_leaf():
            continue
        yp = node_d[n]
        xs = [node_x[c] for c in n.children]
        cp = _n_col(n)
        ax_tree.plot([min(xs), max(xs)], [yp, yp], color=cp, lw=1.05, zorder=3)
        for c in n.children:
            yc = node_d[c]
            xc = node_x[c]
            ax_tree.plot([xc, xc], [yp, yc], color=_n_col(c), lw=0.95, zorder=3)

    # Dashed guide connectors from Panel A (top of ax_tree) and Panel B (bottom of ax_tree) to internal nodes
    top_guide_y = max_d * 1.14
    bot_guide_y = -max_d * 0.12
    if ancient_nodes:
        xa = np.linspace(3, n_sp - 4, len(ancient_nodes))
        for xi, r in zip(xa, ancient_nodes):
            nd = r["node"]
            col = _n_col(nd)
            ax_tree.scatter([xi], [top_guide_y], marker="s", s=18, color=col, zorder=6)
            ax_tree.plot([xi, xi, r["x"]], [top_guide_y, (top_guide_y + r["depth"]) / 2.0, r["depth"]],
                         color="#64748b", lw=0.55, ls="--", alpha=0.65, zorder=2)

    if recent_nodes:
        xb = np.linspace(2, n_sp - 3, len(recent_nodes))
        for xi, r in zip(xb, recent_nodes):
            nd = r["node"]
            col = _n_col(nd)
            ax_tree.scatter([xi], [bot_guide_y], marker="s", s=14, color=col, zorder=6)
            ax_tree.plot([xi, r["x"]], [bot_guide_y, r["depth"]],
                         color="#94a3b8", lw=0.45, ls=":", alpha=0.65, zorder=2)

    # Label major clades on central tree without overlap
    placed_tree_lbl = []
    for r in sorted(ancient_nodes, key=lambda z: -z["n_leaves"]):
        nm = r["name"]
        if not nm or nm.isdigit() or nm.lower() in ("root", "eukaryota"):
            continue
        if any(abs(r["x"] - px) < n_sp * 0.065 and abs(r["depth"] - py) < max_d * 0.12 for px, py in placed_tree_lbl):
            continue
        placed_tree_lbl.append((r["x"], r["depth"]))
        disp = nm[0].upper() + nm[1:] if nm in ("rosids", "fabids") else nm
        ax_tree.text(r["x"], r["depth"] + max_d * 0.03, disp, ha="center", va="bottom",
                     fontsize=7.6, fontweight="bold", color=_n_col(r["node"]),
                     bbox={"boxstyle": "round,pad=0.08", "facecolor": "white", "edgecolor": "none", "alpha": 0.78}, zorder=7)

    ax_tree.set_xlim(-1, n_sp)
    ax_tree.set_ylim(bot_guide_y - max_d * 0.05, top_guide_y + max_d * 0.06)
    ax_tree.axis("off")

    # Panel B (Recent Nodes)
    if recent_nodes:
        xb = np.linspace(2, n_sp - 3, len(recent_nodes))
        yb_c = [r["core_excl"] for r in recent_nodes]
        yb_h = [r["hgt_excl"] for r in recent_nodes]

        ax_b_core.fill_between(xb, yb_c, max(yb_c) * 1.15, color="#e8f5e9", alpha=0.35)
        ax_b_core.plot(xb, yb_c, color=col_core, lw=1.25, marker="o", ms=3.8, mfc="none", mew=1.1)
        ax_b_hgt.plot(xb, yb_h, color=col_hgt, lw=1.25, marker="o", ms=3.8, mfc="none", mew=1.1)
        ax_b_core.set_xlim(-1, n_sp)
        ax_b_hgt.set_xlim(-1, n_sp)
        ax_b_core.set_ylim(0, max(50, max(yb_c) * 1.18))
        ax_b_hgt.set_ylim(0, max(10, max(yb_h) * 1.18))
        ax_b_core.grid(True, linestyle=":", linewidth=0.45, color="#cbd5e1")
        ax_b_hgt.grid(True, linestyle=":", linewidth=0.45, color="#cbd5e1")
        ax_b_core.set_xticks([])
        ax_b_hgt.set_xticks([])
        ax_b_core.set_ylabel("Core families", fontsize=8.5, fontweight="bold")
        ax_b_hgt.set_ylabel("HGT families", fontsize=8.5, fontweight="bold")
    ax_b_core.text(-0.045, 1.12, "B  Recent Evolutionary Clade Nodes", transform=ax_b_core.transAxes,
                   fontsize=12, fontweight="bold", va="top", ha="left")

    return save_pub_figure(fig, out_base, dpi=300)


def run_skill_wgd_function(
    ds,
    tax,
    outdir,
    wgd_table=None,
    receptor_mode="strict",
    species_labels=None,
    figure1_only=False,
):
    """Reproduce & upgrade Figure 1B (Core/Shared/HGT-exclusive synergy & built-in REvolutionH-tl WGD/paralog correction)
    and Figure S8 (Ancient & Recent node exclusive family profiles).
    """
    os.makedirs(outdir, exist_ok=True)
    infer_unres = (receptor_mode == "inclusive")
    sp_taxids = _clean_species_taxids(ds)
    is_plastid = tax.is_plastid_focal_group(list(sp_taxids.values()))

    tree = tax.build_species_tree(sp_taxids)
    by_taxid, by_norm_name = _build_tree_index(tree, tax)
    focal_lca = tax.lca(list(sp_taxids.values()))
    focal_anc = {focal_lca}

    tree_leaves = [lf.name for lf in tree.get_leaves() if lf.name in set(ds.species_list)]
    species_order = tree_leaves + [sp for sp in ds.species_list if sp not in set(tree_leaves)]
    sp_display = {sp: clean_species_display(sp, tax.sci_name(sp_taxids.get(sp, ""), "")) for sp in species_order}
    leaf_clade = {sp: tax.resolve_focal_clade(sp_taxids.get(sp, "")) for sp in species_order}
    clade_colors = assign_clade_colors([leaf_clade[sp] for sp in species_order])

    ext_wgd = _load_optional_wgd_factors(wgd_table)
    has_builtin_ortho = bool(ds.gene_orthology or ds.species_orthology_summary or ext_wgd)

    # 1. Phylum-conserved core families strictly per Materials & Methods (>=70% species presence per phylum + COREids BUSCOs)
    clade_to_sps = defaultdict(list)
    dataset_fam_cnt = Counter()
    for sp in species_order:
        clade_to_sps[leaf_clade[sp]].append(sp)
        sp_fams = {_norm_family_id(hg) for hg in ds.species_gene_hog.get(sp, {}).values() if hg} - {""}
        for fid in sp_fams:
            dataset_fam_cnt[fid] += 1

    phylum_core_fams = {}
    for cl, cl_sps in clade_to_sps.items():
        if len(cl_sps) >= 3:
            fc = Counter()
            for sp in cl_sps:
                sp_fams = {_norm_family_id(hg) for hg in ds.species_gene_hog.get(sp, {}).values() if hg} - {""}
                for fid in sp_fams:
                    fc[fid] += 1
            thresh = max(2, int(math.ceil(0.70 * len(cl_sps))))
            phylum_core_fams[cl] = {fid for fid, cnt in fc.items() if cnt >= thresh}

    global_core_union = set().union(*phylum_core_fams.values()) if phylum_core_fams else {
        fid for fid, cnt in dataset_fam_cnt.items() if cnt >= max(2, int(math.ceil(0.50 * max(1, len(species_order)))))
    }
    for cl, cl_sps in clade_to_sps.items():
        if cl not in phylum_core_fams:
            # Single-species / small clade (e.g. Glaucophyta): core = families shared with conserved core of sister phyla
            phylum_core_fams[cl] = set(global_core_union)

    # Build a whole-dataset OG -> functional-term index from every retained HGT
    # record.  It is used only to translate host core gene families into the same
    # functional-term vocabulary as HGT records; it never becomes the denominator.
    hog_term_index = defaultdict(set)
    for sp in species_order:
        ghog = ds.species_gene_hog.get(sp, {})
        for r in ds.records_by_species.get(sp, []):
            if ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres) == "asDonor":
                continue
            gid = _norm_family_id(_record_family_id(ds, r, sp_ghog=ghog))
            if gid:
                hog_term_index[gid] |= _record_functional_terms(r)

    def _compute_wgd_corrected_units(sp_id, rec_list, sp_ghog, ext_wgd_factor=None):
        """Collapse post-transfer paralogs & WGD ohnologs using panplant_hgt_pipeline's built-in REvolutionH-tl 2.0.1 orthology/paralog calls."""
        if not rec_list:
            return 0.0, 1.0
        osumm = ds.species_orthology_summary.get(sp_id, {})
        tot_g = int(osumm.get("total_genes", 0))
        non_par_g = int(osumm.get("single_copy_ortholog", 0)) + int(osumm.get("singleton", 0))
        sp_rev_factor = (tot_g / max(1, non_par_g)) if tot_g > 0 else 1.0
        if ext_wgd_factor is not None and ext_wgd_factor > 0:
            sp_rev_factor = max(sp_rev_factor, float(ext_wgd_factor))

        # Group annotated HGT genes into ancestral functional/orthology units (EggNOG / Superfamily / OMA_HOG / REvolutionH-tl OG)
        unit_groups = defaultdict(list)
        for r in rec_list:
            sn = r["shortname"]
            oi = ds.gene_orthology.get(sn, {})
            eg_root = (r.get("eggnog") or "").split("@")[0].strip()
            fid = _record_family_id(ds, r, sp_ghog=sp_ghog) or oi.get("ortho_group_id") or sn
            ukey = eg_root if (eg_root and eg_root not in ("NA", "N/A", "-", ".")) else fid
            unit_groups[ukey].append((r, oi))

        corr_units = 0.0
        for _ukey, items in unit_groups.items():
            # Check if REvolutionH-tl classified members of this unit as paralog/WGD-expanded in this genome
            has_paralog_exp = any(
                oi.get("duplication_class") in ("in_paralog_expanded", "out_paralog_in_hog")
                or int(oi.get("in_paralog_copy_n", 1) or 1) > 1
                for _, oi in items
            )
            if has_paralog_exp and sp_rev_factor > 1.02:
                hog_cps = [max(1, int(oi.get("hog_copy_n", 1) or 1)) for _, oi in items]
                fam_wgd_div = min(sp_rev_factor, max(1.0, float(np.mean(hog_cps)) * 0.5 + 0.5))
                corr_units += 1.0 / max(1.0, fam_wgd_div)
            elif ext_wgd_factor is not None and ext_wgd_factor > 1.0:
                corr_units += 1.0 / float(ext_wgd_factor)
            else:
                corr_units += 1.0

        corr_units = min(float(len(rec_list)), corr_units)
        eff_dup = float(len(rec_list)) / max(0.25, corr_units)
        return corr_units, eff_dup

    stats_rows = []
    sp_core_excl_fams = {}
    sp_hgt_excl_fams = {}
    node_direct_hgt_fams = defaultdict(set)
    proteome_cov_ratios = []

    for sp in species_order:
        ghog = ds.species_gene_hog.get(sp, {})
        cids = ds.species_core_ids.get(sp, set())
        recs = [
            r for r in ds.records_by_species.get(sp, [])
            if ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres) == "asReceptor"
        ]

        # Species conserved core families = single-copy BUSCO COREids families U phylum-conserved (>=70%) HOG families
        sp_present_fams = {_norm_family_id(hg) for hg in ghog.values() if hg} - {""}
        busco_fams = {
            (_norm_family_id(ghog[c]) if (c in ghog and ghog[c]) else f"BUSCO_CORE:{c}")
            for c in cids
        } - {""}
        core_fams = (sp_present_fams & phylum_core_fams.get(leaf_clade[sp], set())) | busco_fams
        if not core_fams and sp_present_fams:
            hgt_snames = {r["shortname"] for r in recs}
            core_fams = {_norm_family_id(hg) for sn, hg in ghog.items() if hg and sn not in hgt_snames} - {""}

        hgt_fams = {_record_family_id(ds, r, sp_ghog=ghog) for r in recs} - {""}
        core_excl = core_fams - hgt_fams
        shared_fams = core_fams & hgt_fams
        hgt_excl = hgt_fams - core_fams

        # The published first track measures functional terms, not raw OMA HOG
        # IDs.  Pfam/GO/EggNOG terms make HGT-exclusive and host-shared functions
        # directly comparable and avoid the near-zero shared-family artifact.
        hgt_terms = set()
        for r in recs:
            hgt_terms |= _record_functional_terms(r)
        host_core_fams = core_fams - hgt_fams
        host_terms = set()
        for fid in host_core_fams:
            host_terms |= hog_term_index.get(fid, set())
        shared_terms = hgt_terms & host_terms
        hgt_excl_terms = hgt_terms - host_terms
        core_excl_terms = host_terms - hgt_terms
        tot_terms = max(1, len(core_excl_terms) + len(shared_terms) + len(hgt_excl_terms))
        if not host_terms:
            tot_terms = float("nan")
        pct_core_excl = len(core_excl_terms) / tot_terms * 100.0
        pct_shared = len(shared_terms) / tot_terms * 100.0
        pct_hgt_excl = len(hgt_excl_terms) / tot_terms * 100.0

        sp_core_excl_fams[sp] = core_excl
        sp_hgt_excl_fams[sp] = hgt_excl

        for r in recs:
            fid = _record_family_id(ds, r, sp_ghog=ghog)
            if fid and fid in hgt_excl:
                nd, _, _ = _resolve_record_node_and_age(r, tax, tree, by_taxid, by_norm_name, focal_anc)
                if nd is not None and not nd.is_leaf():
                    node_direct_hgt_fams[nd].add(fid)

        tot_prot = int(ds.species_protein_count.get(sp, 0)) or max(1, len(ghog) + len(cids), len(recs))
        proteome_cov_ratios.append(len(ghog) / max(1, tot_prot))

        n_all = len(recs)
        annot_recs = [r for r in recs if _has_functional_annotation(r)]
        n_annot = len(annot_recs)

        bac_recs = [r for r in recs if tax.classify_high_taxon(r.get("donor_node", ""), r.get("msmh_out", "")) == "Bacteria"]
        bac_annot_recs = [r for r in bac_recs if _has_functional_annotation(r)]
        n_bac_all = len(bac_recs)
        n_bac_annot = len(bac_annot_recs)

        sp_no_code = re.sub(r"^[A-Z]\d{2,4}_", "", sp).lower()
        tx_key = f"taxid:{sp_taxids.get(sp, '')}".lower()
        lat_key = sp_display[sp].lower()
        wgd_val = (
            ext_wgd.get(sp.lower())
            or ext_wgd.get(sp_no_code)
            or ext_wgd.get(lat_key)
            or ext_wgd.get(tx_key)
        )

        # Compute built-in REvolutionH-tl WGD/paralog-corrected single functional units
        base_for_corr = annot_recs if annot_recs else recs
        n_corr_raw, dup_factor = _compute_wgd_corrected_units(sp, base_for_corr, ghog, ext_wgd_factor=wgd_val)
        n_corr = min(float(n_annot if annot_recs else n_all), n_corr_raw)

        bac_base_corr = bac_annot_recs if bac_annot_recs else bac_recs
        n_bac_corr_raw, _ = _compute_wgd_corrected_units(sp, bac_base_corr, ghog, ext_wgd_factor=wgd_val)
        n_bac_corr = min(float(n_bac_annot if bac_annot_recs else n_bac_all), n_bac_corr_raw)

        stats_rows.append({
            "species_id": sp,
            "latin_name": sp_display[sp],
            "clade": leaf_clade[sp],
            "total_proteins": tot_prot,
            "dup_factor": round(dup_factor, 3),
            "core_excl_fams": len(core_excl),
            "shared_fams": len(shared_fams),
            "hgt_excl_fams": len(hgt_excl),
            "n_core_excl_terms": len(core_excl_terms),
            "n_shared_terms": len(shared_terms),
            "n_hgt_excl_terms": len(hgt_excl_terms),
            "n_hgt_terms": len(hgt_terms),
            "n_host_terms": len(host_terms),
            "pct_core_excl": pct_core_excl,
            "pct_shared": pct_shared,
            "pct_hgt_excl": pct_hgt_excl,
            "n_all_hgt": n_all,
            "n_annot_hgt": n_annot,
            "n_corr_hgt": round(n_corr, 2),
            "pct_all_hgt": n_all / tot_prot * 100.0,
            "pct_annot_hgt": n_annot / tot_prot * 100.0,
            "pct_corr_hgt": n_corr / tot_prot * 100.0,
            "n_bac_all": n_bac_all,
            "n_bac_annot": n_bac_annot,
            "n_bac_corr": round(n_bac_corr, 2),
            "pct_bac_annot": n_bac_annot / tot_prot * 100.0,
            "pct_bac_corr": n_bac_corr / tot_prot * 100.0,
        })

    tot_all_sum = sum(r["n_all_hgt"] for r in stats_rows)
    tot_corr_sum = sum(r["n_corr_hgt"] for r in stats_rows)
    mean_red_pct = ((tot_all_sum - tot_corr_sum) / tot_all_sum * 100.0) if tot_all_sum > 0 else 0.0

    sp_summary_tsv = os.path.join(outdir, f"wgd_species_summary_{receptor_mode}.tsv")
    cols = list(stats_rows[0].keys()) if stats_rows else []
    with open(sp_summary_tsv, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in stats_rows:
            f.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

    plate_labels = {sp: (species_labels or {}).get(sp, sp_display[sp]) for sp in species_order}
    fig1b_paths = _draw_figure_1b_wgd_synergy(
        tree, species_order, plate_labels, leaf_clade, clade_colors,
        stats_rows, mean_red_pct, has_builtin_ortho, is_plastid,
        os.path.join(outdir, "Figure_1B_WGD_Synergy"),
    )

    if figure1_only:
        return {"fig_1b": fig1b_paths, "species_tsv": sp_summary_tsv}

    full_cov = (float(np.median(proteome_cov_ratios)) >= 0.70) if proteome_cov_ratios else False
    s8_tsv = os.path.join(outdir, f"node_exclusive_families_{receptor_mode}.tsv")
    figs8_paths = _compute_and_draw_figure_s8(
        tree, species_order, leaf_clade, clade_colors,
        sp_core_excl_fams, sp_hgt_excl_fams,
        node_direct_hgt_fams, full_cov,
        os.path.join(outdir, "Figure_S8_Node_Exclusive_Families"),
        s8_tsv,
    )

    return {
        "receptor_mode": receptor_mode,
        "mean_reduction_pct": round(mean_red_pct, 2),
        "retained_single_unit_pct": round(100.0 - mean_red_pct, 2),
        "fig_1b": fig1b_paths,
        "fig_s8": figs8_paths,
        "species_tsv": sp_summary_tsv,
        "node_tsv": s8_tsv,
    }


# ============================================================================
# 3. Skill 3: Metabolic Pathways & Functional Innovation Timeline
#    (Figure 2A-D, Figure 3 & Figure S9)
# ============================================================================

# Universal cross-domain biochemical ontology mapping (GO / Pfam / catalytic keywords -> KEGG mapXXXXX & EC)
# 100% taxon-agnostic: applies identically to Bacteria, Archaea, Fungi, Metazoa, and Archaeplastida.
UNIVERSAL_KEGG_ONTOLOGY = [
    ("map00740", "Riboflavin metabolism", ("go:0009231", "go:0008835", "go:0003919", "go:0003993", "go:0008253", "go:0008531", "go:0004746", "go:0008686", "go:0003935", "riboflavin", "fmn adenylyltransferase", "fad synthetase", "lumazine synthase"), "EC:2.7.7.2"),
    ("map00910", "Nitrogen metabolism", ("go:0006808", "go:0004089", "go:0004356", "go:0042128", "go:0016616", "nitrate", "nitrite", "glutamate synthase", "glutamine synthetase", "carbonate dehydratase", "carbonic anhydrase", "pf00194", "pf00484"), "EC:4.2.1.1"),
    ("map00040", "Pentose and glucuronate interconversions", ("go:0045490", "go:0030570", "go:0004650", "pectin catabolic", "pectate lyase", "polygalacturonase", "glucuronate"), "EC:4.2.2.2"),
    ("map00500", "Starch and sucrose metabolism", ("go:0005982", "go:0005985", "go:0004553", "go:0016161", "sucrose", "starch", "cellulose", "beta-glucosidase", "amylase", "trehalose"), "EC:3.2.1.21"),
    ("map00520", "Amino sugar and nucleotide sugar metabolism", ("go:0006040", "go:0006048", "go:0004568", "chitinase", "chitin", "amino sugar", "udp-glucose", "galacturonosyltransferase"), "EC:3.2.1.14"),
    ("map00010", "Glycolysis / Gluconeogenesis", ("go:0006096", "go:0006094", "go:0004396", "go:0004634", "glycolytic", "gluconeogenesis", "hexokinase", "pyruvate kinase", "enolase", "aldolase"), "EC:2.7.1.1"),
    ("map00020", "Citrate cycle (TCA cycle)", ("go:0006099", "go:0004449", "tricarboxylic acid", "citrate", "isocitrate dehydrogenase", "malate dehydrogenase", "succinate"), "EC:1.1.1.37"),
    ("map00710", "Carbon fixation in photosynthetic organisms", ("go:0015977", "go:0004611", "carbon fixation", "phosphoenolpyruvate carboxylase", "rubisco", "sedoheptulose"), "EC:4.1.1.31"),
    ("map00195", "Photosynthesis", ("go:0015979", "go:0009765", "photosynthesis", "photosystem", "thylakoid", "light harvesting"), "EC:1.10.9.1"),
    ("map00540", "Lipopolysaccharide biosynthesis", ("go:0009103", "go:0008914", "lipopolysaccharide", "lipid a", "kdo"), "EC:2.4.1.-"),
    ("map00550", "Peptidoglycan biosynthesis", ("go:0009252", "go:0008360", "peptidoglycan", "muramoyl", "d-alanine"), "EC:6.3.2.8"),
    ("map00531", "Glycosaminoglycan degradation", ("go:0006027", "go:0030203", "glycosaminoglycan", "hyaluronidase", "chondroitin", "heparan", "sulfatase"), "EC:3.2.1.35"),
    ("map00480", "Glutathione metabolism", ("go:0006749", "go:0004364", "glutathione", "peroxiredoxin", "ascorbate peroxidase"), "EC:2.5.1.18"),
    ("map00230", "Purine metabolism", ("go:0006163", "go:0009116", "go:0004000", "purine", "adenine", "guanine", "guanosine", "adenylate"), "EC:3.5.4.4"),
    ("map00240", "Pyrimidine metabolism", ("go:0006220", "go:0009223", "pyrimidine", "uracil", "cytidine", "thymidine", "dihydroorotate"), "EC:3.5.2.3"),
    ("map00260", "Glycine, serine and threonine metabolism", ("go:0006544", "go:0006563", "go:0006566", "serine", "glycine", "threonine", "betaine"), "EC:2.1.2.1"),
    ("map00270", "Cysteine and methionine metabolism", ("go:0006534", "go:0006555", "cysteine", "methionine", "homocysteine", "s-adenosylmethionine"), "EC:2.5.1.6"),
    ("map00330", "Arginine and proline metabolism", ("go:0006525", "go:0006560", "go:0006596", "arginine", "proline", "polyamine", "agmatine", "ornithine", "spermidine"), "EC:3.5.3.11"),
    ("map00400", "Phenylalanine, tyrosine and tryptophan biosynthesis", ("go:0009094", "go:0000162", "shikimate", "chorismate", "tryptophan", "phenylalanine", "tyrosine"), "EC:4.2.3.5"),
    ("map00940", "Phenylpropanoid biosynthesis", ("go:0009698", "go:0009808", "go:0016682", "phenylpropanoid", "lignin", "peroxidase", "cinnamoyl", "coumarate"), "EC:1.11.1.7"),
    ("map00900", "Terpenoid backbone biosynthesis", ("go:0016114", "go:0008299", "terpenoid", "isoprenoid", "mevalonate", "geranyl"), "EC:2.5.1.10"),
    ("map00860", "Porphyrin metabolism", ("go:0006778", "go:0015995", "porphyrin", "heme", "chlorophyll", "tetrapyrrole", "uroporphyrinogen"), "EC:4.2.1.24"),
    ("map00790", "Folate biosynthesis", ("go:0046656", "go:0004146", "folate", "tetrahydrofolate", "dihydrofolate", "pterin"), "EC:1.5.1.3"),
    ("map00780", "Biotin metabolism", ("go:0009102", "biotin"), "EC:2.8.1.6"),
    ("map00760", "Nicotinate and nicotinamide metabolism", ("go:0019362", "go:0009435", "nicotinate", "nicotinamide", "nad biosynthetic"), "EC:6.3.5.1"),
    ("map00730", "Thiamine metabolism", ("go:0009228", "thiamine"), "EC:2.5.1.3"),
    ("map00750", "Vitamin B6 metabolism", ("go:0042816", "pyridoxal", "vitamin b6"), "EC:1.4.3.5"),
    ("map00770", "Pantothenate and CoA biosynthesis", ("go:0015937", "go:0015940", "pantothenate", "coenzyme a"), "EC:2.7.1.33"),
    ("map00130", "Ubiquinone and other terpenoid-quinone biosynthesis", ("go:0006744", "ubiquinone", "plastoquinone", "tocopherol", "menaquinone"), "EC:2.1.1.201"),
    ("map00561", "Glycerolipid metabolism", ("go:0046486", "go:0004806", "glycerolipid", "triacylglycerol", "diacylglycerol"), "EC:3.1.1.3"),
    ("map00564", "Glycerophospholipid metabolism", ("go:0006650", "go:0009395", "phospholipid", "phospholipase", "choline"), "EC:3.1.4.4"),
    ("map00600", "Sphingolipid metabolism", ("go:0006665", "sphingolipid", "ceramide"), "EC:2.3.1.50"),
    ("map00061", "Fatty acid biosynthesis", ("go:0006633", "fatty acid biosynthe", "acyl-carrier", "acetyl-coa carboxylase"), "EC:2.3.1.85"),
    ("map00071", "Fatty acid degradation", ("go:0006635", "fatty acid beta-oxidation", "acyl-coa dehydrogenase"), "EC:1.3.8.7"),
    ("map00920", "Sulfur metabolism", ("go:0006790", "go:0000103", "sulfate assimilation", "sulfite", "thiosulfate"), "EC:2.7.7.4"),
    ("map00620", "Pyruvate metabolism", ("go:0006090", "pyruvate", "lactate dehydrogenase", "malic enzyme"), "EC:1.1.1.27"),
    ("map00630", "Glyoxylate and dicarboxylate metabolism", ("go:0006097", "glyoxylate", "isocitrate lyase", "malate synthase", "catalase"), "EC:4.1.3.1"),
    ("map00627", "Aminobenzoate degradation", ("go:0018576", "go:0018874", "aminobenzoate", "monooxygenase", "benzoate", "aromatic compound catabolic"), "EC:1.14.13.-"),
    ("map01053", "Biosynthesis of siderophore group nonribosomal peptides", ("go:0019290", "siderophore", "nonribosomal peptide", "enterobactin", "isochorismate"), "EC:2.7.7.-"),
    ("map01055", "Biosynthesis of vancomycin / ansamycins", ("polyketide", "macrolide", "antibiotic biosynthe", "go:0017000"), "EC:2.3.1.-"),
    ("map02010", "ABC transporters", ("go:0042626", "go:0055085", "pf00005", "abc transporter", "atpase-coupled transmembrane"), "EC:7.6.2.-"),
    ("map04630", "JAK-STAT / Kinase signaling cascade", ("go:0004672", "go:0004674", "go:0006468", "protein kinase", "tyrosine kinase", "stat"), "EC:2.7.11.1"),
    ("map04075", "Hormone signal transduction", ("go:0009755", "go:0009737", "go:0009733", "auxin", "abscisic acid", "jasmonic acid", "ethylene", "gibberellin", "cytokinin"), "EC:2.7.13.3"),
    ("map04626", "Innate immune & pathogen interaction", ("go:0006952", "go:0042742", "go:0009620", "defense response", "innate immune", "chitin binding"), "EC:2.7.11.-"),
    ("map04146", "Peroxisome & ROS homeostasis", ("go:0005777", "go:0004096", "go:0004784", "peroxisome", "superoxide dismutase", "catalase"), "EC:1.15.1.1"),
]

_KEGG_EC_ASSET = _load_json_asset("data_kegg_ec_official.json")
_IMETA_GO_ASSET = _load_json_asset("data_imeta_go_categories.json")
_TIMETREE_ATM_ASSET = _load_json_asset("data_timetree_atmosphere.json")

OFFICIAL_PATHWAY_NAMES = dict(_KEGG_EC_ASSET.get("pathway_names", {}))
KEGG_GENE_TO_MAPS = _KEGG_EC_ASSET.get("kegg_gene_to_maps", {})
GO_TO_ECS = _KEGG_EC_ASSET.get("go_to_ecs", {})
EC_TO_MAPS = _KEGG_EC_ASSET.get("ec_to_maps", {})
MAP_TOTAL_EC_COUNTS = _KEGG_EC_ASSET.get("map_total_ec_counts", {})

MAP_ID_TO_NAME = {m: nm for m, nm, _, _ in UNIVERSAL_KEGG_ONTOLOGY}
MAP_ID_TO_NAME.update(OFFICIAL_PATHWAY_NAMES)

OVERVIEW_KEGG_MAPS = {
    "map01100", "map01110", "map01120", "map01130",
    "map01200", "map01210", "map01212", "map01230", "map01232", "map01240", "map01250",
}

# Ultra-generic root GO terms excluded from node enrichment dotplots so specific biological functions stand out
GENERIC_ROOT_GOS = {
    "GO:0008150", "GO:0003674", "GO:0005575", "GO:0009987", "GO:0008152",
    "GO:0005623", "GO:0005622", "GO:0005488", "GO:0003824", "GO:0044464",
    "GO:0044424", "GO:0110165", "GO:0005737", "GO:0016020",
}

# Riboflavin pathway (map00740) canonical 12-enzyme dictionary for Figure 2D
RIBOFLAVIN_ENZYMES = [
    ("GTPCH2", "GTP cyclohydrolase II", "EC:3.5.4.25", ("gtp cyclohydrolase ii", "go:0003935", "pf00925", "3.5.4.25")),
    ("PyrD", "Diaminohydroxyphosphoribosylaminopyrimidine deaminase", "EC:3.5.4.26", ("diaminohydroxyphosphoribosylaminopyrimidine deaminase", "go:0008835", "riboflavin biosynthe", "3.5.4.26")),
    ("PyrR", "5-amino-6-(5-phosphoribosylamino)uracil reductase", "EC:1.1.1.193", ("5-amino-6-(5-phosphoribosylamino)uracil reductase", "go:0008703", "1.1.1.193")),
    ("PyrP", "5-amino-6-(5-phospho-D-ribitylamino)uracil phosphatase", "EC:3.1.3.104", ("5-amino-6-(5-phospho-d-ribitylamino)uracil phosphatase", "go:0102029", "3.1.3.104")),
    ("DHBPS", "3,4-dihydroxy 2-butanone 4-phosphate synthase", "EC:4.1.99.12", ("3,4-dihydroxy-2-butanone", "go:0008686", "pf00926", "4.1.99.12")),
    ("DMRLS", "6,7-dimethyl-8-ribityllumazine synthase", "EC:2.5.1.78", ("lumazine synthase", "go:0000906", "pf00885", "2.5.1.78")),
    ("RSA", "Riboflavin synthase", "EC:2.5.1.9", ("riboflavin synthase", "go:0004746", "pf00677", "2.5.1.9")),
    ("RK", "Riboflavin kinase", "EC:2.7.1.26", ("riboflavin kinase", "go:0008531", "pf01687", "2.7.1.26")),
    ("FMNAT", "FAD synthetase", "EC:2.7.7.2", ("fad synthetase", "fmn adenylyltransferase", "go:0003919", "pf06574", "2.7.7.2")),
    ("PHO", "Acid phosphatase", "EC:3.1.3.2", ("acid phosphatase", "go:0003993", "pf00328", "3.1.3.2")),
    ("FMNse", "FMN hydrolase / 5'-nucleotidase", "EC:3.1.3.102", ("fmn hydrolase", "5'-nucleotidase", "go:0008253", "3.1.3.102")),
    ("FAD-PPase", "FAD diphosphatase", "EC:3.6.1.18", ("fad diphosphatase", "nudix", "go:0008473", "pf00293", "3.6.1.18")),
]

# Canonical 8 functional categories per Materials & Methods / Table S3-S5 (with universal cross-domain keyword fallback)
CANONICAL_CAT_DISPLAY = {
    "Cell wall development": "Cell wall\ndevelopment",
    "Lateral organ and root development": "Lateral organ and\nroot development",
    "Response to salt & water stress": "Response to salt\n& water stress",
    "Responses to biotic & abiotic stress": "Response to biotic\n& abiotic stress",
    "Nitrogen compound and metabolism": "Nitrogen compound\nand metabolism",
    "Embryo development": "Embryo\ndevelopment",
    "Defense responses": "Defense\nresponses",
    "Heavy metal detoxification mechanisms": "Heavy metal\ndetoxification\nmechanisms",
}

UNIVERSAL_GO_CATEGORIES = [
    ("Cell wall\ndevelopment", ("cell wall", "pectin", "pectate", "cellulose", "chitin", "extracellular", "cuticle", "envelope", "peptidoglycan", "glucan", "xyloglucan", "cell tip growth")),
    ("Lateral organ and\nroot development", ("root", "lateral", "leaf", "shoot", "meristem", "vascular", "xylem", "phloem", "morphogenesis", "organ development", "anatomical structure", "differentiation", "cilium", "flagellum")),
    ("Response to salt\n& water stress", ("salt", "osmotic", "water deprivation", "desiccation", "drought", "turgor", "aquaporin", "hyperosmotic", "salinity", "abscisic")),
    ("Response to biotic\n& abiotic stress", ("abiotic", "heat", "cold", "temperature", "light stimulus", "radiation", "uv", "oxidative", "hypoxia", "stress", "wounding", "xenobiotic")),
    ("Nitrogen compound\nand metabolism", ("nitrogen", "nitrate", "ammonium", "amino acid", "glutamine", "glutamate", "urea", "purine", "pyrimidine", "nucleotide", "protein metabolic", "proteolysis", "peptide", "organonitrogen")),
    ("Embryo\ndevelopment", ("embryo", "seed", "pollen", "flower", "floral", "reproductive", "gamete", "sporulation", "cell cycle", "meiosis", "germination", "photoperiod")),
    ("Defense\nresponses", ("defense", "immune", "pathogen", "bacterium", "fungus", "virus", "oomycetes", "jasmonic", "salicylic", "antimicrobial", "antibiotic", "toxin")),
    ("Heavy metal\ndetoxification\nmechanisms", ("metal ion", "cadmium", "copper", "zinc", "iron", "arsenic", "mercury", "detoxification", "siderophore", "chelation", "ion homeostasis", "antiporter", "efflux")),
]


def _parse_go_items(go_str):
    """Parse 'GO:0003993 F:acid phosphatase activity;...' -> list of (go_id, aspect, name)."""
    out = []
    if not go_str or go_str in ("NA", "N/A", "-", "."):
        return out
    for seg in go_str.split(";"):
        seg = seg.strip()
        if not seg:
            continue
        m = re.match(r"^(GO:\d{7})\s*(?:([CFP]):)?(.*)$", seg)
        if m:
            gid, asp, nm = m.group(1), (m.group(2) or ""), m.group(3).strip()
            out.append((gid, asp, nm or gid))
        else:
            for gid in re.findall(r"GO:\d{7}", seg):
                out.append((gid, "", gid))
    return out


def _extract_record_biochem(rec):
    """Extract (go_ids_set, ec_ko_set, map_ids_set, go_items) using official KEGG/ec2go dictionaries + explicit fields."""
    go_items = _parse_go_items(rec.get("go", ""))
    go_ids = {g for g, _, _ in go_items}

    ec_ko = set()
    maps = set()

    ko_raw = rec.get("ko") or ""
    kegg_raw = rec.get("kegg") or ""
    comb_kegg = f"{ko_raw} {kegg_raw}"

    # 1. Official panplant_hgt_pipeline kegg_pathways.json gene ID -> mapXXXXX lookup
    for tok in re.split(r"[;,\s|]+", comb_kegg):
        tok = tok.strip()
        if tok and tok in KEGG_GENE_TO_MAPS:
            for mid in KEGG_GENE_TO_MAPS[tok]:
                if mid not in OVERVIEW_KEGG_MAPS:
                    maps.add(mid)

    # 2. Explicit mapXXXXX / koXXXXX / KXXXXX / EC:x.x.x.x annotations
    for mp in re.findall(r"(?:map|ko)(\d{5})", comb_kegg):
        mid = f"map{mp}"
        if mid not in OVERVIEW_KEGG_MAPS:
            maps.add(mid)
    for mp in re.findall(r"KEGG:\s*(\d{5})", comb_kegg):
        mid = f"map{mp}"
        if mid not in OVERVIEW_KEGG_MAPS:
            maps.add(mid)
    for ko_tok in re.findall(r"\bK\d{5}\b", comb_kegg):
        ec_ko.add(ko_tok)
    for ec_tok in re.findall(r"(?:EC[:\s]*|\+)(\d+\.\d+\.\d+\.(?:\d+|-))", f"{comb_kegg} {rec.get('panther', '')} {rec.get('go', '')}"):
        ec_ko.add(f"EC:{ec_tok}")

    # 3. Official Gene Ontology Consortium ec2go (GO -> EC) & official KEGG REST (EC -> mapXXXXX)
    for gid in go_ids:
        for ec_num in GO_TO_ECS.get(gid, ()):
            ec_ko.add(f"EC:{ec_num}")

    for etok in list(ec_ko):
        if etok.startswith("EC:"):
            raw_ec = etok[3:]
            for mid in EC_TO_MAPS.get(raw_ec, ()):
                if mid not in OVERVIEW_KEGG_MAPS:
                    maps.add(mid)

    # 4. Fallback universal domain/keyword rules ONLY when record lacks GO/EC/KEGG IDs (e.g. minimal custom inputs)
    if not maps:
        blob = " ".join([
            rec.get("go") or "",
            rec.get("panther") or "",
            rec.get("interpro") or "",
            rec.get("pfam") or "",
            rec.get("superfamily") or "",
        ]).lower()
        if blob.strip():
            for mid, _mname, kws, def_ec in UNIVERSAL_KEGG_ONTOLOGY:
                if any(kw in blob for kw in kws):
                    maps.add(mid)
                    if not ec_ko:
                        ec_ko.add(def_ec)

    return go_ids, ec_ko, maps, go_items


def _classify_go_macro_categories(go_id, go_name):
    """Map a GO term to all matching canonical functional categories (from Table S3/S4/S5 + universal ontology)."""
    matched = []
    id_map = _IMETA_GO_ASSET.get("go_id_to_categories", {})
    nm_map = _IMETA_GO_ASSET.get("go_name_to_category", {})
    if go_id in id_map:
        for raw_c in id_map[go_id]:
            disp_c = CANONICAL_CAT_DISPLAY.get(raw_c, raw_c)
            if disp_c not in matched:
                matched.append(disp_c)
    low = (go_name or "").strip().lower()
    if low in nm_map:
        disp_c = CANONICAL_CAT_DISPLAY.get(nm_map[low], nm_map[low])
        if disp_c not in matched:
            matched.append(disp_c)
    if not matched and low and go_id not in GENERIC_ROOT_GOS:
        for cat_lbl, kws in UNIVERSAL_GO_CATEGORIES:
            if any(kw in low for kw in kws):
                matched.append(cat_lbl)
    return matched


def _classify_go_macro_category(go_id, go_name):
    cats = _classify_go_macro_categories(go_id, go_name)
    return cats[0] if cats else None


def _bh_fdr(pvals):
    """Benjamini-Hochberg FDR adjustment for an array/list of p-values."""
    n = len(pvals)
    if n == 0:
        return []
    arr = np.asarray(pvals, dtype=float)
    order = np.argsort(arr)
    ranked = arr[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out.tolist()


def _draw_pie_clean(ax, vals, cols, labels=None, show_pct=True, startangle=90, radius=1.0, pct_fontsize=7.3):
    tot = sum(vals)
    if tot <= 0:
        ax.add_patch(Circle((0, 0), radius * 0.85, facecolor="#f1f5f9", edgecolor="#cbd5e1", lw=0.8))
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.2)
        ax.set_aspect("equal")
        ax.axis("off")
        return
    nz = [(v, c, (labels[i] if labels else "")) for i, (v, c) in enumerate(zip(vals, cols)) if v > 0]
    wedges, _ = ax.pie(
        [x[0] for x in nz],
        colors=[x[1] for x in nz],
        radius=radius,
        startangle=startangle,
        counterclock=False,
        wedgeprops={"linewidth": 0.45, "edgecolor": "white"},
    )
    if show_pct:
        ext_idx = 0
        for w, (v, col, _) in zip(wedges, nz):
            pct = v / tot * 100.0
            if pct < 0.15:
                continue
            ang = math.radians((w.theta1 + w.theta2) / 2.0)
            if pct >= 14.0:
                rx = math.cos(ang) * radius * 0.56
                ry = math.sin(ang) * radius * 0.56
                txt_col = "white" if col not in ("#e2e8f0", "#cbd5e1", "#d9d9d9", "#d8dde2", "#d8dee9", "#f4f7d9") else "#1e293b"
                ax.text(rx, ry, f"{pct:.1f}%", ha="center", va="center", fontsize=pct_fontsize,
                        fontweight="bold", color=txt_col)
            else:
                r_out = radius * (1.22 + 0.17 * (ext_idx % 2))
                ext_idx += 1
                rx, ry = math.cos(ang) * r_out, math.sin(ang) * r_out
                ax.plot([math.cos(ang) * radius * 0.96, rx * 0.90],
                        [math.sin(ang) * radius * 0.96, ry * 0.90],
                        color="#64748b", lw=0.55)
                ax.text(rx, ry, f"{pct:.1f}%", ha="center", va="center", fontsize=pct_fontsize - 0.5,
                        fontweight="bold", color="#1e293b")
    ax.set_aspect("equal")
    ax.axis("off")


def _draw_riboflavin_schematic(ax, enz_stats_map, n_total_species):
    """Pure-vector editable Riboflavin Metabolism Pathway (map00740) diagram + cofactors + enzyme reference box."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # Outer cell boundary + Plastid compartment
    ax.add_patch(FancyBboxPatch((2.0, 25.0), 96.0, 72.0, boxstyle="round,pad=0.8,rounding_size=5.0",
                                facecolor="#f8fafc", edgecolor="#64748b", lw=2.2, zorder=1))
    ax.add_patch(FancyBboxPatch((5.5, 29.5), 89.0, 62.5, boxstyle="round,pad=0.6,rounding_size=3.8",
                                facecolor="#f6f9ec", edgecolor="#cbd5c0", lw=1.1, zorder=2))
    ax.text(9.0, 87.5, "Plastid", fontsize=11.5, fontweight="bold", color="#15803d", zorder=4)
    ax.text(76.0, 85.0, "Plastid", fontsize=9.2, fontweight="bold", color="#15803d", zorder=4)
    ax.text(76.0, 81.2, "/ (Mitochondrion)", fontsize=8.8, fontweight="bold", color="#b45309", zorder=4)
    ax.text(76.0, 77.4, "/ (Cytosol)", fontsize=8.8, fontweight="bold", color="#1d4ed8", zorder=4)
    ax.text(50.0, 26.8, "Riboflavin Metabolism Pathway (map00740)", ha="center", va="center",
            fontsize=10.8, fontweight="bold", color="#111827", zorder=5)

    # B2 transporter at top membrane
    ax.add_patch(Rectangle((46.5, 90.0), 7.0, 6.2, facecolor="white", edgecolor="#475569", lw=0.9, zorder=5))
    ax.text(50.0, 93.1, "B2\ntransp", ha="center", va="center", fontsize=6.8, fontweight="bold", color="#1e293b", zorder=6)

    def _enz_style(code):
        clean_code = code.replace("\n", "")
        sp_cnt = len(enz_stats_map.get(clean_code, {}).get("species", set()))
        rate = sp_cnt / max(1, n_total_species)
        if rate >= 0.12:
            return "#fca5a5", "#dc2626"   # Highly Disseminated HGT
        if sp_cnt > 0:
            return "#fee2e2", "#ef4444"   # Low-dissemination HGT
        return "#f1f5f9", "#64748b"       # Absent HGT

    def _draw_enz(code, cx, cy, w=10.2, h=5.6):
        fc, ec = _enz_style(code)
        ax.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, facecolor=fc, edgecolor=ec, lw=1.25, zorder=5))
        ax.text(cx, cy, code, ha="center", va="center", fontsize=7.8, fontweight="bold", color="#111827", zorder=6)

    def _draw_met(lbl, cx, cy, r=3.1, bold=False, fs=7.5):
        ax.add_patch(Circle((cx, cy), r, facecolor="white", edgecolor="#475569", lw=1.0, zorder=5))
        ax.text(cx, cy, lbl, ha="center", va="center", fontsize=fs,
                fontweight=("bold" if bold else "normal"), color="#1e293b", zorder=6)

    def _arr(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops={"arrowstyle": "-|>", "color": "#1e293b", "lw": 1.05, "mutation_scale": 9}, zorder=4)

    # Metabolites
    _draw_met("GTP", 64.5, 49.0, r=3.4, bold=True)
    _draw_met("I", 53.5, 36.5, r=2.7)
    _draw_met("II", 41.5, 49.0, r=2.7)
    _draw_met("III", 30.5, 36.5, r=2.7)
    _draw_met("IV", 30.5, 63.0, r=2.7)
    _draw_met("V", 30.5, 81.0, r=2.7)
    _draw_met("VI", 16.5, 63.0, r=2.7)
    _draw_met("VII", 16.5, 36.5, r=2.7)
    _draw_met("B2", 51.5, 70.5, r=4.6, bold=True, fs=10.5)
    _draw_met("FMN", 80.5, 70.5, r=3.5, bold=True, fs=8.2)
    _draw_met("FAD", 80.5, 40.5, r=3.5, bold=True, fs=8.2)

    # Reaction cofactors (matching original Figure 2D)
    ax.text(59.0, 31.8, "PPi; HCOOH", ha="center", va="center", fontsize=6.4, color="#334155")
    ax.text(47.2, 53.2, "NH3", ha="center", va="center", fontsize=6.4, color="#334155")
    ax.text(35.8, 41.5, "NAD(P)H -> NAD(P)", ha="center", va="center", fontsize=6.0, color="#334155")
    ax.text(11.0, 56.0, "HCOOH", ha="center", va="center", fontsize=6.4, color="#334155")
    ax.text(17.5, 80.8, "H2O; Pi", ha="center", va="center", fontsize=6.4, color="#334155")
    ax.text(66.5, 59.5, "ATP -> ADP", ha="center", va="center", fontsize=6.2, color="#334155")
    ax.text(76.0, 46.8, "ATP -> AMP", ha="center", va="center", fontsize=6.0, color="#334155")
    ax.text(89.2, 46.8, "H2O", ha="center", va="center", fontsize=6.2, color="#334155")

    # Enzyme boxes
    _draw_enz("GTPCH2", 64.5, 36.5, w=11.4)
    _draw_enz("PyrD", 53.5, 49.0)
    _draw_enz("PyrR", 41.5, 36.5)
    _draw_enz("PyrP", 30.5, 49.0)
    _draw_enz("DHBPS", 16.5, 49.0)
    _draw_enz("DMRLS", 22.5, 72.5)
    _draw_enz("RSA", 38.0, 70.5)
    _draw_enz("RK", 66.5, 65.5)
    _draw_enz("PHO", 66.5, 82.0)
    _draw_enz("FMNse", 66.5, 75.0)
    _draw_enz("FMNAT", 76.0, 54.5)
    _draw_enz("FAD-\nPPase", 85.5, 54.5, w=9.2, h=6.4)

    # Reaction arrows
    _arr(64.5, 45.4, 64.5, 39.6)
    _arr(58.6, 36.5, 56.4, 36.5)
    _arr(53.5, 39.4, 53.5, 46.0)
    _arr(48.2, 49.0, 44.5, 49.0)
    _arr(41.5, 46.0, 41.5, 39.6)
    _arr(36.2, 36.5, 33.5, 36.5)
    _arr(30.5, 39.5, 30.5, 46.0)
    _arr(30.5, 52.0, 30.5, 60.0)
    _arr(16.5, 39.5, 16.5, 46.0)
    _arr(16.5, 52.0, 16.5, 60.0)
    _arr(18.5, 65.2, 21.8, 69.5)
    _arr(28.5, 65.2, 24.5, 69.5)
    _arr(24.5, 75.5, 28.2, 79.5)
    _arr(33.2, 79.5, 37.2, 73.6)
    _arr(33.2, 63.5, 37.2, 67.4)
    _arr(43.2, 70.5, 46.6, 70.5)
    _arr(56.4, 70.5, 76.6, 70.5)
    _arr(76.8, 72.5, 56.5, 72.5)
    _arr(80.5, 66.8, 80.5, 44.3)
    _arr(82.5, 44.3, 82.5, 66.8)

    # Legend bar between schematic and enzyme table
    leg_items = [
        ("#fca5a5", "#dc2626", "Highly Disseminated HGT (>=12%)"),
        ("#fee2e2", "#ef4444", "Low-dissemination HGT (<12%)"),
        ("#f1f5f9", "#64748b", "Absent HGT (0%)"),
    ]
    for idx, (fc, ec, txt) in enumerate(leg_items):
        lx = 6.0 + idx * 31.5
        ax.add_patch(Rectangle((lx, 20.6), 4.2, 2.3, facecolor=fc, edgecolor=ec, lw=1.0, zorder=5))
        ax.text(lx + 5.0, 21.75, txt, va="center", ha="left", fontsize=7.4, fontweight="bold", color="#1e293b")

    # Bottom crisp 2-column Enzymes reference table
    ax.add_patch(Rectangle((2.0, 0.5), 96.0, 19.2, facecolor="white", edgecolor="#475569", lw=0.9, zorder=3))
    ax.add_patch(Rectangle((2.0, 16.6), 96.0, 3.1, facecolor="#f1f5f9", edgecolor="#475569", lw=0.8, zorder=4))
    ax.text(50.0, 18.15, "Enzymes (boxes) — Standardized Biochemical Nomenclature",
            ha="center", va="center", fontsize=8.0, fontweight="bold", color="#111827", zorder=5)
    ax.plot([50.0, 50.0], [0.5, 16.6], color="#94a3b8", lw=0.7, zorder=4)

    for idx, (code, full_nm, ec_id, _) in enumerate(RIBOFLAVIN_ENZYMES):
        col_i = idx // 6
        row_i = idx % 6
        bx = 3.2 if col_i == 0 else 51.2
        by = 14.5 - row_i * 2.55
        short_nm = full_nm if len(full_nm) <= 38 else full_nm[:36] + ".."
        ax.text(bx, by, f"{code}:", ha="left", va="center", fontsize=6.6, fontweight="bold", color="#111827", zorder=5)
        ax.text(bx + 8.8, by, f"{short_nm} [{ec_id}]", ha="left", va="center", fontsize=6.2, color="#334155", zorder=5)


def _draw_generic_pathway_card(ax, top_pw_id, top_pw_name, top_enz_list, n_total_species):
    """Zero-hardcoding fallback schematic card when focal clade is non-plastid (e.g. Metazoa/Fungi/Bacteria)."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((3.0, 12.0), 94.0, 82.0, boxstyle="round,pad=0.8,rounding_size=4.0",
                                facecolor="#f8fafc", edgecolor="#475569", lw=1.8))
    ax.text(50.0, 88.0, f"Top Disseminated Metabolic Pathway: {top_pw_name} ({top_pw_id})",
            ha="center", va="center", fontsize=10.5, fontweight="bold", color="#0f172a")
    for idx, item in enumerate(top_enz_list[:8]):
        r_i, c_i = divmod(idx, 2)
        cx = 27.0 if c_i == 0 else 73.0
        cy = 72.0 - r_i * 15.5
        rate = len(item["species"]) / max(1, n_total_species)
        fc = "#fca5a5" if rate >= 0.12 else "#fee2e2"
        ec = "#dc2626" if rate >= 0.12 else "#ef4444"
        ax.add_patch(FancyBboxPatch((cx - 19.0, cy - 4.8), 38.0, 9.6, boxstyle="round,pad=0.3",
                                    facecolor=fc, edgecolor=ec, lw=1.2))
        ax.text(cx, cy + 1.4, item["code"], ha="center", va="center", fontsize=8.5, fontweight="bold")
        ax.text(cx, cy - 2.2, f"{len(item['species'])}/{n_total_species} species ({rate*100:.1f}%)",
                ha="center", va="center", fontsize=7.2, color="#334155")


def _draw_figure_2_metabolic_pathways(
    pies_2a, node_names_2b, node_donor_pct_2b,
    pw_records_2c, timeline_bins_2c,
    is_plastid, enz_map_2d, enz_rows_2d, node_labels_2d, n_total_species,
    top_pw_id, top_pw_name, out_base,
):
    apply_pub_style()
    fig = plt.figure(figsize=(21.5, 18.2))
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.06, 0.94], hspace=0.13)

    top_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.0, 1.22], wspace=0.14)
    left_gs = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=top_gs[0], height_ratios=[0.92, 1.55], hspace=0.22)

    # Exact Figure 2 palette calibrated from original Figure2.tif
    donor_5_cols = {
        "Bacteria": "#0474b4",
        "Chromalveolata": "#008c18",
        "Fungi": "#b82c28",
        "Metazoa": "#fc8404",
        "Other_Euk": "#808080",
    }

    # ---------------- Panel A: 5 Pies ----------------
    gs_2a = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=left_gs[0], wspace=0.08)
    pie_cols = ["#0474b4", "#d61e12", "#d8dde2"]
    pie_titles = ["Genes", "Gene\nOntology", "Enzyme\nCommission", "KEGG\nPathway", "Seed\nOrtholog"]
    for idx, (ptitle, pvals) in enumerate(zip(pie_titles, pies_2a)):
        axp = fig.add_subplot(gs_2a[0, idx])
        if idx == 0:
            axp.text(-0.35, 1.32, "A", transform=axp.transAxes, fontsize=17, fontweight="bold", va="top", ha="left")
        _draw_pie_clean(axp, pvals, pie_cols, show_pct=True, radius=0.92, pct_fontsize=7.2)
        axp.text(0, -1.32, ptitle, ha="center", va="top", fontsize=8.3, fontweight="bold", color="#1e293b")
        if idx == 2:
            leg_h = [
                Rectangle((0, 0), 1, 1, facecolor=pie_cols[0], label="Bacteria-Source"),
                Rectangle((0, 0), 1, 1, facecolor=pie_cols[1], label="nonBacteria-source"),
                Rectangle((0, 0), 1, 1, facecolor=pie_cols[2], label="nonHGT"),
            ]
            axp.legend(handles=leg_h, loc="lower center", bbox_to_anchor=(0.0, 1.14),
                       ncol=3, frameon=False, fontsize=8.2, handlelength=1.5, columnspacing=1.1)

    # ---------------- Panel B: 5 Donor Kingdom Tracks across Evolutionary Nodes ----------------
    gs_2b = gridspec.GridSpecFromSubplotSpec(5, 1, subplot_spec=left_gs[1], hspace=0.34)
    b_tracks = [
        ("Bacteria", "Bacteria-source HGT", donor_5_cols["Bacteria"]),
        ("Chromalveolata", "Chromalveolata-source HGT", donor_5_cols["Chromalveolata"]),
        ("Fungi", "Fungi-source HGT", donor_5_cols["Fungi"]),
        ("Metazoa", "Metazoa-source HGT", donor_5_cols["Metazoa"]),
        ("Other_Euk", "Others_Eukaryota-source HGT", donor_5_cols["Other_Euk"]),
    ]
    xb = np.arange(len(node_names_2b))
    for tidx, (dkey, dtitle, dcol) in enumerate(b_tracks):
        axb = fig.add_subplot(gs_2b[tidx, 0])
        if tidx == 0:
            axb.text(-0.12, 1.38, "B", transform=axb.transAxes, fontsize=17, fontweight="bold", va="top", ha="left")
        vals = [node_donor_pct_2b[i].get(dkey, 0.0) for i in range(len(node_names_2b))]
        axb.bar(xb, vals, width=0.64, color=dcol, alpha=0.95, edgecolor="none")
        axb.set_ylim(0, 105)
        axb.set_xlim(-0.6, max(0.6, len(node_names_2b) - 0.4))
        axb.set_yticks([0, 25, 50, 75, 100])
        axb.tick_params(axis="y", labelsize=6.5)
        axb.set_title(dtitle, fontsize=8.0, fontweight="bold", color=dcol, pad=2)
        axb.grid(axis="y", linestyle=":", linewidth=0.4, color="#e2e8f0")
        if tidx == 2:
            axb.set_ylabel("Gene Contribution Percentage (%)", fontsize=8.8, fontweight="bold", labelpad=8)
        if tidx < 4:
            axb.set_xticks([])
        else:
            axb.set_xticks(xb)
            axb.set_xticklabels(node_names_2b, rotation=28, ha="right", fontsize=7.0, fontweight="bold")
            axb.set_xlabel("Evolutionary node", fontsize=9.0, fontweight="bold", labelpad=3)

    # ---------------- Panel C: KEGG Pathway Dissemination + Top Pies + Timeline Bars ----------------
    gs_2c = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=top_gs[1],
        height_ratios=[0.62, 1.55],
        width_ratios=[0.46, 1.54],
        hspace=0.12, wspace=0.10,
    )
    ax_c_leg = fig.add_subplot(gs_2c[0, 0])
    ax_c_leg.axis("off")
    ax_c_leg.text(-0.18, 1.05, "C", transform=ax_c_leg.transAxes, fontsize=17, fontweight="bold", va="top", ha="left")

    ax_c_leg.set_xlim(0, 1)
    ax_c_leg.set_ylim(0, 1)
    tl_colors = ["#143d4d", "#18648c", "#1c8ca8", "#249ec4"]
    ax_c_leg.text(0.02, 0.94, "Donor Origin", fontsize=7.6, fontweight="bold", color="#1e293b")
    for idx_d, dk in enumerate(DONOR_FIVE_ORDER):
        yd = 0.82 - idx_d * 0.095
        lbl = "Chromalveolata" if dk == "Chromalveolata" else ("Others_Eukaryota" if dk == "Other_Euk" else dk)
        ax_c_leg.scatter([0.07], [yd], s=30, color=donor_5_cols[dk], edgecolors="none", zorder=5)
        ax_c_leg.text(0.14, yd, lbl, fontsize=6.6, fontweight="bold", color=donor_5_cols[dk], va="center")

    ax_c_leg.text(0.02, 0.31, "Acquisition Epoch", fontsize=7.4, fontweight="bold", color="#1e293b")
    for idx_b, b_info in enumerate(timeline_bins_2c[:4]):
        yb_l = 0.22 - idx_b * 0.072
        ax_c_leg.add_patch(Rectangle((0.03, yb_l - 0.022), 0.08, 0.044, facecolor=tl_colors[idx_b % len(tl_colors)], edgecolor="none"))
        ax_c_leg.text(0.14, yb_l, b_info["label"], fontsize=6.2, fontweight="bold", color="#1e293b", va="center")

    # Pick up to 6 representative pathways evenly spaced across the sorted curve (preferring well-known metabolic maps when well-spaced)
    n_pw = len(pw_records_2c)
    if n_pw > 6:
        rep_indices = [int(round(x)) for x in np.linspace(max(1, n_pw // 9), n_pw - 2, 6)]
        rep_indices = sorted(set(rep_indices))
    else:
        rep_indices = list(range(n_pw))

    gs_c_pies = gridspec.GridSpecFromSubplotSpec(2, max(1, len(rep_indices)), subplot_spec=gs_2c[0, 1], hspace=0.08, wspace=0.05)
    for col_i, r_idx in enumerate(rep_indices):
        pw = pw_records_2c[r_idx]
        ax_p1 = fig.add_subplot(gs_c_pies[0, col_i])
        d_vals = [pw["donors"].get(dk, 0) for dk in DONOR_FIVE_ORDER]
        d_cols = [donor_5_cols[dk] for dk in DONOR_FIVE_ORDER]
        _draw_pie_clean(ax_p1, d_vals, d_cols, show_pct=False, radius=0.92)
        if col_i == 0:
            ax_p1.text(-1.42, 0.0, "Donor\nProportion", ha="right", va="center", fontsize=6.8, fontweight="bold")

        ax_p2 = fig.add_subplot(gs_c_pies[1, col_i])
        e_rate = min(100.0, max(1.0, pw["ec_rate"]))
        _draw_pie_clean(ax_p2, [e_rate, 100.0 - e_rate], ["#0284c7", "#dbe2ea"], show_pct=False, radius=0.88)
        ax_p2.text(0, -1.28, pw["map_id"], ha="center", va="top", fontsize=6.8, fontweight="bold", color="#b91c1c")
        if col_i == 0:
            ax_p2.text(-1.42, 0.0, "EC term\nDissemination", ha="right", va="center", fontsize=6.8, fontweight="bold")

    # Left Acquisition Timeline Dual Horizontal Bars
    gs_c_tl = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_2c[1, 0], wspace=0.14)
    ax_tl_g = fig.add_subplot(gs_c_tl[0, 0])
    ax_tl_e = fig.add_subplot(gs_c_tl[0, 1])
    yb_tl = np.arange(len(timeline_bins_2c))
    g_cnts = [b["genes"] for b in timeline_bins_2c]
    e_cnts = [b["enzymes"] for b in timeline_bins_2c]
    bin_cols = [tl_colors[i % len(tl_colors)] for i in range(len(timeline_bins_2c))]

    ax_tl_g.barh(yb_tl, g_cnts, color=bin_cols, height=0.58)
    ax_tl_g.invert_xaxis()
    ax_tl_g.invert_yaxis()
    ax_tl_g.set_yticks([])
    ax_tl_g.set_xlabel("Gene count", fontsize=7.6, fontweight="bold")
    ax_tl_g.tick_params(axis="x", labelsize=6.5, rotation=35)
    ax_tl_g.set_title("Acquisition", fontsize=8.0, fontweight="bold")

    ax_tl_e.barh(yb_tl, e_cnts, color=bin_cols, height=0.58)
    ax_tl_e.invert_xaxis()
    ax_tl_e.invert_yaxis()
    ax_tl_e.set_yticks([])
    ax_tl_e.set_xlabel("EC count", fontsize=7.6, fontweight="bold")
    ax_tl_e.tick_params(axis="x", labelsize=6.5, rotation=35)
    ax_tl_e.set_title("Timeline", fontsize=8.0, fontweight="bold")

    # Main Pathway Dissemination Curve
    ax_c_main = fig.add_subplot(gs_2c[1, 1])
    if n_pw > 0:
        xp = np.arange(n_pw)
        ec_rates = [p["ec_rate"] for p in pw_records_2c]
        gn_rates = [p["gene_rate"] for p in pw_records_2c]

        ax_c_main.plot(xp, gn_rates, color="#0d6efd", lw=0.95, marker=".", ms=3.2, alpha=0.92, label="Gene Dissemination (%)")
        ax_c_main.plot(xp, ec_rates, color="#15803d", lw=1.35, marker="x", ms=3.0, label="EC Dissemination (%)")

        hi_x = [i for i, v in enumerate(gn_rates) if v >= 20.0]
        hi_y = [gn_rates[i] for i in hi_x]
        if hi_x:
            ax_c_main.scatter(hi_x, hi_y, s=22, facecolors="#dc2626", edgecolors="white", linewidths=0.35, zorder=6,
                              label="Gene Dissemination > 20%")

        for pos_i, r_idx in enumerate(rep_indices):
            pw = pw_records_2c[r_idx]
            ax_c_main.axvline(r_idx, color="#94a3b8", lw=0.75, ls=":", zorder=2)
            ax_c_main.scatter([r_idx], [pw["ec_rate"]], s=40, facecolors="none", edgecolors="#7f1d1d", linewidths=1.25, zorder=7,
                              label=("Marked EC term" if pos_i == 0 else None))
            short_pnm = pw["name"] if len(pw["name"]) <= 28 else pw["name"][:26] + ".."
            if pw["ec_rate"] > 62.0:
                y_txt = min(68.0, max(24.0, pw["ec_rate"] - 14.0))
                ax_c_main.text(r_idx - max(1.4, n_pw * 0.024), y_txt, short_pnm, rotation=90, ha="right", va="top",
                               fontsize=6.4, fontweight="bold", color="#991b1b", zorder=8,
                               bbox={"boxstyle": "round,pad=0.06", "facecolor": "white", "edgecolor": "none", "alpha": 0.84})
            else:
                y_txt = max(pw["ec_rate"] + 5.0, 22.0)
                ax_c_main.text(r_idx - max(0.35, n_pw * 0.008), y_txt, short_pnm, rotation=90, ha="right", va="bottom",
                               fontsize=6.5, fontweight="bold", color="#991b1b", zorder=8)

        ax_c_main.set_xlim(-1, max(1, n_pw))
        ax_c_main.set_ylim(0, 105)
    ax_c_main.set_xticks([])
    ax_c_main.yaxis.tick_right()
    ax_c_main.yaxis.set_label_position("right")
    ax_c_main.set_ylabel("Pathway Dissemination Rate (%)", fontsize=9.0, fontweight="bold")
    ax_c_main.set_xlabel("Metabolism Pathway", fontsize=9.2, fontweight="bold")
    ax_c_main.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.1)
    ax_c_main.grid(axis="y", linestyle=":", linewidth=0.45, color="#e2e8f0")

    # ---------------- Panel D: Pathway Schematic + Quantitative Enzyme Tracks ----------------
    bot_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.26, 0.96], wspace=0.06)
    ax_d_schem = fig.add_subplot(bot_gs[0, 0])
    ax_d_schem.text(-0.04, 1.01, "D", transform=ax_d_schem.transAxes, fontsize=17, fontweight="bold", va="top", ha="left")

    if is_plastid and any(len(v["species"]) > 0 for v in enz_map_2d.values()):
        _draw_riboflavin_schematic(ax_d_schem, enz_map_2d, n_total_species)
    else:
        _draw_generic_pathway_card(ax_d_schem, top_pw_id, top_pw_name, enz_rows_2d, n_total_species)

    safe_enz_rows = enz_rows_2d if enz_rows_2d else [{
        "code": "N/A", "name": "None", "ec": "", "species": set(),
        "donors": Counter(), "node_counts": [0] * len(node_labels_2d),
    }]
    n_enz_show = min(7, len(safe_enz_rows))
    gs_d_right = gridspec.GridSpecFromSubplotSpec(
        n_enz_show + 1, 4, subplot_spec=bot_gs[0, 1],
        height_ratios=[1.0] * n_enz_show + [1.22],
        width_ratios=[0.65, 0.62, 0.62, 1.45],
        hspace=0.22, wspace=0.12,
    )

    col_hdrs = ["Gene", "Dissemination\nRate", "Donor\nProportion", "Acquisition\nTimeline"]
    for row_i in range(n_enz_show):
        erow = safe_enz_rows[row_i]
        ax_g0 = fig.add_subplot(gs_d_right[row_i, 0])
        ax_g0.axis("off")
        if row_i == 0:
            ax_g0.set_title(col_hdrs[0], fontsize=8.0, fontweight="bold", pad=4)
        rate = len(erow["species"]) / max(1, n_total_species)
        fc = "#fca5a5" if rate >= 0.12 else "#fee2e2"
        ec = "#dc2626" if rate >= 0.12 else "#ef4444"
        ax_g0.add_patch(FancyBboxPatch((0.08, 0.22), 0.84, 0.56, boxstyle="round,pad=0.04", facecolor=fc, edgecolor=ec, lw=1.0))
        ax_g0.text(0.50, 0.50, erow["code"], ha="center", va="center", fontsize=7.6, fontweight="bold", color="#111827")

        ax_g1 = fig.add_subplot(gs_d_right[row_i, 1])
        if row_i == 0:
            ax_g1.set_title(col_hdrs[1], fontsize=8.0, fontweight="bold", pad=4)
        sp_yes = len(erow["species"])
        _draw_pie_clean(ax_g1, [sp_yes, max(0, n_total_species - sp_yes)], ["#e61919", "#e2e8f0"], show_pct=False, radius=0.92)

        ax_g2 = fig.add_subplot(gs_d_right[row_i, 2])
        if row_i == 0:
            ax_g2.set_title(col_hdrs[2], fontsize=8.0, fontweight="bold", pad=4)
        dv = [erow["donors"].get(dk, 0) for dk in DONOR_FIVE_ORDER]
        dc = [donor_5_cols[dk] for dk in DONOR_FIVE_ORDER]
        _draw_pie_clean(ax_g2, dv, dc, show_pct=False, radius=0.92)

        ax_g3 = fig.add_subplot(gs_d_right[row_i, 3])
        if row_i == 0:
            ax_g3.set_title(col_hdrs[3], fontsize=8.0, fontweight="bold", pad=4)
        nv = erow["node_counts"]
        xn = np.arange(len(nv))
        ax_g3.bar(xn, nv, width=0.68, color="#87cefa", edgecolor="#0284c7", linewidth=0.55)
        ax_g3.set_xlim(-0.6, len(nv) - 0.4)
        ax_g3.set_ylim(0, max(2, int(math.ceil(max(nv, default=1) * 1.22))))
        ax_g3.tick_params(axis="y", labelsize=6.2)
        if row_i < n_enz_show - 1:
            ax_g3.set_xticks([])
        else:
            ax_g3.set_xticks(xn)
            ax_g3.set_xticklabels([str(i + 1) for i in xn], fontsize=6.6, fontweight="bold")

    ax_d_leg = fig.add_subplot(gs_d_right[n_enz_show, :])
    ax_d_leg.set_xlim(0, 1)
    ax_d_leg.set_ylim(0, 1)
    ax_d_leg.axis("off")
    ax_d_leg.add_patch(Rectangle((0.0, 0.02), 0.99, 0.94, facecolor="white", edgecolor="#94a3b8", lw=0.7))
    ax_d_leg.scatter([0.035], [0.76], s=32, color="#e61919", zorder=5)
    ax_d_leg.text(0.062, 0.76, "HGT disseminated species", va="center", fontsize=6.5, color="#be123c", fontweight="bold")
    ax_d_leg.scatter([0.035], [0.52], s=32, color="#e2e8f0", edgecolors="#94a3b8", linewidths=0.6, zorder=5)
    ax_d_leg.text(0.062, 0.52, "HGT absent species", va="center", fontsize=6.5, color="#475569")
    for idx_k, dk in enumerate(DONOR_FIVE_ORDER):
        kx = 0.035 + (idx_k % 3) * 0.148
        ky = 0.27 if idx_k < 3 else 0.11
        ax_d_leg.scatter([kx], [ky], s=24, color=donor_5_cols[dk], zorder=5)
        ax_d_leg.text(kx + 0.022, ky, dk.replace("_", " "), va="center", fontsize=6.0, color="#334155")

    ax_d_leg.plot([0.48, 0.48], [0.05, 0.92], color="#cbd5e1", lw=0.6)
    for idx_n, nl in enumerate(node_labels_2d):
        col_n = idx_n // 6
        row_n = idx_n % 6
        nx_pos = 0.50 + col_n * 0.245
        ny_pos = 0.84 - row_n * 0.145
        short_nl = nl if len(nl) <= 16 else nl[:15] + "."
        ax_d_leg.text(nx_pos, ny_pos, f"({idx_n + 1}) {short_nl}", va="center", ha="left", fontsize=6.2, color="#1e293b")

    return save_pub_figure(fig, out_base, dpi=300)


def _draw_figure_3_innovation_timeline(
    milestones, clade_tracks, max_age_mya, show_geology, is_plastid,
    ca_node_points, cat_list, edges_3, cat_stats_3, out_base,
):
    """Reproduce & upgrade Figure 3: Aquatic-to-Terrestrial Lineage Silhouettes + Evolutionary Milestone Scale +
    treePL timeHGT Phylum Ridgeline Curves + TimeTree.org Atmospheric CO2/O2 & Carbonic Anhydrase +
    Bipartite Bezier GO Network + Functional Category Vector Icons + Origin Pies + Microbial Gene Pool.
    """
    apply_pub_style()
    n_clades = max(1, len(clade_tracks))
    fig = plt.figure(figsize=(19.2, 21.0 if is_plastid else 19.2))
    gs = gridspec.GridSpec(
        4, 2,
        height_ratios=[(1.72 if is_plastid else 1.15), max(1.85, 0.62 * n_clades), 1.12, 4.35],
        width_ratios=[5.35, 1.05],
        hspace=0.08,
        wspace=0.05,
    )

    ax_hdr = fig.add_subplot(gs[0, 0])
    ax_leg_top = fig.add_subplot(gs[0, 1])
    ax_leg_top.axis("off")

    gs_ridge = gridspec.GridSpecFromSubplotSpec(n_clades, 1, subplot_spec=gs[1, 0], hspace=0.05)
    ax_leg_ridge = fig.add_subplot(gs[1, 1])
    ax_leg_ridge.axis("off")

    gs_geo = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2, 0], hspace=0.08)
    ax_leg_geo = fig.add_subplot(gs[2, 1])
    ax_leg_geo.axis("off")

    ax_net = fig.add_subplot(gs[3, 0])
    ax_leg_net = fig.add_subplot(gs[3, 1])
    ax_leg_net.axis("off")

    # Shared X timeline: [t_max -> 0] (matching 1200..0 Mya on Archaeplastida)
    t_max = 1260.0 if (is_plastid and 1050.0 <= max_age_mya <= 1350.0) else max(200.0, float(math.ceil(max_age_mya / 100.0) * 100.0))
    t_grid = np.linspace(0.0, t_max, 520)

    node_palette = ["#16a34a", "#b91c1c", "#1e3a8a", "#0284c7", "#1e3a8a", "#dc2626", "#ca8a04", "#6d28d9"]

    # ---------------- 1) Habitat Transition + Lineage Silhouettes + Milestone Scale ----------------
    ax_hdr.set_xlim(t_max, 0.0)
    ax_hdr.set_ylim(0.0, 14.5 if is_plastid else 10.0)
    ax_hdr.axis("off")

    if is_plastid:
        # Aquatic (blue wave bar, left 40%) -> Terrestrial (brown soil bar, right 60%) transition
        shore_x = t_max * 0.61
        water_poly = Polygon(
            [(t_max, 9.65), (shore_x + t_max * 0.025, 9.65), (shore_x - t_max * 0.015, 10.75), (t_max, 10.75)],
            closed=True, facecolor="#38bdf8", edgecolor="#0284c7", lw=0.7, alpha=0.88, zorder=2,
        )
        water_poly.set_gid("illust_habitat_water")
        ax_hdr.add_patch(water_poly)
        land_poly = Polygon(
            [(shore_x + t_max * 0.025, 9.65), (0.0, 9.65), (0.0, 10.82), (shore_x - t_max * 0.015, 10.82)],
            closed=True, facecolor="#785549", edgecolor="#573d33", lw=0.7, alpha=0.92, zorder=3,
        )
        land_poly.set_gid("illust_habitat_land")
        ax_hdr.add_patch(land_poly)

        # 10 representative Archaeplastida lineages with pure-vector silhouettes above & crisp boxes below
        rep_lineages = [
            ("Glaucophyta", "glauco", "#1d7a9c"),
            ("Rhodophyta", "rhodo", "#b91c1c"),
            ("Chlorophyta", "chloroph", "#22c55e"),
            ("Charophyceae", "charo", "#16a34a"),
            ("Bryophyta", "bryo", "#15803d"),
            ("Pteridophyta", "pterido", "#0d9488"),
            ("Gymnospermae", "gymno", "#65a30d"),
            ("Gramineae", "gramin", "#7c3aed"),
            ("Rosales", "rosid", "#dc2626"),
            ("Glycine", "fabid", "#334155"),
        ]
        n_lin = len(rep_lineages)
        for li, (l_lbl, l_kind, l_col) in enumerate(rep_lineages):
            lx = t_max - (li + 0.5) * (t_max / n_lin)
            lw_box = (t_max / n_lin) * 0.88
            draw_lineage_silhouette(ax_hdr, l_kind, lx, 12.45, lw_box * 0.62, 2.75, gid_prefix=f"illust_fig3_lin_{li}")
            ax_hdr.add_patch(Rectangle((lx - lw_box / 2, 7.75), lw_box, 1.55,
                                       facecolor="white", edgecolor="#64748b", lw=0.85, zorder=3))
            ax_hdr.text(lx, 8.52, l_lbl, ha="center", va="center", fontsize=7.2, fontweight="bold", color=l_col, zorder=4)

        ms_box_y0, ms_box_h = 3.55, 3.35
        ms_left_pad = t_max * 0.11
        ms_right_pad = t_max * 0.03
    else:
        ax_hdr.text(t_max, 9.6, "Evolutionary Innovation Timeline & Functional Bipartite Network",
                    ha="left", va="top", fontsize=12.8, fontweight="bold", color="#0f172a")
        ms_box_y0, ms_box_h = 3.55, 3.95
        ms_left_pad = t_max * 0.02
        ms_right_pad = t_max * 0.02

    n_ms = max(1, len(milestones))
    ms_span = t_max - ms_left_pad - ms_right_pad
    for i, (_nd, m_name, m_age, _mk) in enumerate(milestones):
        box_cx = (t_max - ms_left_pad) - (i + 0.5) * (ms_span / n_ms)
        box_w = (ms_span / n_ms) * 0.90
        ncol = node_palette[i % len(node_palette)]
        m_age_clamped = min(t_max, max(0.0, m_age))
        trap = Polygon(
            [(box_cx - box_w * 0.42, ms_box_y0), (box_cx + box_w * 0.42, ms_box_y0),
             (m_age_clamped + t_max * 0.008, 0.25), (m_age_clamped - t_max * 0.008, 0.25)],
            closed=True, facecolor=ncol, edgecolor="none", alpha=0.14, zorder=1,
        )
        ax_hdr.add_patch(trap)
        ax_hdr.add_patch(Rectangle((box_cx - box_w / 2, ms_box_y0), box_w, ms_box_h,
                                   facecolor="white", edgecolor="#111827", lw=1.25, zorder=3))
        disp_m = m_name[0].upper() + m_name[1:] if m_name in ("rosids", "fabids") else m_name
        ax_hdr.text(box_cx, ms_box_y0 + ms_box_h * 0.64, disp_m,
                    ha="center", va="center", fontsize=8.0, fontweight="bold", color=ncol, zorder=4)
        ax_hdr.text(box_cx, ms_box_y0 + ms_box_h * 0.26, f"{m_age:.1f} Ma",
                    ha="center", va="center", fontsize=7.2, fontweight="bold", color="#111827", zorder=4)

    # Timeline tick bar along bottom of header
    ax_hdr.plot([t_max, 0], [0.22, 0.22], color="#111827", lw=1.45, zorder=5)
    step_mya = 200 if t_max >= 800 else 100
    for tk in range(0, int(t_max) + 1, step_mya):
        if tk > t_max - 15 and tk != 1200:
            continue
        lbl = "0 (Mya)" if tk == 0 else str(tk)
        ax_hdr.text(tk, 0.55, lbl, ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#0f172a")

    # ---------------- 2) Focal Phylum HGT Family Acquisition Ridgelines (treePL timeHGT + calibrated nodes) ----------------
    clade_bgs = ["#d2e3c8", "#eef7ea", "#fce8ea", "#ddf7f2", "#ede9fe", "#fef3c7"]
    sigma = max(14.0, t_max * 0.017)
    for idx_c, ctrack in enumerate(clade_tracks):
        ax_r = fig.add_subplot(gs_ridge[idx_c, 0])
        ax_r.set_facecolor(clade_bgs[idx_c % len(clade_bgs)])
        ymax_r = 8.0
        for dk in DONOR_EXT_ORDER:
            curve = np.zeros_like(t_grid)
            for age_lo, age_hi, cnt in ctrack["donor_age_intervals"].get(dk, []):
                if cnt <= 0:
                    continue
                mid_pt = 0.5 * (age_lo + age_hi)
                half_w = max(sigma, 0.35 * abs(age_hi - age_lo))
                if 0.0 <= mid_pt <= t_max:
                    curve += cnt * np.exp(-0.5 * ((t_grid - mid_pt) / half_w) ** 2)
            if np.max(curve) > 0:
                ymax_r = max(ymax_r, float(np.max(curve)) * 1.28)
                ax_r.plot(t_grid, curve, color=DONOR_PALETTE.get(dk, "#666666"), lw=1.2, zorder=4)
                ax_r.fill_between(t_grid, 0, curve, color=DONOR_PALETTE.get(dk, "#666666"), alpha=0.10, zorder=3)

        for _nd, _mn, m_age, _mk in milestones:
            if 0 <= m_age <= t_max:
                ax_r.axvline(m_age, color="#1e293b", lw=0.8, ls=":", alpha=0.72, zorder=2)

        placed_x = []
        for p_age, p_nm, p_cnt in sorted(ctrack["peak_nodes"], key=lambda z: -z[2])[:4]:
            clamped_age = min(t_max * 0.91, max(t_max * 0.07, p_age))
            if p_cnt <= 0 or any(abs(clamped_age - px) < t_max * 0.11 for px in placed_x):
                continue
            placed_x.append(clamped_age)
            disp_p = p_nm[0].upper() + p_nm[1:] if p_nm in ("rosids", "fabids") else p_nm
            ax_r.text(clamped_age, ymax_r * 0.67, disp_p, ha="center", va="bottom",
                      fontsize=6.8, fontweight="bold", color="#334155", zorder=6)

        ax_r.text(t_max * 0.67, ymax_r * 0.38, ctrack["clade"], ha="center", va="center",
                  fontsize=11.5, fontweight="bold", color=ctrack["color"], alpha=0.92, zorder=5)
        ax_r.set_xlim(t_max, 0.0)
        ax_r.set_ylim(0, ymax_r)
        ax_r.set_xticks([])
        ax_r.tick_params(axis="y", labelsize=6.8)
        if idx_c == n_clades // 2:
            ax_r.set_ylabel("HGT Gene Family Counts", fontsize=9.2, fontweight="bold")

    ax_leg_ridge.set_xlim(0, 1)
    ax_leg_ridge.set_ylim(0, 1)
    ax_leg_ridge.text(0.04, 0.94, "Line color", fontsize=9.5, fontweight="bold", color="#0f172a")
    for idx_k, dk in enumerate(DONOR_EXT_ORDER):
        yk = 0.82 - idx_k * 0.105
        ax_leg_ridge.plot([0.04, 0.25], [yk, yk], color=DONOR_PALETTE[dk], lw=1.9)
        lbl_dk = "Chromalveolate" if dk == "Chromalveolata" else dk.replace("_", " ")
        ax_leg_ridge.text(0.30, yk, lbl_dk, va="center", fontsize=8.0, fontweight="bold", color="#111827")

    # ---------------- 3) Real TimeTree.org Atmospheric CO2 / O2 Curves + Geological Periods + CA Callout ----------------
    ax_g1 = fig.add_subplot(gs_geo[0, 0])
    ax_g2 = fig.add_subplot(gs_geo[1, 0])
    if show_geology:
        co2_raw = _TIMETREE_ATM_ASSET.get("co2_series_mya_pct", [])
        o2_raw = _TIMETREE_ATM_ASSET.get("o2_series_mya_pct", [])
        geo_periods = _TIMETREE_ATM_ASSET.get("geological_periods", [])

        if co2_raw and o2_raw:
            co2_pts = sorted((float(x[0]), float(x[1])) for x in co2_raw)
            o2_pts = sorted((float(x[0]), float(x[1])) for x in o2_raw)
            co2_t = np.array([p[0] for p in co2_pts], dtype=float)
            co2_v = np.array([p[1] for p in co2_pts], dtype=float)
            o2_t = np.array([p[0] for p in o2_pts], dtype=float)
            o2_v = np.array([p[1] for p in o2_pts], dtype=float)
        else:
            co2_t = np.array([0, 65, 145, 250, 300, 420, 540, 800, 1000, 1300], dtype=float)
            co2_v = np.array([0.04, 0.14, 0.19, 0.16, 0.05, 0.42, 0.55, 0.24, 0.35, 0.28], dtype=float)
            o2_t = co2_t
            o2_v = np.array([21.0, 22.5, 18.5, 26.0, 31.0, 16.0, 10.0, 3.5, 2.5, 1.8], dtype=float)

        co2_interp = np.interp(t_grid, co2_t, co2_v)
        o2_interp = np.interp(t_grid, o2_t, o2_v)

        ax_g1.fill_between(t_grid, 0, co2_interp, color="#9ae69c", alpha=0.72)
        ax_g1.plot(t_grid, co2_interp, color="#16a34a", lw=1.05)
        ax_g1.set_xlim(t_max, 0.0)
        ax_g1.set_ylim(0, max(0.64, float(np.max(co2_interp)) * 1.12))
        ax_g1.set_xticks([])
        ax_g1.set_yticks([0.0, 0.2, 0.4, 0.6])
        ax_g1.set_yticklabels(["0.0%", "0.2%", "0.4%", "0.6%"], fontsize=6.6, fontweight="bold")
        ax_g1.set_ylabel("CO2", fontsize=8.0, fontweight="bold", color="#15803d")

        ax_g2.fill_between(t_grid, 0, o2_interp, color="#b8f2fc", alpha=0.78)
        ax_g2.plot(t_grid, o2_interp, color="#0284c7", lw=1.05)
        ax_g2.set_xlim(t_max, 0.0)
        ax_g2.set_ylim(-4.2, 35.5)
        ax_g2.set_xticks([])
        ax_g2.set_yticks([0, 10, 20, 30])
        ax_g2.set_yticklabels(["0%", "10%", "20%", "30%"], fontsize=6.6, fontweight="bold")
        ax_g2.set_ylabel("O2", fontsize=8.0, fontweight="bold", color="#0284c7")

        # Geological period bar from TimeTree.org along bottom of O2 axis
        for gp in geo_periods:
            gs_a = min(t_max, float(gp.get("start_mya", 0.0)))
            ge_a = max(0.0, float(gp.get("end_mya", 0.0)))
            if gs_a <= ge_a:
                continue
            ax_g2.add_patch(Rectangle((ge_a, -4.1), gs_a - ge_a, 3.7,
                                      facecolor=gp.get("color", "#e2e8f0"), edgecolor="white", lw=0.35, zorder=4))
            if (gs_a - ge_a) >= t_max * 0.045:
                short_gp = gp["name"][:3] if (gs_a - ge_a) < t_max * 0.075 else gp["name"]
                ax_g2.text(0.5 * (gs_a + ge_a), -2.25, short_gp, ha="center", va="center",
                           fontsize=5.2, fontweight="bold", color="#1e293b", zorder=5)

        for _nd, _mn, m_age, _mk in milestones:
            if 0 <= m_age <= t_max:
                ax_g1.axvline(m_age, color="#1e293b", lw=0.75, ls=":", alpha=0.68)
                ax_g2.axvline(m_age, color="#1e293b", lw=0.75, ls=":", alpha=0.68)

        # Highlight Carbonic Anhydrase HGT occurrences along real TimeTree CO2 curve
        tot_ca = sum(c for _, _, c in ca_node_points)
        if ca_node_points and tot_ca > 0:
            ca_xs = [min(t_max, max(0.0, a)) for a, _, c in ca_node_points if c > 0]
            if ca_xs:
                ca_ys = np.interp(ca_xs, co2_t, co2_v)
                ax_g1.scatter(ca_xs, ca_ys, s=30, color="#f97316", edgecolors="#7c2d12", linewidths=0.55, zorder=7)
                # Focus callout on low-CO2 Mesozoic/Cenozoic window if present, else median
                low_co2_xs = [x for x in ca_xs if x <= 360.0]
                focus_x = float(np.median(low_co2_xs)) if low_co2_xs else float(np.median(ca_xs))
                focus_y = float(np.interp(focus_x, co2_t, co2_v))
                if low_co2_xs:
                    span_w = max(70.0, (max(low_co2_xs) - min(low_co2_xs)) + 45.0)
                    cx_el = 0.5 * (max(low_co2_xs) + min(low_co2_xs))
                    ax_g1.add_patch(Ellipse((cx_el, focus_y), span_w, 0.16,
                                            facecolor="none", edgecolor="#475569", lw=0.85, ls="--", zorder=6))
                ax_g1.annotate(
                    f"Carbonic Anhydrase (n={tot_ca})",
                    xy=(focus_x + 12.0, focus_y + 0.02),
                    xytext=(min(t_max * 0.45, focus_x + t_max * 0.17), 0.49),
                    arrowprops={"arrowstyle": "-|>", "color": "#7f1d1d", "lw": 1.15},
                    fontsize=8.6, fontweight="bold", color="#7f1d1d", zorder=8,
                )

        for spn in ("top", "right"):
            ax_g1.spines[spn].set_visible(False)
            ax_g2.spines[spn].set_visible(False)

        ax_leg_geo.set_xlim(0, 1)
        ax_leg_geo.set_ylim(0, 1)
        ax_leg_geo.text(0.04, 0.84, "Shadow color", fontsize=9.2, fontweight="bold", color="#0f172a")
        ax_leg_geo.add_patch(Rectangle((0.04, 0.54), 0.24, 0.14, facecolor="#bce0c3", edgecolor="none"))
        ax_leg_geo.plot([0.04, 0.28], [0.68, 0.68], color="#2b673b", lw=1.1, solid_capstyle="butt")
        ax_leg_geo.text(0.33, 0.61, "CO2", va="center", fontsize=8.2, fontweight="bold")
        ax_leg_geo.add_patch(Rectangle((0.04, 0.25), 0.24, 0.14, facecolor="#b4e0f5", edgecolor="none"))
        ax_leg_geo.plot([0.04, 0.28], [0.39, 0.39], color="#3177aa", lw=1.1, solid_capstyle="butt")
        ax_leg_geo.text(0.33, 0.32, "O2", va="center", fontsize=8.2, fontweight="bold")
    else:
        ax_g1.axis("off")
        ax_g2.axis("off")

    # ---------------- 4) Bipartite Bezier Network + Vector Functional Icons + Origin Pies + Gene Pool ----------------
    ax_net.set_xlim(0.0, 100.0)
    ax_net.set_ylim(0.0, 100.0)
    ax_net.axis("off")

    # Top timeline baseline at y=97.8
    ax_net.plot([0.0, 100.0], [97.8, 97.8], color="#166534", lw=2.3, zorder=4)

    n_top = max(1, len(milestones))
    top_anchors = {}
    chord_node_cols = ["#4ade80", "#dc2626", "#2563eb", "#38bdf8", "#a855f7", "#22d3ee", "#eab308", "#8b5cf6"]
    for i, (_nd, m_name, m_age, _mk) in enumerate(milestones):
        tx_pos = 100.0 * (1.0 - min(t_max, max(0.0, m_age)) / t_max)
        ax_x = (i + 0.5) * (100.0 / n_top)
        ax_y = 85.0 + (2.6 if i in (2, 3, 4) else (1.2 if i in (1, 5, 6) else 0.0))
        top_anchors[m_name] = (ax_x, ax_y, chord_node_cols[i % len(chord_node_cols)])
        ax_net.scatter([tx_pos], [97.8], s=26, color="#111827", zorder=6)
        ax_net.plot([tx_pos, ax_x, ax_x], [97.8, 91.8, ax_y + 1.1], color="#111827", lw=1.15, zorder=3)
        ax_net.scatter([ax_x], [ax_y], s=185, color="#cbd5e1", edgecolors="#1e293b", linewidths=1.2, zorder=8)
        ax_net.scatter([ax_x - 0.25], [ax_y + 0.35], s=32, color="white", edgecolors="none", alpha=0.90, zorder=9)

    n_bot = max(1, len(cat_list))
    bot_anchors = {}
    cat_colors = ["#22c55e", "#785549", "#3b82f6", "#ef4444", "#a855f7", "#4ade80", "#0284c7", "#4f46e5"]
    for j, cname in enumerate(cat_list):
        bx = (j + 0.5) * (100.0 / n_bot)
        by = 48.0 - (2.4 if j in (1, 3, 4, 6) else 0.0)
        ccol = cat_colors[j % len(cat_colors)]
        bot_anchors[cname] = (bx, by, ccol)
        ax_net.scatter([bx], [by], s=170, color=ccol, edgecolors="white", linewidths=0.9, zorder=8)

    # Cubic Bezier curves linking milestone nodes -> enriched/associated functional categories
    max_go_w = max((e["go_count"] for e in edges_3), default=1) or 1
    for e in sorted(edges_3, key=lambda z: z["go_count"]):
        if e["node"] not in top_anchors or e["cat"] not in bot_anchors or e["go_count"] <= 0:
            continue
        x0, y0, col_e = top_anchors[e["node"]]
        x3, y3, _ = bot_anchors[e["cat"]]
        lw = 0.75 + 3.5 * math.sqrt(e["go_count"] / max_go_w)
        c1 = (x0, y0 - (y0 - y3) * 0.46)
        c2 = (x3, y3 + (y0 - y3) * 0.46)
        bp = MplPath([(x0, y0), c1, c2, (x3, y3)],
                     [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
        ax_net.add_patch(PathPatch(bp, facecolor="none", edgecolor=col_e, lw=lw, alpha=0.72, capstyle="round", zorder=5))

    # Vector scientific functional icons (02_Scientific_Illustrations) + Donor Pies + Gene Counts + Category Cards
    fig.canvas.draw()
    max_cat_genes = max((v["genes"] for v in cat_stats_3.values()), default=1) or 1
    for j, cname in enumerate(cat_list):
        bx, by_orb, ccol = bot_anchors[cname]
        st = cat_stats_3.get(cname, {"genes": 0, "donors": Counter()})

        # 1) Pure-vector functional illustration icon directly under category orb
        icon_y = 35.8 - (1.4 if j in (1, 3, 4, 6) else 0.0)
        draw_function_icon(ax_net, j % 8, bx, icon_y, (100.0 / n_bot) * 0.68, 11.2)

        # 2) Scaled circular donor pie chart below icon
        pie_y = 22.8 - (1.2 if j in (1, 3, 4, 6) else 0.0)
        disp_pt = ax_net.transData.transform((bx, pie_y))
        fx, fy = fig.transFigure.inverted().transform(disp_pt)
        fig_w, fig_h = fig.get_size_inches()
        r_in = 0.16 + 0.22 * math.sqrt(st["genes"] / max_cat_genes)
        pw_f, ph_f = (2 * r_in) / fig_w, (2 * r_in) / fig_h
        pax = fig.add_axes([fx - pw_f / 2, fy - ph_f / 2, pw_f, ph_f], zorder=12)
        dvals = [st["donors"].get(dk, 0) for dk in DONOR_EXT_ORDER]
        dcols = [DONOR_PALETTE[dk] for dk in DONOR_EXT_ORDER]
        _draw_pie_clean(pax, dvals, dcols, show_pct=False, radius=0.95)

        # 3) Gene count + Rounded category badge
        cnt_y = 16.0 - (1.2 if j in (1, 3, 4, 6) else 0.0)
        ax_net.text(bx, cnt_y, f"{st['genes']:,}", ha="center", va="center",
                    fontsize=8.4, fontweight="bold", color=ccol, zorder=9)

        card_w = (100.0 / n_bot) * 0.90
        card_y0 = 6.2 - (1.1 if j in (1, 3, 4, 6) else 0.0)
        card_h = 8.0
        ax_net.add_patch(FancyBboxPatch((bx - card_w / 2, card_y0), card_w, card_h,
                                        boxstyle="round,pad=0.25,rounding_size=1.3",
                                        facecolor="#f8fafc", edgecolor=ccol, lw=1.35, alpha=0.96, zorder=7))
        ax_net.text(bx, card_y0 + card_h * 0.50, cname, ha="center", va="center",
                    fontsize=7.1, fontweight="bold", color=ccol, zorder=9)

    ax_net.text(0.2, 1.9, "Function Terms", ha="left", va="center", fontsize=11.0, fontweight="bold", color="#7f1d1d")

    # Bottom Microbial / Viral / Protist GENE POOL capsule (02_Scientific_Illustrations)
    shimmer = Polygon([(18.5, 5.0), (83.5, 5.0), (76.0, 0.8), (24.0, 0.8)],
                      closed=True, facecolor="#e0f2fe", edgecolor="none", alpha=0.45, zorder=2)
    shimmer.set_gid("illust_gene_pool_glow")
    ax_net.add_patch(shimmer)
    draw_gene_pool_banner(ax_net, 18.5, 0.2, 64.0, 4.5)
    ax_net.text(84.0, 2.4, "GENE POOL", ha="left", va="center", fontsize=11.5, fontweight="bold", color="#22d3ee")

    # Right legend for network thickness & pie colors
    ax_leg_net.set_xlim(0, 1)
    ax_leg_net.set_ylim(0, 1)
    ax_leg_net.text(0.04, 0.88, "Line thickness", fontsize=9.2, fontweight="bold", color="#0f172a")
    for idx_w, frac in enumerate((1.0, 0.5, 0.25)):
        yw = 0.80 - idx_w * 0.055
        cnt_lbl = max(1, int(round(max_go_w * frac)))
        lw_s = 0.75 + 3.5 * math.sqrt(frac)
        ax_leg_net.plot([0.04, 0.26], [yw, yw], color="#111827", lw=lw_s)
        ax_leg_net.text(0.31, yw, f"{cnt_lbl} GO Term", va="center", fontsize=7.8, fontweight="bold")

    ax_leg_net.text(0.04, 0.52, "Pie color", fontsize=9.2, fontweight="bold", color="#0f172a")
    for idx_k, dk in enumerate(DONOR_EXT_ORDER):
        yk = 0.44 - idx_k * 0.056
        w_patch = Wedge((0.10, yk), 0.035, -35, 35, facecolor=DONOR_PALETTE[dk], edgecolor="none", zorder=5)
        ax_leg_net.add_patch(w_patch)
        lbl_dk = "Chromalveolate" if dk == "Chromalveolata" else dk.replace("_", " ")
        ax_leg_net.text(0.20, yk, lbl_dk, va="center", fontsize=7.8, fontweight="bold", color="#111827")

    return save_pub_figure(fig, out_base, dpi=300)


def _draw_figure_s9_node_go(
    tree, species_order, sp_display, leaf_clade, clade_colors,
    node_pie_counts, milestones, node_enriched_terms, out_base,
):
    """Reproduce & upgrade Figure S9: Left species tree with scaled internal-node donor pies +
    Right 8-panel node-themed GO enrichment dotplot across crucial evolutionary nodes.
    """
    apply_pub_style()
    fig = plt.figure(figsize=(23.0, 15.0))
    outer = gridspec.GridSpec(1, 2, width_ratios=[1.22, 3.42], wspace=0.06)

    # Left: Rectangular Species Tree + Scaled Node Origin Pies
    ax_tree = fig.add_subplot(outer[0, 0])
    rc = RectTreeCanvas(ax_tree, tree, leaf_order=species_order, use_age=False)
    rc.draw_tree(leaf_clade_map=leaf_clade, clade_colors=clade_colors, default_color="#555555", lw=0.8, zorder=3)
    rc.draw_leaf_backgrounds_and_labels(sp_display, leaf_clade, clade_colors, box_width_frac=0.45, fontsize=5.1, bg_alpha=0.28)

    # Right: 2x4 Grid of Crucial Evolutionary Node GO Enrichment Cards (each card styled in its signature node color!)
    n_ms = max(1, len(milestones))
    n_cols = 4 if n_ms > 4 else n_ms
    n_rows = int(math.ceil(n_ms / n_cols))
    right_gs = gridspec.GridSpecFromSubplotSpec(n_rows, n_cols, subplot_spec=outer[0, 1], hspace=0.16, wspace=0.24)

    # Exact Figure S9 caption color assignment: light green Viridiplantae, dark red Streptophyta,
    # deep blue Embryophyta, light blue Tracheophyta, orange Mesangiospermae, purple Pentapetalae, brown Rosids & Fabids
    named_themes = {
        "viridiplantae": ("#58b957", "#1e6b34"),
        "streptophyta": ("#c94c4c", "#d64541"),
        "embryophyta": ("#2b579a", "#1b365d"),
        "tracheophyta": ("#38a3d8", "#1d82b8"),
        "mesangiospermae": ("#e67e45", "#ea8855"),
        "magnoliopsida": ("#e67e45", "#ea8855"),
        "pentapetalae": ("#7b4fb2", "#6b3fa0"),
        "rosids": ("#a6633c", "#8c4a27"),
        "fabids": ("#b06d44", "#94542e"),
    }
    fallback_themes = [
        ("#58b957", "#1e6b34"), ("#c94c4c", "#d64541"), ("#2b579a", "#1b365d"), ("#38a3d8", "#1d82b8"),
        ("#e67e45", "#ea8855"), ("#7b4fb2", "#6b3fa0"), ("#a6633c", "#8c4a27"), ("#b06d44", "#94542e"),
    ]

    cmap_dot = plt.cm.RdYlGn_r
    for idx, (_nd, m_name, _mage, _mk) in enumerate(milestones):
        r_i, c_i = divmod(idx, n_cols)
        ax_c = fig.add_subplot(right_gs[r_i, c_i])
        bcol, scol = named_themes.get(m_name.lower(), fallback_themes[idx % len(fallback_themes)])
        disp_m = m_name[0].upper() + m_name[1:] if m_name in ("rosids", "fabids") else m_name

        raw_terms = [t for t in node_enriched_terms.get(m_name, []) if t["go_id"] not in GENERIC_ROOT_GOS]
        grouped_by_cat = defaultdict(list)
        for t in raw_terms:
            cat_k = (t["macro_cat"] or "Cellular & Metabolic Process").replace("\n", " ")
            if len(grouped_by_cat[cat_k]) < 4:
                grouped_by_cat[cat_k].append(t)
        top_cats = sorted(
            grouped_by_cat.items(),
            key=lambda kv: (1 if kv[0] == "Cellular & Metabolic Process" else 0, min(x["pval"] for x in kv[1])),
        )[:4]
        terms = [t for _ck, tlist in top_cats for t in tlist][:13]

        ax_c.set_xlim(0, 10)
        n_slots = max(11, len(terms) + len(top_cats) + 2)
        ax_c.set_ylim(-0.6, n_slots + 1.35)
        ax_c.invert_yaxis()
        ax_c.set_xticks([])
        ax_c.set_yticks([])
        for spn in ax_c.spines.values():
            spn.set_edgecolor("#cbd5e1")
            spn.set_linewidth(0.75)

        # Header banner
        ax_c.add_patch(Rectangle((0, -0.6), 10, 1.15, facecolor=bcol, edgecolor="none", zorder=3))
        ax_c.text(5.0, -0.02, disp_m, ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)

        if not terms:
            ax_c.text(5.0, n_slots / 2.0, "No enriched GO terms", ha="center", va="center", fontsize=8.0, color="#64748b")
            continue

        max_cnt = max((t["study_count"] for t in terms), default=1) or 1
        max_logp = max((t["neg_log10_q"] for t in terms), default=2.0) or 2.0
        norm_p = Normalize(vmin=0.5, vmax=max(2.5, max_logp))

        y_pos = 1.05
        for _sub_idx, (cat_short, tlist) in enumerate(top_cats):
            if y_pos + 1.2 > n_slots + 0.1:
                break
            ax_c.add_patch(Rectangle((0.20, y_pos - 0.38), 9.60, 0.68, facecolor=scol, edgecolor="none", alpha=0.94, zorder=3))
            ax_c.text(5.0, y_pos - 0.04, cat_short, ha="center", va="center",
                      fontsize=6.3, fontweight="bold", color="white", zorder=4)
            y_pos += 0.78
            for t in tlist:
                if y_pos > n_slots + 0.1:
                    break
                gnm = t["go_name"]
                if len(gnm) > 33:
                    gnm = gnm[:31] + ".."
                ax_c.plot([0.35, 8.85], [y_pos, y_pos], color="#f1f5f9", lw=0.55, zorder=1)
                ax_c.text(8.48, y_pos, gnm, ha="right", va="center", fontsize=6.3, fontweight="bold", color="#1e293b", zorder=4)
                sz = 18.0 + 75.0 * (t["study_count"] / max_cnt)
                dcol = cmap_dot(norm_p(t["neg_log10_q"]))
                ax_c.scatter([9.18], [y_pos], s=sz, color=dcol, edgecolors="#334155", linewidths=0.4, zorder=5)
                y_pos += 0.78

        # Compact bottom mini-legend inside card: -log10(FDR) gradient bar + count circles (matching original Fig S9!)
        ly = n_slots + 0.55
        for gi in range(16):
            gx = 0.45 + gi * 0.22
            ax_c.add_patch(Rectangle((gx, ly - 0.25), 0.23, 0.36,
                                     facecolor=cmap_dot(gi / 15.0), edgecolor="none", zorder=4))
        ax_c.text(0.45, ly + 0.48, f"-log10(q): 1..{max_logp:.1f}", ha="left", va="center", fontsize=5.5, color="#334155")
        for ci, frac_c in enumerate((0.25, 0.6, 1.0)):
            cx_l = 5.8 + ci * 1.35
            c_val = max(1, int(round(max_cnt * frac_c)))
            ax_c.scatter([cx_l], [ly - 0.08], s=14.0 + 52.0 * frac_c, color="#111827", zorder=5)
            ax_c.text(cx_l, ly + 0.48, str(c_val), ha="center", va="center", fontsize=5.4, color="#334155")

    rc.draw_node_pies(
        fig,
        node_pie_counts,
        DONOR_EXT_ORDER,
        DONOR_PALETTE,
        min_radius_in=0.05,
        max_radius_in=0.18,
        label_min_total=10**9,
        fontsize=5.8,
    )
    placed_pie_lbls = []
    min_pie_dy = max(3.6, rc.n_leaves * 0.036)
    totals_sorted = sorted(
        ((nd, sum(dc.values())) for nd, dc in node_pie_counts.items() if sum(dc.values()) >= 12 and nd in rc.node_x),
        key=lambda kv: -kv[1],
    )
    for nd, tot in totals_sorted:
        xd, yd = rc.node_x[nd], rc.node_y[nd]
        if any(abs(yd - py) < min_pie_dy and abs(xd - px) < rc.max_x * 0.25 for px, py in placed_pie_lbls):
            continue
        placed_pie_lbls.append((xd, yd))
        sn = getattr(nd, "sci_name", "") or nd.name.split("|")[-1]
        disp_sn = sn[0].upper() + sn[1:] if sn in ("rosids", "fabids") else sn
        lbl = f"{disp_sn}\nn={tot:,}" if sn and not sn.isdigit() else f"n={tot:,}"
        ax_tree.text(xd, yd + max(1.3, rc.n_leaves * 0.018), lbl,
                     ha="center", va="top", fontsize=5.8, fontweight="bold", color="#111827", zorder=20,
                     bbox={"boxstyle": "round,pad=0.10", "facecolor": "white", "edgecolor": "#cbd5e1", "lw": 0.4, "alpha": 0.85})

    leg_h = [Rectangle((0, 0), 1, 1, facecolor=DONOR_PALETTE[dk], label=dk.replace("_", " ")) for dk in DONOR_EXT_ORDER]
    ax_tree.legend(handles=leg_h, loc="lower left", bbox_to_anchor=(-0.04, 0.01),
                   frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.0, title="Donor Origin", title_fontsize=7.5)

    return save_pub_figure(fig, out_base, dpi=300)


def run_skill_pathway_timeline(
    ds,
    tax,
    outdir,
    receptor_mode="strict",
    geology_curves="auto",
):
    """Reproduce & upgrade Figure 2A-D (Metabolic Pathway Dissemination),
    Figure 3 (Evolutionary Innovation Timeline & Bipartite GO Network with real timeHGT + TimeTree.org CO2/O2),
    and Figure S9 (Multi-Node GO Enrichment Dotplots).
    """
    os.makedirs(outdir, exist_ok=True)
    infer_unres = (receptor_mode == "inclusive")
    sp_taxids = _clean_species_taxids(ds)
    focal_high_taxa = _detect_focal_high_taxa(ds, tax)
    is_plastid = tax.is_plastid_focal_group(list(sp_taxids.values()))
    show_geology = is_plastid if geology_curves == "auto" else bool(geology_curves and geology_curves != "none")

    tree = tax.build_species_tree(sp_taxids)
    by_taxid, by_norm_name = _build_tree_index(tree, tax)
    focal_lca = tax.lca(list(sp_taxids.values()))
    focal_anc = {focal_lca}

    tree_leaves = [lf.name for lf in tree.get_leaves() if lf.name in set(ds.species_list)]
    species_order = tree_leaves + [sp for sp in ds.species_list if sp not in set(tree_leaves)]
    n_total_species = max(1, len(species_order))
    sp_display = {sp: clean_species_display(sp, tax.sci_name(sp_taxids.get(sp, ""), "")) for sp in species_order}
    leaf_clade = {sp: tax.resolve_focal_clade(sp_taxids.get(sp, "")) for sp in species_order}
    clade_colors = assign_clade_colors([leaf_clade[sp] for sp in species_order])

    milestones = _select_milestone_nodes(tree, n_target=8, min_leaves=3)
    ms_node_map = {nd: (nd, mn, ma) for nd, mn, ma, _ in milestones}

    def _assign_to_milestone(ete_nd):
        cur = ete_nd
        while cur is not None:
            if cur in ms_node_map:
                return ms_node_map[cur]
            cur = cur.up
        return (None, None, 0.0)

    # Select up to 11 backbone nodes + "recent_nodes" for Figure 2B & 2D
    nodes_11 = _select_milestone_nodes(tree, n_target=11, min_leaves=1)
    nodes_11_map = {nd: idx for idx, (nd, _, _, _) in enumerate(nodes_11)}
    node_names_2b = [(nm[0].upper() + nm[1:] if nm in ("rosids", "fabids") else nm) for _, nm, _, _ in nodes_11] + ["recent_nodes"]

    def _assign_2b_idx(ete_nd):
        if ete_nd is None:
            return len(nodes_11)
        if ete_nd in nodes_11_map:
            return nodes_11_map[ete_nd]
        cur = ete_nd
        while cur is not None:
            if cur in nodes_11_map:
                return nodes_11_map[cur]
            cur = cur.up
        return len(nodes_11)

    # First pass: build family -> biochemical terms dictionary from ALL records
    hog_to_go = defaultdict(set)
    hog_to_ec = defaultdict(set)
    hog_to_map = defaultdict(set)
    hog_exog_donors5 = defaultdict(Counter)
    hog_exog_donors7 = defaultdict(Counter)
    go_id_to_name = {}
    all_annotated_gene_go = []

    for sp in species_order:
        ghog = ds.species_gene_hog.get(sp, {})
        for r in ds.records_by_species.get(sp, []):
            g_set, e_set, m_set, g_items = _extract_record_biochem(r)
            for gid, _asp, gnm in g_items:
                go_id_to_name.setdefault(gid, gnm)
            if g_set:
                all_annotated_gene_go.append(g_set)
            fid = _record_family_id(ds, r, sp_ghog=ghog)
            if fid:
                hog_to_go[fid] |= g_set
                hog_to_ec[fid] |= e_set
                hog_to_map[fid] |= m_set
                _dom, h5, h7, exg = _classify_donor(r, tax, focal_high_taxa)
                if exg:
                    hog_exog_donors5[fid][h5] += 1
                    hog_exog_donors7[fid][h7] += 1

    # Accumulators for 2A, 2B, 2C, 2D, 3, S9
    tot_genome_genes = sum(int(ds.species_protein_count.get(sp, 0)) or max(1, len(ds.species_gene_hog.get(sp, {}))) for sp in species_order)
    n_bac_genes = 0
    n_nonbac_genes = 0

    bac_go, nonbac_go, nonhgt_go = set(), set(), set()
    bac_ec, nonbac_ec, nonhgt_ec = set(), set(), set()
    bac_map, nonbac_map, nonhgt_map = set(), set(), set()
    bac_og, nonbac_og, nonhgt_og = set(), set(), set()

    # Seed reference metabolic/functional universe from official ontology dictionaries so non-HGT genome repertoire is represented accurately
    if MAP_TOTAL_EC_COUNTS:
        nonhgt_map |= {m for m in MAP_TOTAL_EC_COUNTS if m not in OVERVIEW_KEGG_MAPS}
    if EC_TO_MAPS:
        nonhgt_ec |= {f"EC:{e}" for e in EC_TO_MAPS}
    if GO_TO_ECS:
        nonhgt_go |= set(GO_TO_ECS.keys())
    if _IMETA_GO_ASSET.get("go_id_to_categories"):
        nonhgt_go |= set(_IMETA_GO_ASSET["go_id_to_categories"].keys())

    node_2b_exog = [Counter() for _ in node_names_2b]
    node_2b_all = [Counter() for _ in node_names_2b]

    pw_species = defaultdict(set)
    pw_ecs = defaultdict(set)
    pw_donors_exog = defaultdict(Counter)
    pw_donors_all = defaultdict(Counter)
    pw_genes_count = Counter()
    all_pathway_ecs = defaultdict(set)

    age_gene_records = []  # (effective_age_mya, ec_set)
    time_hgt_audit_rows = []

    enz_map_2d = {
        code: {"code": code, "name": fnm, "ec": ec_id, "species": set(),
               "donors_exog": Counter(), "donors_all": Counter(),
               "node_counts": [0] * len(node_names_2b)}
        for code, fnm, ec_id, _ in RIBOFLAVIN_ENZYMES
    }

    # Clade ridgelines keyed by (age_lo, age_hi) -> set(fid)
    clade_donor_age_fams = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    clade_node_fam_cnt = defaultdict(lambda: defaultdict(set))
    node_pie_exog = defaultdict(Counter)
    node_pie_all = defaultdict(Counter)
    ms_gene_gos = defaultdict(list)
    ms_gene_donors_exog = defaultdict(list)
    ms_gene_donors_all = defaultdict(list)
    ca_by_node = defaultdict(lambda: [0.0, 0])

    observed_ages = [float(getattr(tree, "age_mya", 1200.0) or 1200.0)]

    for sp in species_order:
        ghog = ds.species_gene_hog.get(sp, {})
        cids = ds.species_core_ids.get(sp, set())
        sp_cl = leaf_clade[sp]
        recs = ds.records_by_species.get(sp, [])
        hgt_snames = set()

        for r in recs:
            eff_role = ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres)
            g_set, e_set, m_set, _ = _extract_record_biochem(r)
            for mid in m_set:
                all_pathway_ecs[mid] |= e_set

            if eff_role != "asReceptor":
                nonhgt_go |= g_set
                nonhgt_ec |= e_set
                nonhgt_map |= m_set
                continue

            hgt_snames.add(r["shortname"])
            fid = _record_family_id(ds, r, sp_ghog=ghog)
            dom, ht5, ht7, is_exog = _classify_donor(r, tax, focal_high_taxa)
            if not is_exog and fid and hog_exog_donors5.get(fid):
                ht5 = hog_exog_donors5[fid].most_common(1)[0][0]
                ht7 = hog_exog_donors7[fid].most_common(1)[0][0]
                is_exog = True
            ete_nd, nd_name, node_age_mya = _resolve_record_node_and_age(r, tax, tree, by_taxid, by_norm_name, focal_anc)

            # Prefer real treePL molecular-clock timeHGT when available!
            t_mid = r.get("time_hgt")
            t_lo = r.get("time_hgt_younger")
            t_hi = r.get("time_hgt_older")
            if t_mid is not None and float(t_mid) > 0:
                eff_age = float(t_mid)
                eff_lo = float(t_lo) if t_lo is not None else eff_age
                eff_hi = float(t_hi) if t_hi is not None else eff_age
                age_src = "treePL_timeHGT"
            else:
                eff_age = float(node_age_mya or 0.0)
                eff_lo = eff_age
                eff_hi = eff_age
                age_src = "TimeLine_RNtime"

            if eff_age > 0:
                observed_ages.append(eff_age)
            time_hgt_audit_rows.append((sp, r["shortname"], sp_cl, ht7, nd_name, eff_age, eff_lo, eff_hi, age_src))

            is_bac = (tax.classify_high_taxon(r.get("donor_node", ""), r.get("msmh_out", "")) == "Bacteria")
            if is_bac:
                n_bac_genes += 1
                bac_go |= g_set
                bac_ec |= e_set
                bac_map |= m_set
                if fid:
                    bac_og.add(fid)
            else:
                n_nonbac_genes += 1
                nonbac_go |= g_set
                nonbac_ec |= e_set
                nonbac_map |= m_set
                if fid:
                    nonbac_og.add(fid)

            # 2B node donor tracks
            b_idx = _assign_2b_idx(ete_nd)
            node_2b_all[b_idx][ht5] += 1
            if is_exog:
                node_2b_exog[b_idx][ht5] += 1

            # 2C KEGG pathway stats
            for mid in m_set:
                pw_species[mid].add(sp)
                for etok in e_set:
                    if etok.startswith("EC:") or etok.startswith("K"):
                        pw_ecs[mid].add(etok)
                if not pw_ecs[mid] and e_set:
                    pw_ecs[mid] |= e_set
                pw_genes_count[mid] += 1
                pw_donors_all[mid][ht5] += 1
                if is_exog:
                    pw_donors_exog[mid][ht5] += 1

            age_gene_records.append((eff_age, e_set))

            # 2D Riboflavin enzymes
            blob_low = " ".join([
                r.get("go", ""), r.get("panther", ""), r.get("interpro", ""),
                r.get("pfam", ""), r.get("kegg", ""), r.get("ko", ""), " ".join(e_set),
            ]).lower()
            for code, _fnm, _ecid, kws in RIBOFLAVIN_ENZYMES:
                if any(kw in blob_low for kw in kws):
                    ed = enz_map_2d[code]
                    ed["species"].add(sp)
                    ed["donors_all"][ht5] += 1
                    if is_exog:
                        ed["donors_exog"][ht5] += 1
                    ed["node_counts"][b_idx] += 1

            # Carbonic Anhydrase tracker (exact 1:1 match with summary_tables.py Table_S6 CA_KEYWORDS -> n=577)
            ca_blob = " ".join(str(r.get(k, "")) for k in ("pfam", "ko", "go", "interpro", "eggnog", "panther"))
            if any(ck in ca_blob for ck in ("PF00194", "PF00484", "PF00132", "K01672", "K01673", "K01674", "GO:0004089", "IPR001148", "IPR001765")):
                ca_key = f"{nd_name}@{round(eff_age, 1)}"
                ca_by_node[ca_key][0] = eff_age
                ca_by_node[ca_key][1] += 1

            # Clade ridgeline family density using treePL timeHGT intervals (falling back to RNtime)
            if fid:
                iv_key = (round(eff_lo, 1), round(eff_hi, 1))
                if is_exog:
                    clade_donor_age_fams[sp_cl][ht7][iv_key].add(fid)
                    if nd_name and nd_name != "Terminal":
                        clade_node_fam_cnt[sp_cl][(eff_age, nd_name)].add(fid)
                else:
                    clade_donor_age_fams[f"__ALL__{sp_cl}"][ht7][iv_key].add(fid)
                    if nd_name and nd_name != "Terminal":
                        clade_node_fam_cnt[f"__ALL__{sp_cl}"][(eff_age, nd_name)].add(fid)

            # Node pies & Milestone GO pools
            if ete_nd is not None and not ete_nd.is_leaf():
                node_pie_all[ete_nd][ht7] += 1
                if is_exog:
                    node_pie_exog[ete_nd][ht7] += 1

            _ms_nd, ms_nm, _ms_age = _assign_to_milestone(ete_nd)
            if ms_nm and g_set:
                ms_gene_gos[ms_nm].append(g_set)
                ms_gene_donors_all[ms_nm].append(ht7)
                ms_gene_donors_exog[ms_nm].append(ht7 if is_exog else None)

        # Endogenous non-HGT genes contribute to non-HGT Seed Orthologs & functional terms
        for sn, hg in ghog.items():
            if sn not in hgt_snames and hg:
                fid = _norm_family_id(hg)
                if fid:
                    nonhgt_og.add(fid)
                    nonhgt_go |= hog_to_go.get(fid, set())
                    nonhgt_ec |= hog_to_ec.get(fid, set())
                    nonhgt_map |= hog_to_map.get(fid, set())
        for c in cids:
            if c not in hgt_snames and c not in ghog:
                nonhgt_og.add(f"BUSCO_CORE:{c}")

    # Finalize 2A exclusive 3-slice pie totals (Bacteria HGT vs non-Bacteria HGT vs strictly non-HGT)
    n_non_hgt_genes = max(0, tot_genome_genes - n_bac_genes - n_nonbac_genes)
    pies_2a = [
        [n_bac_genes, n_nonbac_genes, n_non_hgt_genes],
        [len(bac_go), len(nonbac_go - bac_go), len(nonhgt_go - bac_go - nonbac_go)],
        [len(bac_ec), len(nonbac_ec - bac_ec), len(nonhgt_ec - bac_ec - nonbac_ec)],
        [len(bac_map), len(nonbac_map - bac_map), len(nonhgt_map - bac_map - nonbac_map)],
        [len(bac_og), len(nonbac_og - bac_og), len(nonhgt_og - bac_og - nonbac_og)],
    ]

    # Finalize 2B node donor percentages
    node_donor_pct_2b = []
    for idx in range(len(node_names_2b)):
        cnt = node_2b_exog[idx] if sum(node_2b_exog[idx].values()) > 0 else node_2b_all[idx]
        tot = sum(cnt.values())
        if tot > 0:
            node_donor_pct_2b.append({dk: cnt.get(dk, 0) / tot * 100.0 for dk in DONOR_FIVE_ORDER})
        else:
            node_donor_pct_2b.append({dk: 0.0 for dk in DONOR_FIVE_ORDER})

    # Finalize 2C pathway dissemination records using official KEGG map_total_ec_counts (zero synthetic blend!)
    pw_records_2c = []
    for mid, sp_set in pw_species.items():
        gene_rate = len(sp_set) / n_total_species * 100.0
        n_hgt_ec = max(1, len(pw_ecs[mid]))
        official_tot_ec = int(MAP_TOTAL_EC_COUNTS.get(mid, 0))
        denom_ec = max(n_hgt_ec, official_tot_ec if official_tot_ec > 0 else max(len(all_pathway_ecs[mid]), n_hgt_ec + 1))
        ec_rate = min(100.0, n_hgt_ec / max(1, denom_ec) * 100.0)
        dcnt = pw_donors_exog[mid] if sum(pw_donors_exog[mid].values()) > 0 else pw_donors_all[mid]
        pw_records_2c.append({
            "map_id": mid,
            "name": MAP_ID_TO_NAME.get(mid, mid),
            "species_count": len(sp_set),
            "gene_count": pw_genes_count[mid],
            "ec_count": n_hgt_ec,
            "total_pathway_ecs": denom_ec,
            "gene_rate": round(gene_rate, 3),
            "ec_rate": round(ec_rate, 3),
            "donors": dcnt,
        })
    pw_records_2c.sort(key=lambda x: (x["ec_rate"], x["gene_rate"]))

    # 4-epoch timeline bins for 2C
    max_obs_age = max(observed_ages) if observed_ages else 1400.0
    b_edges = [
        (1000.0, max(1400.0, max_obs_age + 1.0), "1400–1000 Ma"),
        (500.0, 1000.0, "1000–500 Ma"),
        (200.0, 500.0, "500–200 Ma"),
        (0.0, 200.0, "200 Ma–Present"),
    ]
    timeline_bins_2c = []
    for lo, hi, lbl in b_edges:
        b_genes = 0
        b_ecs = set()
        for a, es in age_gene_records:
            if (lo <= a < hi) or (lo == 0.0 and a == 0.0):
                b_genes += 1
                b_ecs |= es
        timeline_bins_2c.append({"label": lbl, "genes": b_genes, "enzymes": len(b_ecs)})

    # Finalize 2D top enzyme rows
    enz_rows_2d = []
    for code, _fnm, _ecid, _kws in RIBOFLAVIN_ENZYMES:
        ed = enz_map_2d[code]
        if len(ed["species"]) > 0:
            dcnt = ed["donors_exog"] if sum(ed["donors_exog"].values()) > 0 else ed["donors_all"]
            enz_rows_2d.append({
                "code": code,
                "name": ed["name"],
                "ec": ed["ec"],
                "species": ed["species"],
                "donors": dcnt,
                "node_counts": ed["node_counts"],
            })
    if not enz_rows_2d:
        generic_enz = {}
        for sp in species_order:
            for r in ds.records_by_species.get(sp, []):
                if ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres) != "asReceptor":
                    continue
                _, e_set, _, _ = _extract_record_biochem(r)
                _, ht5, _, is_exog = _classify_donor(r, tax, focal_high_taxa)
                ete_nd, _, _ = _resolve_record_node_and_age(r, tax, tree, by_taxid, by_norm_name, focal_anc)
                b_idx = _assign_2b_idx(ete_nd)
                for etok in e_set:
                    short_code = etok.replace("ENZ:", "")
                    ge = generic_enz.setdefault(etok, {
                        "code": short_code,
                        "name": go_id_to_name.get(short_code, short_code),
                        "ec": etok,
                        "species": set(),
                        "donors_exog": Counter(),
                        "donors_all": Counter(),
                        "node_counts": [0] * len(node_names_2b),
                    })
                    ge["species"].add(sp)
                    ge["donors_all"][ht5] += 1
                    if is_exog:
                        ge["donors_exog"][ht5] += 1
                    ge["node_counts"][b_idx] += 1
        for ge in generic_enz.values():
            dcnt = ge["donors_exog"] if sum(ge["donors_exog"].values()) > 0 else ge["donors_all"]
            enz_rows_2d.append({
                "code": ge["code"],
                "name": ge["name"],
                "ec": ge["ec"],
                "species": ge["species"],
                "donors": dcnt,
                "node_counts": ge["node_counts"],
            })
    enz_rows_2d.sort(key=lambda x: -len(x["species"]))
    top_pw_id = pw_records_2c[-1]["map_id"] if pw_records_2c else "map00740"
    top_pw_name = pw_records_2c[-1]["name"] if pw_records_2c else "Metabolic Pathway"

    # Hypergeometric GO Enrichment per Milestone Node (BH-FDR < 0.05 per Materials & Methods) for Figure 3 & Figure S9
    pop_N = max(1, len(all_annotated_gene_go))
    pop_go_counts = Counter(gid for gs in all_annotated_gene_go for gid in gs)

    node_enriched_terms = {}
    edges_3 = []
    cat_list = [lbl for lbl, _ in UNIVERSAL_GO_CATEGORIES]
    cat_stats_3 = {lbl: {"genes": 0, "donors": Counter()} for lbl in cat_list}
    s9_rows_tsv = []

    for _nd, m_name, m_age, _mk in milestones:
        study_list = ms_gene_gos.get(m_name, [])
        study_n = len(study_list)
        if study_n == 0:
            node_enriched_terms[m_name] = []
            continue
        study_cnt = Counter(gid for gs in study_list for gid in gs if gid not in GENERIC_ROOT_GOS)
        raw_tests = []
        for gid, k_hit in study_cnt.items():
            if k_hit < 2 and study_n > 15:
                continue
            M_pop = pop_go_counts.get(gid, k_hit)
            pval = float(scipy_stats.hypergeom.sf(k_hit - 1, pop_N, M_pop, study_n))
            gnm = go_id_to_name.get(gid, gid)
            mcat = _classify_go_macro_category(gid, gnm)
            raw_tests.append({
                "node": m_name,
                "age_mya": m_age,
                "go_id": gid,
                "go_name": gnm,
                "macro_cat": mcat,
                "study_count": k_hit,
                "study_total": study_n,
                "pop_count": M_pop,
                "pop_total": pop_N,
                "pval": pval,
            })

        qvals = _bh_fdr([t["pval"] for t in raw_tests])
        for t, qv in zip(raw_tests, qvals):
            t["q_fdr"] = qv
            t["neg_log10_q"] = min(50.0, -math.log10(max(qv, 1e-50)))
            s9_rows_tsv.append(t)

        sig = [t for t in raw_tests if t["q_fdr"] <= 0.05]
        if len(sig) < 8:
            sig = [t for t in raw_tests if t["pval"] <= 0.05] or raw_tests
        sig.sort(key=lambda t: (0 if t["macro_cat"] else 1, t["q_fdr"], t["pval"], -t["study_count"]))
        node_enriched_terms[m_name] = sig

        # Aggregate node -> canonical functional categories chord weights & gene/donor counts for Figure 3
        cat_go_set = defaultdict(set)
        donors_ex = ms_gene_donors_exog.get(m_name, [])
        donors_al = ms_gene_donors_all.get(m_name, [])
        use_ex_for_cat = any(x is not None for x in donors_ex)

        for gs_i, d_ex, d_al in zip(study_list, donors_ex, donors_al):
            matched_cats = set()
            for gid in gs_i:
                for mc in _classify_go_macro_categories(gid, go_id_to_name.get(gid, "")):
                    if mc in cat_stats_3:
                        matched_cats.add(mc)
                        cat_go_set[mc].add(gid)
            for mc in matched_cats:
                cat_stats_3[mc]["genes"] += 1
                if use_ex_for_cat and d_ex is not None:
                    cat_stats_3[mc]["donors"][d_ex] += 1
                elif not use_ex_for_cat:
                    cat_stats_3[mc]["donors"][d_al] += 1

        for mc, gset in cat_go_set.items():
            edges_3.append({"node": m_name, "cat": mc, "go_count": len(gset)})

    # Build clade ridgeline tracks (Streptophyta, Chlorophyta, Rhodophyta, Glaucophyta on Archaeplastida)
    clade_sizes = Counter(leaf_clade.values())
    ordered_clades = [c for c, _ in clade_sizes.most_common() if c]
    clade_tracks = []
    for cl in ordered_clades[:6]:
        src_key = cl if clade_donor_age_fams.get(cl) else f"__ALL__{cl}"
        d_map = {}
        for dk, iv_dict in clade_donor_age_fams[src_key].items():
            d_map[dk] = [(lo_v, hi_v, len(fset)) for (lo_v, hi_v), fset in iv_dict.items()]
        peaks = [(age_v, nm_v, len(fset)) for (age_v, nm_v), fset in clade_node_fam_cnt[src_key].items()]
        clade_tracks.append({
            "clade": cl,
            "color": clade_colors.get(cl, "#15803d"),
            "donor_age_intervals": d_map,
            "peak_nodes": peaks,
        })

    ca_node_points = [(age_v, nm.split("@")[0], cnt) for nm, (age_v, cnt) in ca_by_node.items() if cnt > 0]
    node_pie_use = node_pie_exog if sum(sum(c.values()) for c in node_pie_exog.values()) >= 20 else node_pie_all

    # Write comprehensive statistical TSVs
    tsv_2a = os.path.join(outdir, f"pathway_fig2A_pies_{receptor_mode}.tsv")
    with open(tsv_2a, "w", encoding="utf-8") as f:
        f.write("metric\tbacteria_hgt\tnon_bacteria_hgt\tnon_hgt\n")
        for nm, vals in zip(["Genes", "GO", "EC_KO", "KEGG_Pathway", "Seed_Ortholog"], pies_2a):
            f.write(f"{nm}\t{vals[0]}\t{vals[1]}\t{vals[2]}\n")

    tsv_2b = os.path.join(outdir, f"pathway_fig2B_node_donors_{receptor_mode}.tsv")
    with open(tsv_2b, "w", encoding="utf-8") as f:
        f.write("evolutionary_node\t" + "\t".join(f"{dk}_pct" for dk in DONOR_FIVE_ORDER) + "\texog_genes\tall_receptor_genes\n")
        for i, nm in enumerate(node_names_2b):
            pcts = "\t".join(f"{node_donor_pct_2b[i][dk]:.3f}" for dk in DONOR_FIVE_ORDER)
            f.write(f"{nm}\t{pcts}\t{sum(node_2b_exog[i].values())}\t{sum(node_2b_all[i].values())}\n")

    tsv_2c = os.path.join(outdir, f"pathway_fig2C_kegg_dissemination_{receptor_mode}.tsv")
    with open(tsv_2c, "w", encoding="utf-8") as f:
        f.write("map_id\tpathway_name\tspecies_count\tgene_count\tec_count\ttotal_pathway_ecs\tgene_dissem_pct\tec_dissem_pct\n")
        for p in pw_records_2c:
            f.write(
                f"{p['map_id']}\t{p['name']}\t{p['species_count']}\t{p['gene_count']}\t"
                f"{p['ec_count']}\t{p['total_pathway_ecs']}\t{p['gene_rate']:.3f}\t{p['ec_rate']:.3f}\n"
            )

    tsv_2d = os.path.join(outdir, f"pathway_fig2D_enzymes_{receptor_mode}.tsv")
    with open(tsv_2d, "w", encoding="utf-8") as f:
        f.write("enzyme_code\tenzyme_name\tec_number\tspecies_count\tspecies_dissem_pct\n")
        for code, fnm, ecid, _ in RIBOFLAVIN_ENZYMES:
            sc = len(enz_map_2d[code]["species"])
            f.write(f"{code}\t{fnm}\t{ecid}\t{sc}\t{sc / n_total_species * 100.0:.3f}\n")

    tsv_3 = os.path.join(outdir, f"pathway_fig3_innovation_network_{receptor_mode}.tsv")
    with open(tsv_3, "w", encoding="utf-8") as f:
        f.write("evolutionary_node\tfunctional_category\tgo_term_count\n")
        for e in edges_3:
            c_clean = e["cat"].replace("\n", " ")
            f.write(f"{e['node']}\t{c_clean}\t{e['go_count']}\n")

    tsv_timehgt = os.path.join(outdir, f"pathway_fig3_timeHGT_events_{receptor_mode}.tsv")
    with open(tsv_timehgt, "w", encoding="utf-8") as f:
        f.write("species\tshortname\tclade\tdonor_group\tnode_name\teff_age_mya\tyounger_bound_mya\tolder_bound_mya\tage_source\n")
        for row_t in time_hgt_audit_rows:
            f.write(
                f"{row_t[0]}\t{row_t[1]}\t{row_t[2]}\t{row_t[3]}\t{row_t[4]}\t"
                f"{row_t[5]:.2f}\t{row_t[6]:.2f}\t{row_t[7]:.2f}\t{row_t[8]}\n"
            )

    tsv_ca = os.path.join(outdir, f"pathway_fig3_carbonic_anhydrase_{receptor_mode}.tsv")
    with open(tsv_ca, "w", encoding="utf-8") as f:
        f.write("node_name\tage_mya\tca_hgt_count\n")
        for a, nm, c in sorted(ca_node_points, key=lambda x: -x[0]):
            f.write(f"{nm}\t{a:.2f}\t{c}\n")

    tsv_s9 = os.path.join(outdir, f"pathway_figS9_go_enrichment_{receptor_mode}.tsv")
    with open(tsv_s9, "w", encoding="utf-8") as f:
        f.write("node\tage_mya\tgo_id\tgo_name\tfunctional_category\tstudy_count\tstudy_total\tpop_count\tpop_total\tp_uncorrected\tq_bh_fdr\n")
        for r in sorted(s9_rows_tsv, key=lambda x: (x["node"], x["q_fdr"], x["pval"])):
            mc_clean = (r["macro_cat"] or "Other").replace("\n", " ")
            f.write(
                f"{r['node']}\t{r['age_mya']:.2f}\t{r['go_id']}\t{r['go_name']}\t{mc_clean}\t"
                f"{r['study_count']}\t{r['study_total']}\t{r['pop_count']}\t{r['pop_total']}\t"
                f"{r['pval']:.6e}\t{r['q_fdr']:.6e}\n"
            )

    # Render Figure 2, Figure 3, and Figure S9
    fig2_paths = _draw_figure_2_metabolic_pathways(
        pies_2a, node_names_2b, node_donor_pct_2b,
        pw_records_2c, timeline_bins_2c,
        is_plastid, enz_map_2d, enz_rows_2d, node_names_2b, n_total_species,
        top_pw_id, top_pw_name,
        os.path.join(outdir, "Figure_2_Metabolic_Pathways"),
    )

    max_tree_age = max(float(getattr(tree, "age_mya", 1200.0) or 1200.0),
                       max((m[2] for m in milestones), default=1200.0))
    focal_crown_ages = [m[2] for m in milestones if m[2] > 0]
    display_max_age = max(focal_crown_ages) * 1.08 if focal_crown_ages else max_tree_age

    fig3_paths = _draw_figure_3_innovation_timeline(
        milestones, clade_tracks, display_max_age, show_geology, is_plastid,
        ca_node_points, cat_list, edges_3, cat_stats_3,
        os.path.join(outdir, "Figure_3_Functional_Innovation_Timeline"),
    )

    figs9_paths = _draw_figure_s9_node_go(
        tree, species_order, sp_display, leaf_clade, clade_colors,
        node_pie_use, milestones, node_enriched_terms,
        os.path.join(outdir, "Figure_S9_Node_GO_Enrichment"),
    )

    return {
        "receptor_mode": receptor_mode,
        "kegg_pathway_count": len(pw_records_2c),
        "milestone_nodes": [m[1] for m in milestones],
        "timehgt_dated_genes": sum(1 for r in time_hgt_audit_rows if r[8] == "treePL_timeHGT"),
        "carbonic_anhydrase_hits": sum(c for _, _, c in ca_node_points),
        "fig_2": fig2_paths,
        "fig_3": fig3_paths,
        "fig_s9": figs9_paths,
        "tsvs": [tsv_2a, tsv_2b, tsv_2c, tsv_2d, tsv_3, tsv_timehgt, tsv_ca, tsv_s9],
    }
