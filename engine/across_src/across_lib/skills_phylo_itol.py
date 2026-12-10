import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: skills_phylo_itol.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/skills_phylo_itol', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Universal, zero-hardcoding phylogenetic & iTOL dual-track skills (Figures S1-S7).

Exposes three entry points compatible with any focal domain of life
(Archaeplastida, Metazoa, Fungi, Bacteria, Archaea, Protists):
  1. run_skill_connection  -> Figure S1A (Circular Tree of Life + Bezier Chords),
                              Figure S1_Composite (S1A + S1B Rose Pie + S1C Kingdom Bars),
                              interactive connection.html, connection_summary.tsv,
                              and Track A iTOL DATASET_CONNECTION bundle.
  2. run_skill_nodepie     -> Figures S2-S5 (Rectangular Species Tree + Clade Ranges +
                              Distortion-Free Physical-Circle Node Origin Pies) +
                              Track A iTOL DATASET_PIECHART bundles.
  3. run_skill_mmsh_matrix -> Figures S6-S7 (Left Outgroup Phylum NCBI Tree x Bottom
                              Focal Species Tree + Scaled Bubble Matrix + Right Total Bars)
                              + TSV matrices & Track A iTOL DATASET_HEATMAP bundles.
"""

import json
import math
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Polygon, Rectangle, Wedge

from ete3 import Tree as ETree

from .itol_exporter import ITOLBundleBuilder
from .phylo_canvas import PolarTreeCanvas, RectTreeCanvas, arc_points, polar_to_xy
from .style import (
    KINGDOM_COLORS,
    apply_pub_style,
    assign_clade_colors,
    clean_species_display,
    save_pub_figure,
)
from .taxonomy import CRASH_ROOT_TAXIDS, PLASTID_EUK_TAXIDS

DEFAULT_ECHARTS_JS = (
    "data/local_inputs"
    "panplant_hgt_pipeline-bug-step12-hog-deepseek-case/work/v6/vendor/js/echarts.min.en.js"
)
DEFAULT_JSPDF_JS = (
    "data/local_inputs"
    "panplant_hgt_pipeline-bug-step12-hog-deepseek-case/work/v6/vendor/js/jspdf.umd.min.js"
)

# High-contrast origin palette (enhancing Fungi vs Metazoa distinction while preserving KINGDOM_COLORS)
ORIGIN_PALETTE = dict(KINGDOM_COLORS)
ORIGIN_PALETTE.update({
    "Bacteria": "#3182bd",
    "Archaea": "#756bb1",
    "Chromalveolata": "#31a354",
    "Fungi": "#e6550d",
    "Metazoa": "#b2182b",
    "Amoebozoa": "#8c6d31",
    "Viruses": "#7b6888",
    "Other_Euk": "#fd8d3c",
    "Eukaryota (other)": "#fd8d3c",
})

# Canonical external high-level taxonomic groups and display order
EXTERNAL_KINGDOM_ORDER = [
    "Bacteria",
    "Archaea",
    "Chromalveolata",
    "Fungi",
    "Metazoa",
    "Amoebozoa",
    "Viridiplantae",
    "Rhodophyta",
    "Glaucophyta",
    "Other_Euk",
    "Viruses",
]

# Synonym -> NCBI taxid fallback for legacy phylum/group strings in HGT tables
LEGACY_TAXON_SYNONYMS = {
    "Proteobacteria": "1224",
    "Pseudomonadota": "1224",
    "Firmicutes": "1239",
    "Bacillota": "1239",
    "Actinobacteria": "201174",
    "Actinomycetota": "201174",
    "Cyanobacteria": "1117",
    "Cyanobacteriota": "1117",
    "Bacteroidetes": "976",
    "Bacteroidota": "976",
    "Bacteroidetes/Chlorobi_group": "68336",
    "Chloroflexi": "200795",
    "Chloroflexota": "200795",
    "Planctomycetes": "203682",
    "Planctomycetota": "203682",
    "Acidobacteria": "57723",
    "Acidobacteriota": "57723",
    "Verrucomicrobia": "74201",
    "Verrucomicrobiota": "74201",
    "Chlamydiae": "204428",
    "Chlamydiota": "204428",
    "Spirochaetes": "203691",
    "Spirochaetota": "203691",
    "Fusobacteria": "32066",
    "Fusobacteriota": "32066",
    "Deinococcus-Thermus": "1297",
    "Deinococcota": "1297",
    "Chlorobi": "1090",
    "Chlorobiota": "1090",
    "Myxococcota": "2818505",
    "Terrabacteria_group": "1783272",
    "PVC_group": "1783257",
    "Euryarchaeota": "28890",
    "Thermoproteota": "28889",
    "Crenarchaeota": "28889",
    "Ascomycota": "4890",
    "Basidiomycota": "5204",
    "Mucoromycota": "1913637",
    "Chytridiomycota": "4761",
    "Zoopagomycota": "1913638",
    "Microsporidia": "6029",
    "Chordata": "7711",
    "Arthropoda": "6656",
    "Nematoda": "6231",
    "Mollusca": "6447",
    "Annelida": "6340",
    "Cnidaria": "6073",
    "Platyhelminthes": "6157",
    "Porifera": "6040",
    "Echinodermata": "7586",
    "Brachiopoda": "7568",
    "Haptophyta": "2830",
    "Cryptophyta": "3027",
    "Cryptophyceae": "3027",
    "Oomycota": "4762",
    "Bacillariophyta": "2836",
    "Dinophyceae": "2864",
    "Ciliophora": "5878",
    "Apicomplexa": "5794",
    "Cercozoa": "136419",
    "Foraminifera": "29178",
    "Perkinsozoa": "29176",
    "Phaeophyceae": "2870",
    "Chrysophyceae": "2825",
    "Eustigmatophyceae": "5747",
    "Pelagophyceae": "35675",
    "Dictyochophyceae": "35676",
    "Raphidophyceae": "39447",
}

SKIP_GENERIC_TAXA = {
    "root", "cellular organisms", "cellular_organisms",
    "Bacteria", "Archaea", "Eukaryota", "Viruses",
    "Pseudomonadati", "Bacillati", "Terrabacteria group", "Terrabacteria_group",
    "FCB group", "PVC group", "PVC_group", "Proteobacteria/Bacteroidetes",
    "Opisthokonta", "Bilateria", "Eumetazoa", "Protostomia", "Deuterostomia",
    "Ecdysozoa", "Lophotrochozoa", "Dikarya", "Sar", "Chromalveolate", "Chromalveolata",
}


# ===========================================================================
# 0. Universal Focal-Clade, Node-Mapping & Partner-Taxon Helpers
# ===========================================================================

def _build_children_index(tax):
    """Build cached parent -> [children] map on TaxonContext once per session."""
    if not hasattr(tax, "_children_of_cache") or tax._children_of_cache is None:
        ch = defaultdict(list)
        for tx, pa in tax.parent_of.items():
            if pa and pa != tx:
                ch[pa].append(tx)
        tax._children_of_cache = ch
    return tax._children_of_cache


def _build_focal_context(ds, tax, egt_mode="auto"):
    """Construct zero-hardcoding focal tree, leaf display map, and clade boundaries."""
    sp_to_taxid = {
        sp: str(ds.species_taxid[sp]).strip()
        for sp in ds.species_list
        if ds.species_taxid.get(sp) and str(ds.species_taxid[sp]).strip() in tax.parent_of
    }
    focal_tree = tax.build_species_tree(sp_to_taxid)
    sp_taxids = list(sp_to_taxid.values())
    focal_lca = tax.lca(sp_taxids) if sp_taxids else "1"
    focal_lca_name = tax.sci_name(focal_lca, "Focal Clade")
    if focal_lca_name in ("root", "cellular organisms", "Eukaryota") and tax.is_plastid_focal_group(sp_taxids):
        focal_lca_name = "Archaeplastida"

    split_egt = tax.should_split_egt(sp_taxids, egt_mode=egt_mode)
    if split_egt:
        active_egt = "mitochondria" if egt_mode == "mitochondria" else "plastid"
    else:
        active_egt = "none"

    # Leaf display names (disambiguate duplicate binomials automatically)
    raw_disp = {}
    disp_counts = Counter()
    for sp in ds.species_list:
        tx = sp_to_taxid.get(sp, "")
        sn = tax.sci_name(tx, "") if tx else ""
        # Check if stem encodes a more specific species synonym (e.g. Scenedesmus_obliquus vs Tetradesmus_obliquus)
        d = clean_species_display(sp, sci_name=sn, include_code=False)
        raw_disp[sp] = d
        disp_counts[d] += 1

    leaf_display = {}
    for sp, d in raw_disp.items():
        if disp_counts[d] > 1:
            alt = clean_species_display(sp, sci_name=None, include_code=True)
            code = sp.split("_", 1)[0] if "_" in sp else ""
            if alt and alt != d:
                leaf_display[sp] = f"{alt} ({code})" if code and code not in alt else alt
            else:
                leaf_display[sp] = clean_species_display(sp, sci_name=d, include_code=True)
        else:
            leaf_display[sp] = d

    leaf_clade = {sp: tax.resolve_focal_clade(sp_to_taxid.get(sp, "")) for sp in ds.species_list}
    ordered_leaves = [lf.name for lf in focal_tree.get_leaves()] if focal_tree else list(ds.species_list)
    clade_colors = assign_clade_colors([leaf_clade.get(lf, "") for lf in ordered_leaves])

    focal_high_taxa = {
        tax.classify_high_taxon("", f"x@@{tx}") for tx in sp_taxids
    } - {"Unknown", "Other_Euk"}
    focal_clade_set = set(leaf_clade.values()) - {"", "Unclassified"}

    # Lookup tables for mapping HGT node strings onto focal_tree
    node_by_sci = {}
    node_by_tx = {}
    node_by_leaf = {}
    if focal_tree is not None:
        # Traverse preorder so internal clade nodes take precedence over species leaves sharing a name
        for n in focal_tree.traverse("preorder"):
            tx = getattr(n, "taxid", "")
            sn = getattr(n, "sci_name", "")
            if n.is_leaf():
                node_by_leaf[n.name] = n
            if tx:
                if tx not in node_by_tx or not n.is_leaf():
                    node_by_tx[tx] = n
            if sn:
                for key in (sn, sn.replace(" ", "_"), sn.lower(), sn.replace(" ", "_").lower()):
                    if key not in node_by_sci or (node_by_sci[key].is_leaf() and not n.is_leaf()):
                        node_by_sci[key] = n
            nm_tail = n.name.split("|")[-1]
            node_by_sci.setdefault(nm_tail, n)

    return {
        "sp_to_taxid": sp_to_taxid,
        "focal_tree": focal_tree,
        "ordered_leaves": ordered_leaves,
        "focal_lca": focal_lca,
        "focal_lca_name": focal_lca_name,
        "split_egt": split_egt,
        "active_egt": active_egt,
        "leaf_display": leaf_display,
        "leaf_clade": leaf_clade,
        "clade_colors": clade_colors,
        "focal_high_taxa": focal_high_taxa,
        "focal_clade_set": focal_clade_set,
        "node_by_sci": node_by_sci,
        "node_by_tx": node_by_tx,
        "node_by_leaf": node_by_leaf,
    }


def _extract_taxid_from_partner(tax, node_str="", mmsh_str=""):
    """Resolve the most specific NCBI taxid available for a partner node or MMSH sequence token."""
    if mmsh_str:
        first_tok = mmsh_str.split(",")[0].strip()
        if "@@" in first_tok:
            cand = first_tok.split("@@")[-1].strip()
            if cand in tax.parent_of:
                return cand
        # Fallback if strain taxid is newer than nodes.dmp: try Genus or Group from Kingdom--Group--Genus_species
        if "--" in first_tok:
            segs = first_tok.split("@@")[0].split("--")
            if len(segs) >= 3:
                sp_part = segs[2].split(".")[0]
                genus = sp_part.split("_")[0]
                for probe in (sp_part.replace("_", " "), genus):
                    if probe in tax.name_to_taxid and tax.name_to_taxid[probe] in tax.parent_of:
                        return tax.name_to_taxid[probe]
            if len(segs) >= 2:
                grp = segs[1].strip()
                tx = LEGACY_TAXON_SYNONYMS.get(grp) or tax.name_to_taxid.get(grp) or tax.name_to_taxid.get(grp.replace("_", " "))
                if tx and tx in tax.parent_of:
                    return tx

    if node_str:
        for seg in reversed(node_str.replace("--", ".").split(".")):
            seg = seg.strip()
            if not seg:
                continue
            if seg.startswith("taxid_"):
                cand = seg[6:]
                if cand in tax.parent_of:
                    return cand
            tx = LEGACY_TAXON_SYNONYMS.get(seg) or tax.name_to_taxid.get(seg) or tax.name_to_taxid.get(seg.replace("_", " "))
            if tx and tx in tax.parent_of:
                return tx
    return ""


def _is_partner_focal(tax, focal_ctx, node_str="", mmsh_str=""):
    """Return True if the partner belongs inside the focal clade itself (intra-focal)."""
    focal_lca = focal_ctx["focal_lca"]
    tx = _extract_taxid_from_partner(tax, node_str, mmsh_str)
    if tx and focal_lca not in ("1", "131567", "2759"):
        if focal_lca in ("2", "2157"):
            # When the focal dataset is an entire prokaryotic domain, check whether partner phylum is in focal clades
            p_cl = tax.resolve_focal_clade(tx)
            return p_cl in focal_ctx["focal_clade_set"]
        lin = set(tax.lineage(tx))
        if focal_lca in lin:
            return True
        if tax.is_plastid_focal_group(focal_ctx["sp_to_taxid"].values()) and (lin & PLASTID_EUK_TAXIDS):
            return True
        return False

    kgd = tax.classify_high_taxon(node_str, mmsh_str)
    if kgd in focal_ctx["focal_high_taxa"]:
        if focal_lca in ("2", "2157"):
            p_nm, _ = tax.resolve_phylum_of_partner(node_str, mmsh_str)
            return p_nm in focal_ctx["focal_clade_set"]
        return True
    comb = f"{node_str or ''}.{mmsh_str or ''}"
    if "Archaeplastida" in comb and tax.is_plastid_focal_group(focal_ctx["sp_to_taxid"].values()):
        return True
    return False


def _resolve_partner_phylum_smart(tax, node_str="", mmsh_str=""):
    """Resolve a clean, monophyletic partner phylum/class/subphylum (name, taxid, kingdom)
    from nodes.dmp without collapsing SAR/protist lineages into generic kingdom nodes.
    """
    kgd = tax.classify_high_taxon(node_str, mmsh_str)
    tx = _extract_taxid_from_partner(tax, node_str, mmsh_str)
    if tx:
        lin = tax.lineage(tx)  # tip -> root
        # 1) Exact phylum
        for anc in lin:
            if tax.rank_of.get(anc) == "phylum":
                nm = tax.sci_name(anc)
                if nm == "Glaucocystophyceae":
                    nm = "Glaucophyta"
                return nm, anc, kgd
        # 2) Subphylum or class (critical for SAR: Ciliophora, Cercozoa, Foraminifera, Dinophyceae, Oomycota, Cryptophyceae)
        for rk_set in (("subphylum", "class"), ("subclass", "order")):
            for anc in lin:
                if tax.rank_of.get(anc) in rk_set:
                    nm = tax.sci_name(anc)
                    if nm not in SKIP_GENERIC_TAXA:
                        return nm, anc, kgd
        # 3) Deepest informative suprageneric clade below kingdom/superkingdom (never species/genus)
        low_ranks = {"species", "subspecies", "strain", "varietas", "forma", "species group", "species subgroup", "genus", "subgenus"}
        for anc in lin:
            rk = tax.rank_of.get(anc, "")
            nm = tax.sci_name(anc)
            if rk in ("superkingdom", "domain", "kingdom"):
                break
            if rk in low_ranks:
                continue
            if nm and nm not in SKIP_GENERIC_TAXA and not nm.startswith("unclassified") and " " not in nm:
                return nm, anc, kgd
        # 4) Fallback to named supergroup clade (e.g. Stramenopiles, Alveolata, Rhizaria) rather than binomial species
        for anc in lin:
            nm = tax.sci_name(anc)
            if nm in ("Stramenopiles", "Alveolata", "Rhizaria", "Haptista", "Cryptophyceae", "Ochrophyta"):
                return nm, anc, kgd

    # Fallback string extraction
    p_nm, p_tx = tax.resolve_phylum_of_partner(node_str, mmsh_str)
    if p_nm and p_nm not in SKIP_GENERIC_TAXA:
        return p_nm, p_tx, kgd
    if node_str:
        for seg in reversed(node_str.split(".")):
            seg_c = seg.strip()
            if seg_c and seg_c not in SKIP_GENERIC_TAXA:
                tx_c = LEGACY_TAXON_SYNONYMS.get(seg_c) or tax.name_to_taxid.get(seg_c, "")
                return seg_c.replace("_", " "), tx_c, kgd
    return "", "", kgd


def _extract_focal_taxids_from_mmsh(mmsh_str, tax, focal_ctx):
    """Extract focal-clade homolog taxids from comma-separated MMSH string for LCA inference."""
    out = []
    if not mmsh_str:
        return out
    for tok in mmsh_str.split(","):
        if "@@" not in tok:
            continue
        cand = tok.split("@@")[-1].strip()
        if cand in tax.parent_of and _is_partner_focal(tax, focal_ctx, "", tok):
            out.append(cand)
    return out


def _map_focal_node(node_str, rec, focal_ctx, tax):
    """Map a receptor_node or donor_node (or inferred LCA when unresolved) onto focal_tree."""
    by_sci = focal_ctx["node_by_sci"]
    by_tx = focal_ctx["node_by_tx"]
    by_leaf = focal_ctx["node_by_leaf"]

    if node_str:
        for seg in reversed(node_str.split(".")):
            s = seg.strip()
            if not s:
                continue
            for probe in (s, s.replace("_", " "), s.lower(), s.replace("_", " ").lower()):
                if probe in by_sci:
                    return by_sci[probe]
            if s.startswith("taxid_"):
                tx = s[6:]
                if tx in by_tx:
                    return by_tx[tx]
                for anc in tax.lineage(tx):
                    if anc in by_tx:
                        return by_tx[anc]
            tx = tax.name_to_taxid.get(s) or tax.name_to_taxid.get(s.replace("_", " "))
            if tx:
                if tx in by_tx:
                    return by_tx[tx]
                for anc in tax.lineage(tx):
                    if anc in by_tx:
                        return by_tx[anc]

    # Fallback for inclusive-mode unresolved records (where receptor_node is NA):
    # Compute LCA across focal homologs in mmsh_in + query species taxid
    cand_txs = _extract_focal_taxids_from_mmsh(rec.get("mmsh_in", ""), tax, focal_ctx)
    q_tx = str(rec.get("taxid", "")).strip()
    if q_tx and q_tx in tax.parent_of:
        cand_txs.append(q_tx)
    if cand_txs:
        uniq_txs = list(dict.fromkeys(cand_txs))
        if len(uniq_txs) == 1 and rec.get("species") in by_leaf:
            return by_leaf[rec["species"]]
        lca_tx = tax.lca(uniq_txs)
        if lca_tx in by_tx:
            return by_tx[lca_tx]
        for anc in tax.lineage(lca_tx):
            if anc in by_tx:
                return by_tx[anc]

    if rec.get("species") in by_leaf:
        return by_leaf[rec["species"]]
    return focal_ctx["focal_tree"]


def _resolve_donor_partner_for_asdonor(rec, tax, focal_ctx):
    """Resolve external recipient partner (node_str, mmsh_str) for an asDonor record.
    Handles BOTH Step 3 per-species tables (where external partner is in mmsh_in)
    AND Step 2 global-interim tables (where mmsh_in is focal ingroup and external partner is in msmh_out / receptor_node).
    """
    rnode = rec.get("receptor_node", "")
    m_in = rec.get("mmsh_in", "")
    m_out = rec.get("msmh_out", "")

    if m_in:
        ext_tokens = [
            tok for tok in m_in.split(",")
            if tok.strip() and not _is_partner_focal(tax, focal_ctx, "", tok)
        ]
        if ext_tokens:
            return rnode, ",".join(ext_tokens)

    if m_out and not _is_partner_focal(tax, focal_ctx, "", m_out):
        return rnode, m_out

    return rnode, m_in or m_out


def _node_clean_label(node):
    sn = getattr(node, "sci_name", "")
    if sn and not sn.isdigit():
        return "Glaucophyta" if sn == "Glaucocystophyceae" else sn
    nm = node.name.split("|")[-1]
    return "Glaucophyta" if nm == "Glaucocystophyceae" else nm


def _export_itol_clean_tree(root, id_prefix="N"):
    """Create a deep copy of an ete3 tree with sanitized unique IDs for 100% compliant iTOL v6 Newick
    upload, returning (newick_str, orig_node_to_itol_id, itol_id_to_display_label).
    """
    orig_to_id = {}
    id_to_label = {}
    used_ids = set()
    counter = [1]

    def make_id(raw_hint):
        clean = re.sub(r"[^A-Za-z0-9_.-]", "_", str(raw_hint)).strip("_") or f"{id_prefix}{counter[0]}"
        if clean in used_ids:
            clean = f"{clean}_{counter[0]}"
        counter[0] += 1
        used_ids.add(clean)
        return clean

    def clone(n):
        tx = getattr(n, "taxid", "")
        if n.is_leaf():
            nid = make_id(n.name)
            disp = getattr(n, "display_label", "") or _node_clean_label(n)
        else:
            nid = make_id(f"TX_{tx}" if tx else f"{id_prefix}_{_node_clean_label(n)}")
            disp = _node_clean_label(n)
        orig_to_id[n] = nid
        id_to_label[nid] = disp
        cn = ETree(name=nid, dist=1.0)
        for ch in n.children:
            cn.add_child(clone(ch))
        return cn

    copied = clone(root)
    nwk = copied.write(format=1)
    # Ensure root ID is also written before trailing semicolon for iTOL internal-node root support
    if nwk.endswith(";"):
        root_id = orig_to_id[root]
        if not nwk[:-1].endswith(root_id):
            nwk = nwk[:-1] + f"{root_id};"
    return nwk, orig_to_id, id_to_label


# ===========================================================================
# 1. Skill: connection (Reproduces Figure S1A, S1B, S1C + HTML + iTOL Bundle)
# ===========================================================================

def _build_tree_of_life(tax, focal_ctx, observed_donor_phyla):
    """Construct a balanced universal Tree of Life combining:
      - All focal species (full taxonomy)
      - All observed external donor phyla/classes + representative major phyla per domain from nodes.dmp,
        expanded 2 levels down (class/order) so external domains form crisp, natural phylogenetic clades
        around the 360-degree circle (matching Figure S1A).
    """
    children_of = _build_children_index(tax)
    sp_to_taxid = focal_ctx["sp_to_taxid"]

    # Seed major external domains/kingdoms (excluding any that coincide with focal_lca)
    seed_domains = [
        ("Bacteria", "2", 8),
        ("Archaea", "2157", 4),
        ("Viruses", "10239", 3),
        ("Chromalveolata", "233", 5),
        ("Fungi", "4751", 4),
        ("Metazoa", "33208", 6),
        ("Amoebozoa", "554915", 2),
    ]

    # Start with observed donor phyla (taxid -> (phylum_name, kgd, count))
    ext_phyla = {}  # tx -> (name, kgd)
    per_kgd_count = Counter()
    for (p_nm, p_tx, kgd), _cnt in observed_donor_phyla.most_common():
        if p_tx and p_tx in tax.parent_of and not _is_partner_focal(tax, focal_ctx, "", f"x@@{p_tx}"):
            ext_phyla[p_tx] = (p_nm, kgd)
            per_kgd_count[kgd] += 1

    # Top up underrepresented external domains from real nodes.dmp phyla/classes so the Tree of Life is complete
    def find_rep_phyla(root_tx, target_n):
        found = []
        queue = [root_tx]
        seen = {root_tx}
        while queue and len(found) < target_n * 3:
            cur = queue.pop(0)
            rk = tax.rank_of.get(cur, "")
            nm = tax.sci_name(cur, "")
            if cur != root_tx and rk in ("phylum", "class") and nm and "Candidatus" not in nm and "environmental" not in nm.lower() and "unclassified" not in nm.lower():
                if not _is_partner_focal(tax, focal_ctx, "", f"x@@{cur}"):
                    found.append((cur, nm))
                    continue
            if len(seen) < 4000:
                for ch in sorted(children_of.get(cur, []), key=lambda x: int(x) if x.isdigit() else 10**9)[:25]:
                    if ch not in seen:
                        seen.add(ch)
                        queue.append(ch)
        return found[:target_n]

    for dom_nm, dom_tx, min_n in seed_domains:
        if dom_tx not in tax.parent_of:
            continue
        if _is_partner_focal(tax, focal_ctx, dom_nm, f"x@@{dom_tx}"):
            continue
        need = max(0, min_n - per_kgd_count[dom_nm])
        if need > 0:
            for r_tx, r_nm in find_rep_phyla(dom_tx, need + 2):
                if r_tx not in ext_phyla and len(ext_phyla) < 95:
                    ext_phyla[r_tx] = (r_nm, dom_nm)
                    per_kgd_count[dom_nm] += 1
                    if per_kgd_count[dom_nm] >= min_n:
                        break

    # Remove any external phylum taxid that is a strict ancestor of another external phylum taxid
    ext_ancs = set()
    for tx in list(ext_phyla.keys()):
        for anc in tax.lineage(tx)[1:]:
            ext_ancs.add(anc)
    for tx in list(ext_phyla.keys()):
        if tx in ext_ancs and sum(1 for k in ext_phyla if tx in tax.lineage(k)[1:]) > 0:
            # Keep if it was an observed chord source; build logic below handles internal nodes gracefully!
            pass

    nodes = {}

    def get_node(tx):
        if tx not in nodes:
            nm = tax.sci_name(tx, tx)
            rk = tax.rank_of.get(tx, "")
            n = ETree(name=f"{rk}|{nm}" if rk else nm)
            n.add_features(taxid=tx, rank=rk, sci_name=nm, is_focal_species=False, ext_kgd="")
            nodes[tx] = n
        return nodes[tx]

    # 1) Attach all focal species
    focal_ancs_with_kids = set()
    for tx in sp_to_taxid.values():
        for anc in tax.lineage(tx)[1:]:
            focal_ancs_with_kids.add(anc)

    for sp, tx in sorted(sp_to_taxid.items()):
        lin = list(reversed(tax.lineage(tx)))
        for i in range(len(lin) - 1):
            p_n, c_n = get_node(lin[i]), get_node(lin[i + 1])
            if c_n.up is None:
                p_n.add_child(c_n)
        tip_n = get_node(tx)
        same_tx_sps = [s for s, t in sp_to_taxid.items() if t == tx]
        if len(same_tx_sps) == 1 and tx not in focal_ancs_with_kids:
            tip_n.name = sp
            tip_n.add_features(
                is_focal_species=True,
                display_label=focal_ctx["leaf_display"].get(sp, sp),
                sector_group=focal_ctx["leaf_clade"].get(sp, ""),
            )
        else:
            lf = ETree(name=sp)
            lf.add_features(
                taxid=tx,
                rank="species",
                sci_name=tax.sci_name(tx, sp),
                is_focal_species=True,
                display_label=focal_ctx["leaf_display"].get(sp, sp),
                sector_group=focal_ctx["leaf_clade"].get(sp, ""),
            )
            tip_n.add_child(lf)

    # 2) Attach external phyla and expand 2 representative child levels for natural clade fan appearance
    for p_tx, (p_nm, kgd) in ext_phyla.items():
        lin = list(reversed(tax.lineage(p_tx)))
        for i in range(len(lin) - 1):
            p_n, c_n = get_node(lin[i]), get_node(lin[i + 1])
            if c_n.up is None:
                p_n.add_child(c_n)
        pn = get_node(p_tx)
        pn.add_features(ext_kgd=kgd, display_label=p_nm, sector_group=kgd)

    # Expand 2 levels under external phylum leaves so major domains form visually balanced sectors
    MAX_KIDS = [2, 2]

    def expand_ext(p_node, p_tx, level, kgd):
        if level >= len(MAX_KIDS):
            return
        cands = []
        for ch in children_of.get(p_tx, []):
            if ch in nodes:
                continue
            rk = tax.rank_of.get(ch, "")
            nm = tax.sci_name(ch, "")
            if rk in ("class", "order", "family", "subphylum") and nm and "unclassified" not in nm.lower() and "environmental" not in nm.lower():
                cands.append(ch)
        cands.sort(key=lambda x: int(x) if x.isdigit() else 10**9)
        for ch in cands[:MAX_KIDS[level]]:
            cn = get_node(ch)
            cn.add_features(
                ext_kgd=kgd,
                display_label=tax.sci_name(ch, ch),
                sector_group=kgd,
            )
            if cn.up is None:
                p_node.add_child(cn)
            expand_ext(cn, ch, level + 1, kgd)

    for p_tx, (p_nm, kgd) in ext_phyla.items():
        pn = nodes.get(p_tx)
        if pn is not None and pn.is_leaf():
            expand_ext(pn, p_tx, 0, kgd)

    root = nodes.get("1")
    if root is None:
        top_nodes = [n for n in nodes.values() if n.up is None]
        root = ETree(name="no rank|root")
        root.add_features(taxid="1", rank="no rank", sci_name="root")
        for tn in top_nodes:
            root.add_child(tn)

    # Assign sector_group to every leaf and sort clades so each supergroup/clade forms ONE contiguous arc!
    leaf_sector = {}
    for lf in root.get_leaves():
        if getattr(lf, "is_focal_species", False):
            sec = focal_ctx["leaf_clade"].get(lf.name, focal_ctx["focal_lca_name"])
            # Group minor 1-species focal phyla cleanly or keep main focal phyla
            leaf_sector[lf.name] = sec
        else:
            sec = getattr(lf, "sector_group", "") or tax.classify_high_taxon("", f"x@@{getattr(lf, 'taxid', '')}")
            if sec in ("Unknown", "Other_Euk"):
                sec = "Eukaryota (other)"
            leaf_sector[lf.name] = sec
            if not getattr(lf, "display_label", ""):
                lf.add_feature("display_label", _node_clean_label(lf))

    # Deterministic circular sector ordering:
    # Left/Bottom-Left: Viruses -> Archaea -> Bacteria -> Chromalveolata/Amoebozoa
    # Top/Top-Right: Focal clades (e.g. Glaucophyta -> Rhodophyta -> Chlorophyta -> Streptophyta)
    # Right/Bottom-Right: Fungi -> Metazoa -> Other Eukaryota
    focal_clade_order = list(dict.fromkeys(focal_ctx["leaf_clade"].get(lf, "") for lf in focal_ctx["ordered_leaves"]))
    sector_rank = {
        "Viruses": 10,
        "Archaea": 20,
        "Bacteria": 30,
        "Amoebozoa": 40,
        "Eukaryota (other)": 45,
        "Other_Euk": 45,
        "Chromalveolata": 50,
    }
    for idx, fc in enumerate(focal_clade_order):
        sector_rank[fc] = 100 + idx
    sector_rank.setdefault("Fungi", 200)
    sector_rank.setdefault("Metazoa", 210)

    def sort_tree_sectors(node):
        if node.is_leaf():
            return sector_rank.get(leaf_sector.get(node.name, ""), 150)
        child_scores = []
        for c in node.children:
            sc = sort_tree_sectors(c)
            child_scores.append((sc, len(c.get_leaves()), c.name, c))
        child_scores.sort(key=lambda x: (x[0], x[1], x[2]))
        node.children = [x[3] for x in child_scores]
        return sum(x[0] for x in child_scores) / len(child_scores)

    sort_tree_sectors(root)
    tax.calibrate_tree_ages(root, default_root_age=4290.0)
    return root, nodes, leaf_sector


def _draw_s1a_on_ax(ax, tol_root, tol_nodes, leaf_sector, sector_colors, chord_records, focal_ctx, subtitle_note=""):
    """Render Figure S1A (360-deg Circular Tree of Life + Outer Clade Strip + Internal Bezier Chords + Legend)."""
    leaves = [lf.name for lf in tol_root.get_leaves()]
    # Leave a clean 44-deg open wedge centered at -90 deg (6 o'clock bottom) for the line-width legend!
    canvas = PolarTreeCanvas(
        ax,
        tol_root,
        leaf_order=leaves,
        start_deg=-68.0,
        end_deg=248.0,
        r_root=0.14,
        r_tip=0.82,
        use_age=False,
    )

    # 1) Soft pastel clade band behind radial leaf labels (r = 0.825 .. 1.035) + vivid outer arc rim (1.035 .. 1.075)
    step = canvas.span_rad / canvas.n_leaves
    for i, lf in enumerate(leaves):
        sec = leaf_sector.get(lf, "")
        col = sector_colors.get(sec, "#cccccc")
        t1 = canvas.start_rad + i * step
        t2 = t1 + step
        pts_band = arc_points(0.825, t1, t2, n_seg=5) + arc_points(1.035, t2, t1, n_seg=5)
        ax.add_patch(Polygon(pts_band, closed=True, facecolor=col, edgecolor="none", alpha=0.28, zorder=2))

    canvas.draw_colorstrip_ring(
        r_in=1.035,
        r_out=1.082,
        leaf_to_clade=leaf_sector,
        clade_colors=sector_colors,
        label_sectors=False,
        zorder=6,
    )
    # Render tangential sector labels with angular collision repulsion so narrow adjacent clades
    # (e.g., 1-leaf Glaucophyta next to Rhodophyta) never overlap!
    sector_runs = []
    cur_s, s0 = None, 0
    for i, lf in enumerate(leaves):
        sc = leaf_sector.get(lf, "")
        if sc != cur_s:
            if cur_s is not None:
                sector_runs.append((cur_s, s0, i - 1))
            cur_s, s0 = sc, i
    if cur_s is not None:
        sector_runs.append((cur_s, s0, len(leaves) - 1))

    min_auto = max(1, int(canvas.n_leaves * 0.012))
    lbl_items = []
    for sc, i0, i1 in sector_runs:
        if not sc:
            continue
        if (i1 - i0 + 1) < min_auto and sc not in focal_ctx["focal_clade_set"]:
            continue
        mid_t = canvas.start_rad + ((i0 + i1 + 1) / 2.0) * step
        lbl_items.append([sc, mid_t, i1 - i0 + 1])

    # Angular repulsion pass for closely spaced tangential labels
    min_sep_rad = math.radians(13.5)
    for _ in range(6):
        for k in range(len(lbl_items) - 1):
            dt = lbl_items[k + 1][1] - lbl_items[k][1]
            if dt < min_sep_rad:
                push = (min_sep_rad - dt) * 0.52
                w_left = lbl_items[k][2]
                w_right = lbl_items[k + 1][2]
                # Push narrower sector further than wider sector
                if w_left < w_right:
                    lbl_items[k][1] -= push * 1.45
                    lbl_items[k + 1][1] += push * 0.55
                elif w_right < w_left:
                    lbl_items[k][1] -= push * 0.55
                    lbl_items[k + 1][1] += push * 1.45
                else:
                    lbl_items[k][1] -= push
                    lbl_items[k + 1][1] += push

    for sc, adj_t, span_cnt in lbl_items:
        deg = math.degrees(adj_t) % 360.0
        rot = deg - 90.0 + (180.0 if 180.0 < deg < 360.0 else 0.0)
        x, y = polar_to_xy(1.082 + 0.076, adj_t)
        fs = 8.8 if span_cnt <= 2 else 9.6
        ax.text(x, y, sc, rotation=rot, rotation_mode="anchor", ha="center", va="center",
                fontsize=fs, fontweight="bold", color=sector_colors.get(sc, "#222222"), zorder=9)

    # 2) Radial leaf labels inside the translucent band [0.832 .. 1.03]
    leaf_to_txt = {}
    for lf_node in tol_root.get_leaves():
        txt = getattr(lf_node, "display_label", lf_node.name)
        if len(txt) > 26:
            txt = txt[:24] + "."
        leaf_to_txt[lf_node.name] = txt
    lf_fs = max(2.2, min(4.2, 720.0 / max(100, len(leaves))))
    canvas.draw_leaf_labels(r_label=0.834, leaf_to_text=leaf_to_txt, fontsize=lf_fs, italic=True, zorder=5)

    # 3) Tree branches colored by clade/sector
    canvas.draw_tree(leaf_clade_map=leaf_sector, clade_colors=sector_colors, default_color="#555555", lw=0.65, zorder=4)

    # 4) Internal cubic Bezier chords (donor phylum node -> focal evolutionary node)
    chord_items = []
    rec_node_totals = Counter()
    for src_tx, dst_focal_node, cnt, kgd in chord_records:
        src_n = tol_nodes.get(src_tx)
        dst_tx = getattr(dst_focal_node, "taxid", "")
        dst_n = None
        if dst_focal_node.is_leaf() and dst_focal_node.name in canvas.name_to_node:
            dst_n = canvas.name_to_node[dst_focal_node.name]
        elif dst_tx and dst_tx in tol_nodes:
            dst_n = tol_nodes[dst_tx]
        if src_n is not None and dst_n is not None and src_n != dst_n:
            col = ORIGIN_PALETTE.get(kgd, sector_colors.get(kgd, "#3182bd"))
            chord_items.append((src_n, dst_n, cnt, col))
            rec_node_totals[dst_n] += cnt

    canvas.draw_bezier_chords(
        chord_items,
        r_attach=None,
        pull=0.14,
        min_lw=0.45,
        max_lw=5.2,
        alpha=0.56,
        zorder=3,
    )

    # Highlight top recipient internal nodes inside the tree using rectangular bounding-box collision checks
    placed_boxes = []  # list of (cx, cy, half_w, half_h)
    for dst_n, tot in rec_node_totals.most_common(14):
        if dst_n.is_leaf():
            continue
        sn = _node_clean_label(dst_n)
        if not sn or sn in ("root", "Eukaryota", "cellular organisms"):
            continue
        rn, tn = canvas.node_r[dst_n], canvas.node_theta[dst_n]
        x, y = polar_to_xy(rn, tn)
        ax.scatter([x], [y], s=18, color="#222222", edgecolor="white", linewidth=0.5, zorder=8)
        if len(placed_boxes) >= 7:
            continue
        hw = max(0.09, len(sn) * 0.0135)
        hh = 0.046
        # Try candidate offsets around the vertex if direct placement overlaps an existing box
        placed = False
        for dx, dy in ((0.0, 0.036), (0.0, -0.042), (-hw * 0.65, 0.035), (hw * 0.65, -0.038)):
            cx, cy = x + dx, y + dy
            if all(abs(cx - bx) > (hw + bhw) or abs(cy - by) > (hh + bhh) for bx, by, bhw, bhh in placed_boxes):
                placed_boxes.append((cx, cy, hw, hh))
                ax.text(
                    cx, cy, sn,
                    ha="center", va="center", fontsize=6.6, fontweight="bold", color="#111111", zorder=9,
                    bbox={"boxstyle": "round,pad=0.11", "facecolor": "white", "edgecolor": "none", "alpha": 0.78},
                )
                placed = True
                break

    # 5) Bottom-center open-wedge Gene Count line-width legend (exact match to original Fig S1A!)
    if chord_items:
        vmax = max(v for _, _, v, _ in chord_items)
        t_vals = sorted({max(1, int(round(vmax * f))) for f in (0.2, 0.6, 1.0)})
        y_base = -0.84
        for idx, tv in enumerate(t_vals):
            yy = y_base - idx * 0.068
            lw = 0.45 + math.sqrt(tv / max(1.0, vmax)) * (5.2 - 0.45)
            ax.plot([-0.14, -0.02], [yy, yy], color="#222222", lw=lw, solid_capstyle="round", zorder=8)
            ax.text(0.0, yy, f"{tv:,}", va="center", ha="left", fontsize=7.5, color="#222222", zorder=8)
        ax.text(-0.01, y_base - len(t_vals) * 0.068 - 0.02, "Gene Count",
                va="top", ha="center", fontsize=8.2, fontweight="bold", color="#111111", zorder=8)

    if subtitle_note:
        ax.text(0.0, -1.24, subtitle_note, ha="center", va="top", fontsize=7.5, color="#555555")

    canvas.autoscale_limits(max_r=1.28)
    return canvas


def _draw_s1b_rose_pie(ax, counts_dict, split_egt=True, mode_label="strict"):
    """Render Figure S1B: 4-quadrant Nightingale/rose pie (asDonor/asReceptor x EGT/HGT),
    automatically degrading to a 2-sector bidirectional rose pie when split_egt is False.
    """
    ax.set_aspect("equal")
    ax.axis("off")

    d_egt = counts_dict["donor_egt"]
    r_egt = counts_dict["receptor_egt"]
    d_hgt = counts_dict["donor_hgt"]
    r_hgt = counts_dict["receptor_hgt"]
    unres = counts_dict["unresolved_excluded"]
    inter_rec = counts_dict.get("inter_kingdom_receptor", r_egt + r_hgt)
    directed = counts_dict.get("directed", d_egt + r_egt + d_hgt + r_hgt)
    directed_receptor = counts_dict.get("directed_receptor", r_egt + r_hgt)
    directed_donor = counts_dict.get("directed_donor", d_egt + d_hgt)
    undirected = counts_dict.get("undirected", unres)
    polarity_total = directed + undirected

    if split_egt:
        total = max(1, d_egt + r_egt + d_hgt + r_hgt)
        quads = [
            # (label, count, theta1, theta2, hex_color, text_angle_deg)
            ("asReceptor EGT", r_egt, 0.0, 90.0, "#7fb3d5", 45.0),
            ("asDonor EGT", d_egt, 90.0, 180.0, "#d98880", 135.0),
            ("asDonor HGT", d_hgt, 180.0, 270.0, "#f5cba7", 225.0),
            ("asReceptor HGT", r_hgt, 270.0, 360.0, "#a9dfbf", 315.0),
        ]
        max_c = max(1, max(q[1] for q in quads))
        for lbl, cnt, t1, t2, col, mid_deg in quads:
            # Monotonic log-interpolated radius so every quadrant is legible while preserving rank order
            frac = math.log10(cnt + 1) / max(1e-6, math.log10(max_c + 1)) if cnt > 0 else 0.0
            rad = 0.28 + 0.64 * frac if cnt > 0 else 0.14
            w = Wedge((0, 0), rad, t1, t2, facecolor=col, edgecolor="white", linewidth=1.0, alpha=0.92, zorder=3)
            ax.add_patch(w)
            pct = 100.0 * cnt / total if (d_egt + r_egt + d_hgt + r_hgt) > 0 else 0.0
            r_txt = max(0.36, rad * 0.60)
            tx, ty = polar_to_xy(r_txt, math.radians(mid_deg))
            ax.text(
                tx, ty,
                f"{lbl}\n{cnt:,}\n({pct:.2f}%)",
                ha="center", va="center", fontsize=7.2, fontweight="bold", color="#1b1b1b", zorder=6,
            )

        # Crosshair axes matching original Figure S1B
        ax.plot([-1.02, 1.02], [0, 0], color="#333333", lw=0.9, zorder=5)
        ax.plot([0, 0], [-1.02, 1.02], color="#333333", lw=0.9, zorder=5)
        ax.text(-0.52, 0.98, "asDonor", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#222222")
        ax.text(0.52, 0.98, "asReceptor", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#222222")
        ax.text(1.03, 0.12, "EGT", ha="left", va="bottom", fontsize=8.8, fontweight="bold", color="#222222")
        ax.text(1.03, -0.12, "HGT", ha="left", va="top", fontsize=8.8, fontweight="bold", color="#222222")
    else:
        d_tot = d_egt + d_hgt
        r_tot = r_egt + r_hgt
        total = max(1, d_tot + r_tot)
        max_c = max(1, d_tot, r_tot)
        for lbl, cnt, t1, t2, col, mid_deg in [
            ("asDonor HGT", d_tot, 90.0, 270.0, "#f5cba7", 180.0),
            ("asReceptor HGT", r_tot, -90.0, 90.0, "#7fb3d5", 0.0),
        ]:
            frac = math.log10(cnt + 1) / max(1e-6, math.log10(max_c + 1)) if cnt > 0 else 0.0
            rad = 0.30 + 0.62 * frac if cnt > 0 else 0.15
            ax.add_patch(Wedge((0, 0), rad, t1, t2, facecolor=col, edgecolor="white", lw=1.0, alpha=0.92, zorder=3))
            pct = 100.0 * cnt / total if (d_tot + r_tot) > 0 else 0.0
            tx, ty = polar_to_xy(max(0.36, rad * 0.55), math.radians(mid_deg))
            ax.text(tx, ty, f"{lbl}\n{cnt:,}\n({pct:.2f}%)", ha="center", va="center",
                    fontsize=7.8, fontweight="bold", color="#1b1b1b", zorder=6)
        ax.plot([0, 0], [-1.02, 1.02], color="#333333", lw=0.9, zorder=5)

    if polarity_total > 0:
        sub = (
            f"Directed {directed:,} ({100.0 * directed / polarity_total:.2f}%) = "
            f"{directed_receptor:,} asReceptor + {directed_donor:,} asDonor   |   "
            f"Undirected {undirected:,} ({100.0 * undirected / polarity_total:.2f}%)   |   "
            f"Mode: {mode_label} | {inter_rec:,} inter-kingdom asReceptor"
        )
    else:
        sub = f"Mode: {mode_label} | {inter_rec:,} inter-kingdom asReceptor | {unres:,} unresolved excluded"
    ax.text(0.0, -1.18, sub, ha="center", va="top", fontsize=6.6, color="#222222", fontweight="bold")
    ax.set_xlim(-1.18, 1.28)
    ax.set_ylim(-1.26, 1.14)


def _draw_s1c_kingdom_bars(ax, node_kingdom_counts, focal_tree):
    """Render Figure S1C: Stacked horizontal bars of external donor kingdoms across key receptor nodes."""
    if not node_kingdom_counts:
        ax.text(0.5, 0.5, "No external-donor receptor HGT records", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return

    # Select top evolutionary nodes (preferring internal nodes with >=2 leaves, up to 13 key nodes)
    # and order them phylogenetically from root/basal clades to crown clades (matching original Fig S1C)
    phylo_order = {}
    if focal_tree is not None:
        for idx, n in enumerate(focal_tree.traverse("preorder")):
            phylo_order[n] = idx

    internal_cands = [(n, c) for n, c in node_kingdom_counts.items() if not n.is_leaf() and sum(c.values()) > 0]
    if len(internal_cands) < 6:
        internal_cands = [(n, c) for n, c in node_kingdom_counts.items() if sum(c.values()) > 0]

    top_nodes = sorted(internal_cands, key=lambda kv: (-sum(kv[1].values()), phylo_order.get(kv[0], 9999)))[:13]
    # Sort selected nodes in phylogenetic order top-to-bottom
    top_nodes.sort(key=lambda kv: phylo_order.get(kv[0], 9999))

    # Active external kingdoms
    present_kgds = [
        k for k in ("Archaea", "Bacteria", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Viruses", "Other_Euk")
        if any(c.get(k, 0) > 0 for _, c in top_nodes)
    ]
    if not present_kgds:
        present_kgds = ["Bacteria", "Chromalveolata", "Fungi", "Metazoa"]

    y_pos = np.arange(len(top_nodes))
    node_labels = [_node_clean_label(n) for n, _ in top_nodes]
    left = np.zeros(len(top_nodes), dtype=float)

    for kgd in present_kgds:
        vals = np.array([float(c.get(kgd, 0)) for _, c in top_nodes])
        col = ORIGIN_PALETTE.get(kgd, "#999999")
        disp_k = "Chromalveolate" if kgd == "Chromalveolata" else ("Other Eukaryota" if kgd == "Other_Euk" else kgd)
        ax.barh(y_pos, vals, left=left, height=0.66, color=col, edgecolor="white", linewidth=0.35, alpha=0.90, label=disp_k, zorder=3)
        left += vals

    max_x = max(1.0, float(left.max()))
    for yi, tot in enumerate(left):
        if tot > 0:
            ax.text(tot + max_x * 0.015, yi, f"{int(tot):,}", va="center", ha="left", fontsize=6.8, color="#333333")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(node_labels, fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max_x * 1.14)
    ax.set_xlabel("Gene Count (External Donor Kingdoms)", fontsize=8.5, fontweight="bold")
    ax.grid(axis="x", linestyle="--", linewidth=0.4, color="#dddddd", zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        ncol=min(4, max(2, len(present_kgds))),
        frameon=False,
        fontsize=7.3,
        handlelength=1.1,
        columnspacing=1.0,
    )


CONN_UNIVERSAL_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>__TITLE__</title>
__ECHARTS_JS__
__JSPDF_JS__
<style>
  body { font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 20px 30px 44px; background: #ffffff; color: #222; }
  h1 { font-size: 17px; margin-bottom: 4px; }
  .sub { font-size: 12px; color: #666; margin-bottom: 14px; }
  .card { border: 1px solid #e4e7ec; border-radius: 8px; padding: 14px 16px; margin-bottom: 18px; box-shadow: 0 1px 3px rgba(0,0,0,0.03); }
  .ptitle { font-size: 13.5px; font-weight: 700; margin-bottom: 8px; display: flex; justify-content: space-between; align-items: center; }
  .toolbar button { font-size: 11px; padding: 3px 9px; border: 1px solid #cbd5e1; border-radius: 4px; background: #f8fafc; cursor: pointer; margin-left: 4px; }
  .toolbar button:hover { background: #e2e8f0; }
  #chartA { width: 100%; height: 760px; }
  .row { display: flex; gap: 20px; flex-wrap: wrap; }
  .colB { flex: 0 0 38%; min-width: 340px; }
  .colC { flex: 1 1 56%; min-width: 420px; }
  #chartB { width: 100%; height: 420px; }
  #chartC { width: 100%; height: 420px; }
</style>
</head>
<body>
<h1>__TITLE__</h1>
<div class="sub">__SUBTITLE__</div>

<div class="card">
  <div class="ptitle">
    <span>A. Donor Phylum &rarr; Focal Evolutionary Node Gene Flow (Circular Chord Network)</span>
    <span class="toolbar"><button onclick="dlChart(chartA,'Figure_S1A')">Export PNG</button><button onclick="dlPdf(chartA,'Figure_S1A')">Export PDF</button></span>
  </div>
  <div id="chartA"></div>
</div>

<div class="row">
  <div class="card colB">
    <div class="ptitle">
      <span>B. Directionality &amp; EGT / HGT Proportions</span>
      <span class="toolbar"><button onclick="dlChart(chartB,'Figure_S1B')">PNG</button><button onclick="dlPdf(chartB,'Figure_S1B')">PDF</button></span>
    </div>
    <div id="chartB"></div>
  </div>
  <div class="card colC">
    <div class="ptitle">
      <span>C. External Donor Kingdoms across Key Evolutionary Nodes</span>
      <span class="toolbar"><button onclick="dlChart(chartC,'Figure_S1C')">PNG</button><button onclick="dlPdf(chartC,'Figure_S1C')">PDF</button></span>
    </div>
    <div id="chartC"></div>
  </div>
</div>

<script>
const DATA = __DATA__;

function dlChart(ch, name) {
  const a = document.createElement('a');
  a.href = ch.getDataURL({ type: 'png', pixelRatio: 2, backgroundColor: '#fff' });
  a.download = name + '.png';
  a.click();
}
function dlPdf(ch, name) {
  if (!window.jspdf) { alert('jsPDF not loaded'); return; }
  const w = ch.getWidth(), h = ch.getHeight();
  const { jsPDF } = window.jspdf;
  const doc = new jsPDF({ orientation: w > h ? 'landscape' : 'portrait', unit: 'px', format: [w, h] });
  doc.addImage(ch.getDataURL({ type: 'png', pixelRatio: 2, backgroundColor: '#fff' }), 'PNG', 0, 0, w, h);
  doc.save(name + '.pdf');
}

const chartA = echarts.init(document.getElementById('chartA'));
chartA.setOption({
  tooltip: {
    formatter: p => p.dataType === 'edge'
      ? (p.data.source + ' &rarr; ' + p.data.target + '<br/><b>' + p.data.value.toLocaleString() + '</b> genes')
      : ('<b>' + p.name + '</b> (' + (p.data.categoryName || '') + ')')
  },
  legend: { top: 4, data: DATA.categories.map(c => c.name), textStyle: { fontSize: 11 } },
  series: [{
    type: 'graph',
    layout: 'circular',
    circular: { rotateLabel: true },
    roam: true,
    categories: DATA.categories,
    data: DATA.nodes,
    links: DATA.links,
    label: { show: true, position: 'right', fontSize: 9.5 },
    lineStyle: { curveness: 0.32, opacity: 0.62 },
    emphasis: { focus: 'adjacency', lineStyle: { width: 6, opacity: 0.95 } }
  }]
});

const chartB = echarts.init(document.getElementById('chartB'));
chartB.setOption({
  tooltip: { formatter: p => p.name + '<br/><b>' + p.value.toLocaleString() + '</b> (' + p.percent + '%)' },
  legend: { bottom: 4, textStyle: { fontSize: 11 } },
  series: [{
    type: 'pie',
    roseType: 'area',
    radius: ['18%', '68%'],
    center: ['50%', '46%'],
    data: DATA.pieData,
    label: { formatter: '{b}\n{c} ({d}%)', fontSize: 11 }
  }]
});

const chartC = echarts.init(document.getElementById('chartC'));
chartC.setOption({
  tooltip: { trigger: 'axis', axisPointer: { type: 'shadow' } },
  legend: { bottom: 2, textStyle: { fontSize: 11 } },
  grid: { left: 135, right: 32, top: 18, bottom: 52 },
  xAxis: { type: 'value', name: 'Gene Count' },
  yAxis: { type: 'category', inverse: true, data: DATA.barNodes, axisLabel: { fontWeight: 'bold', fontSize: 11 } },
  series: DATA.barSeries
});

window.addEventListener('resize', () => { chartA.resize(); chartB.resize(); chartC.resize(); });
</script>
</body>
</html>
"""


def run_skill_connection(
    ds,
    tax,
    outdir,
    egt_mode="auto",
    receptor_mode="strict",
    echarts_js=DEFAULT_ECHARTS_JS,
    jspdf_js=DEFAULT_JSPDF_JS,
):
    """Reproduce Figure S1A-C (Circular Tree of Life + Chords, EGT/HGT Rose Pie,
    Node Donor-Kingdom Stacked Bars), interactive connection.html, summary TSV,
    and Track A iTOL v6 bundle (`<outdir>/itol_connection/`).
    """
    apply_pub_style()
    outdir = os.path.abspath(outdir)
    os.makedirs(outdir, exist_ok=True)

    focal_ctx = _build_focal_context(ds, tax, egt_mode=egt_mode)
    split_egt = focal_ctx["split_egt"]
    active_egt = focal_ctx["active_egt"]
    infer_unres = (receptor_mode == "inclusive")

    # 1) Tally statistics across all records
    rec_egt = rec_hgt = don_egt = don_hgt = unres_excl = unres_incl_added = 0
    inter_rec_count = intra_rec_count = 0
    observed_donor_phyla = Counter()           # (phylum_name, phylum_tx, kgd) -> count
    chord_counter = Counter()                  # (phylum_name, phylum_tx, kgd, focal_node_obj) -> count
    node_kingdom_counts = defaultdict(Counter) # focal_node_obj -> {kgd: count}

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            is_inferred = False
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif infer_unres and r.get("msmh_out") and not _is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
                is_inferred = True
                unres_incl_added += 1
            else:
                unres_excl += 1
                continue

            if eff_role == "asReceptor":
                d_str = r.get("donor_node", "")
                m_out = r.get("msmh_out", "")
                is_egt = tax.node_is_egt(d_str, m_out, active_egt) if split_egt else False
                if is_egt:
                    rec_egt += 1
                else:
                    rec_hgt += 1

                if not _is_partner_focal(tax, focal_ctx, d_str, m_out):
                    inter_rec_count += 1
                    f_node = _map_focal_node("" if is_inferred else r.get("receptor_node", ""), r, focal_ctx, tax)
                    p_nm, p_tx, kgd = _resolve_partner_phylum_smart(tax, d_str, m_out)
                    if kgd == "Unknown":
                        kgd = "Other_Euk"
                    if f_node is not None:
                        node_kingdom_counts[f_node][kgd] += 1
                    if p_tx and p_tx in tax.parent_of and f_node is not None:
                        observed_donor_phyla[(p_nm, p_tx, kgd)] += 1
                        chord_counter[(p_nm, p_tx, kgd, f_node)] += 1
                else:
                    intra_rec_count += 1

            elif eff_role == "asDonor":
                p_node_str, p_mmsh = _resolve_donor_partner_for_asdonor(r, tax, focal_ctx)
                is_egt = tax.node_is_egt(p_node_str, p_mmsh, active_egt) if split_egt else False
                if is_egt:
                    don_egt += 1
                else:
                    don_hgt += 1

    # 2) Build universal Tree of Life & sector palette
    tol_root, tol_nodes, leaf_sector = _build_tree_of_life(tax, focal_ctx, observed_donor_phyla)
    sector_colors = dict(ORIGIN_PALETTE)
    for cl, col in focal_ctx["clade_colors"].items():
        sector_colors[cl] = col

    # Convert chord_counter into sorted chord_records (keep chords >= 1; cap minor noise only if > 220 chords)
    raw_chords = [
        (p_tx, f_node, cnt, kgd, p_nm)
        for (p_nm, p_tx, kgd, f_node), cnt in chord_counter.most_common()
    ]
    if len(raw_chords) > 220:
        raw_chords = raw_chords[:220]
    chord_records = [(p_tx, f_node, cnt, kgd) for p_tx, f_node, cnt, kgd, _ in raw_chords]

    directed_total = don_egt + rec_egt + don_hgt + rec_hgt
    directed_receptor = rec_egt + rec_hgt
    directed_donor = don_egt + don_hgt
    counts_dict = {
        "donor_egt": don_egt,
        "receptor_egt": rec_egt,
        "donor_hgt": don_hgt,
        "receptor_hgt": rec_hgt,
        "unresolved_excluded": unres_excl,
        "unresolved_inclusive_added": unres_incl_added,
        "inter_kingdom_receptor": inter_rec_count,
        "intra_focal_receptor": intra_rec_count,
        "directed": directed_total,
        "directed_receptor": directed_receptor,
        "directed_donor": directed_donor,
        "undirected": unres_excl,
    }

    sub_note = (
        f"{len(ds.species_list)} {focal_ctx['focal_lca_name']} genomes ({receptor_mode} mode: "
        f"{inter_rec_count:,} inter-kingdom chords across {len(observed_donor_phyla)} donor phyla; "
        f"{unres_excl:,} unresolved candidates excluded)"
    )

    # 3) Track B Figure 1: Standalone Figure_S1A_Circular_Chord.{pdf,svg,png}
    fig_a, ax_a = plt.subplots(figsize=(11.5, 11.5))
    _draw_s1a_on_ax(ax_a, tol_root, tol_nodes, leaf_sector, sector_colors, chord_records, focal_ctx, subtitle_note=sub_note)
    ax_a.text(-1.22, 1.20, "A", fontsize=16, fontweight="bold", ha="left", va="top")
    s1a_paths = save_pub_figure(fig_a, os.path.join(outdir, "Figure_S1A_Circular_Chord"), dpi=300)

    # 4) Track B Figure 2: Figure_S1_Composite.{pdf,svg,png} (Top S1A + Bottom-Left S1B + Bottom-Right S1C)
    fig_comp = plt.figure(figsize=(13.2, 16.2))
    gs = fig_comp.add_gridspec(2, 2, height_ratios=[2.35, 1.0], width_ratios=[1.0, 1.32], hspace=0.10, wspace=0.22)
    ax_top = fig_comp.add_subplot(gs[0, :])
    ax_bl = fig_comp.add_subplot(gs[1, 0])
    ax_br = fig_comp.add_subplot(gs[1, 1])

    _draw_s1a_on_ax(ax_top, tol_root, tol_nodes, leaf_sector, sector_colors, chord_records, focal_ctx, subtitle_note=sub_note)
    ax_top.text(-1.24, 1.21, "A", fontsize=16, fontweight="bold", ha="left", va="top")

    _draw_s1b_rose_pie(ax_bl, counts_dict, split_egt=split_egt, mode_label=receptor_mode)
    ax_bl.text(-1.16, 1.12, "B", fontsize=15, fontweight="bold", ha="left", va="top")

    _draw_s1c_kingdom_bars(ax_br, node_kingdom_counts, focal_ctx["focal_tree"])
    ax_br.text(-0.18, 1.06, "C", fontsize=15, fontweight="bold", ha="left", va="top", transform=ax_br.transAxes)

    comp_paths = save_pub_figure(fig_comp, os.path.join(outdir, "Figure_S1_Composite"), dpi=300)

    # 5) Source data TSV: connection_summary.tsv
    summary_tsv = os.path.join(outdir, "connection_summary.tsv")
    with open(summary_tsv, "w", encoding="utf-8") as wf:
        wf.write("section\tsource_or_metric\ttarget_or_group\tkingdom\tgene_count\n")
        for k, v in counts_dict.items():
            wf.write(f"panelB_overview\t{k}\t{receptor_mode}\tall\t{v}\n")
        for (p_nm, p_tx, kgd, f_node), cnt in chord_counter.most_common():
            wf.write(f"panelA_chord\t{p_nm} (taxid:{p_tx})\t{_node_clean_label(f_node)}\t{kgd}\t{cnt}\n")
        for f_node, kdict in sorted(node_kingdom_counts.items(), key=lambda kv: -sum(kv[1].values())):
            nd_nm = _node_clean_label(f_node)
            for kgd, cnt in kdict.most_common():
                wf.write(f"panelC_node_kingdom\t{nd_nm}\t{kgd}\t{kgd}\t{cnt}\n")

    # 6) Standalone interactive offline HTML: connection.html
    html_path = os.path.join(outdir, "connection.html")
    cat_names = list(dict.fromkeys(
        ["Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Viruses", focal_ctx["focal_lca_name"]]
    ))
    cat_idx = {nm: i for i, nm in enumerate(cat_names)}
    categories_json = [
        {"name": nm, "itemStyle": {"color": KINGDOM_COLORS.get(nm, focal_ctx["clade_colors"].get(nm, "#2ca25f"))}}
        for nm in cat_names
    ]

    graph_nodes_map = {}
    graph_links = []
    vmax_c = max([c for _, _, c, _, _ in raw_chords], default=1)
    for p_tx, f_node, cnt, kgd, p_nm in raw_chords:
        s_name = f"{p_nm}"
        t_name = f"{_node_clean_label(f_node)} (recipient)" if s_name == _node_clean_label(f_node) else _node_clean_label(f_node)
        if s_name not in graph_nodes_map:
            c_name = kgd if kgd in cat_idx else "Bacteria"
            graph_nodes_map[s_name] = {
                "name": s_name, "category": cat_idx[c_name], "categoryName": c_name,
                "symbolSize": 10, "value": 0,
            }
        if t_name not in graph_nodes_map:
            fc = focal_ctx["focal_lca_name"]
            graph_nodes_map[t_name] = {
                "name": t_name, "category": cat_idx[fc], "categoryName": fc,
                "symbolSize": 14, "value": 0,
            }
        graph_nodes_map[s_name]["value"] += cnt
        graph_nodes_map[t_name]["value"] += cnt
        graph_links.append({
            "source": s_name,
            "target": t_name,
            "value": cnt,
            "lineStyle": {
                "color": KINGDOM_COLORS.get(kgd, "#3b82bd"),
                "width": round(0.8 + math.sqrt(cnt / vmax_c) * 7.5, 2),
            },
        })
    for nd in graph_nodes_map.values():
        nd["symbolSize"] = round(8 + math.log10(nd["value"] + 1) * 7.5, 1)

    if split_egt:
        pie_json = [
            {"name": "asReceptor EGT", "value": rec_egt, "itemStyle": {"color": "#7fb3d5"}},
            {"name": "asReceptor HGT", "value": rec_hgt, "itemStyle": {"color": "#a9dfbf"}},
            {"name": "asDonor EGT", "value": don_egt, "itemStyle": {"color": "#d98880"}},
            {"name": "asDonor HGT", "value": don_hgt, "itemStyle": {"color": "#f5cba7"}},
        ]
    else:
        pie_json = [
            {"name": "asReceptor HGT", "value": rec_egt + rec_hgt, "itemStyle": {"color": "#7fb3d5"}},
            {"name": "asDonor HGT", "value": don_egt + don_hgt, "itemStyle": {"color": "#f5cba7"}},
        ]

    top_bar_nodes = sorted(
        [(n, c) for n, c in node_kingdom_counts.items() if sum(c.values()) > 0],
        key=lambda kv: -sum(kv[1].values()),
    )[:14]
    bar_kgds = [
        k for k in ("Bacteria", "Chromalveolata", "Fungi", "Metazoa", "Archaea", "Amoebozoa", "Viruses", "Other_Euk")
        if any(c.get(k, 0) > 0 for _, c in top_bar_nodes)
    ]
    bar_series = [
        {
            "name": k,
            "type": "bar",
            "stack": "total",
            "itemStyle": {"color": KINGDOM_COLORS.get(k, "#999")},
            "data": [int(c.get(k, 0)) for _, c in top_bar_nodes],
        }
        for k in bar_kgds
    ]

    ec_code = open(echarts_js, encoding="utf-8").read() if (echarts_js and os.path.isfile(echarts_js)) else ""
    pdf_code = open(jspdf_js, encoding="utf-8").read() if (jspdf_js and os.path.isfile(jspdf_js)) else ""
    html_title = f"HGT Gene Flow across the Tree of Life ({len(ds.species_list)} {focal_ctx['focal_lca_name']} Species — {receptor_mode} mode)"
    html_str = (
        CONN_UNIVERSAL_HTML
        .replace("__TITLE__", html_title)
        .replace("__SUBTITLE__", sub_note)
        .replace("__ECHARTS_JS__", f"<script>\n{ec_code}\n</script>" if ec_code else "")
        .replace("__JSPDF_JS__", f"<script>\n{pdf_code}\n</script>" if pdf_code else "")
        .replace("__DATA__", json.dumps({
            "categories": categories_json,
            "nodes": list(graph_nodes_map.values()),
            "links": graph_links,
            "pieData": pie_json,
            "barNodes": [_node_clean_label(n) for n, _ in top_bar_nodes],
            "barSeries": bar_series,
        }, ensure_ascii=False))
    )
    with open(html_path, "w", encoding="utf-8") as hf:
        hf.write(html_str)

    # 7) Track A: Native iTOL v6 Bundle (<outdir>/itol_connection/)
    itol_dir = os.path.join(outdir, "itol_connection")
    nwk_str, orig_to_id, id_to_label = _export_itol_clean_tree(tol_root, id_prefix="TOL")
    builder = ITOLBundleBuilder(itol_dir, "connection", tree_newick_str=nwk_str)
    builder.add_labels(id_to_label)

    # COLORSTRIP & TREE_COLORS
    strip_map = {}
    tree_color_entries = []
    for lf in tol_root.get_leaves():
        nid = orig_to_id[lf]
        sec = leaf_sector.get(lf.name, "")
        col = sector_colors.get(sec, "#cccccc")
        strip_map[nid] = (col, sec)
        tree_color_entries.append(("branch", nid, col, "normal", "1.2"))
    builder.add_tree_colors(tree_color_entries)
    builder.add_colorstrip("Taxonomic_Supergroups", "#3b82bd", strip_map, strip_width=28, margin=6)

    # DATASET_CONNECTION
    itol_conns = []
    conn_legend = {}
    for p_tx, f_node, cnt, kgd, p_nm in raw_chords:
        src_n = tol_nodes.get(p_tx)
        dst_tx = getattr(f_node, "taxid", "")
        dst_n = tol_nodes.get(dst_tx) if not f_node.is_leaf() else next(
            (lf for lf in tol_root.get_leaves() if lf.name == f_node.name), None
        )
        if src_n in orig_to_id and dst_n in orig_to_id and orig_to_id[src_n] != orig_to_id[dst_n]:
            col = KINGDOM_COLORS.get(kgd, "#3b82bd")
            lw = 0.8 + math.sqrt(cnt / max(1.0, vmax_c)) * 9.2
            lbl = f"{p_nm} -> {_node_clean_label(f_node)} ({cnt})"
            itol_conns.append((orig_to_id[src_n], orig_to_id[dst_n], lw, col, "normal", lbl))
            conn_legend.setdefault(kgd, col)

    builder.add_connections("Donor_to_Receptor_Gene_Flow", itol_conns, legend_map=conn_legend, center_curves=1)
    zip_path, push_py = builder.finalize()

    return {
        "mode": receptor_mode,
        "counts": counts_dict,
        "donor_phyla_count": len(observed_donor_phyla),
        "chord_count": len(raw_chords),
        "figure_s1a": s1a_paths,
        "figure_s1_composite": comp_paths,
        "html": html_path,
        "summary_tsv": summary_tsv,
        "itol_zip": zip_path,
        "itol_push_script": push_py,
    }


# ===========================================================================
# 2. Skill: nodepie (Reproduces Figures S2, S3, S4, S5 + Track A iTOL Bundles)
# ===========================================================================

def _render_single_nodepie_figure(
    tag,
    title_text,
    subtitle_text,
    focal_ctx,
    node_to_counts,
    outdir,
):
    """Render one publication-grade Rectangular Species Tree + Scaled Physical-Circle Node Pies
    AND export its matching Track A iTOL DATASET_PIECHART + TREE_COLORS bundle + node TSV.
    """
    focal_tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_leaves = len(leaves)

    # Determine active origin categories in canonical order
    active_cats = [
        c for c in EXTERNAL_KINGDOM_ORDER
        if any(d.get(c, 0) > 0 for d in node_to_counts.values())
    ]
    if not active_cats:
        active_cats = ["Bacteria", "Chromalveolata", "Fungi", "Metazoa"]
    cat_colors = {c: ORIGIN_PALETTE.get(c, "#888888") for c in active_cats}

    # Leaf display text with NCBI taxid suffix matching original Figures S2-S5
    leaf_txt = {}
    for lf in leaves:
        tx = focal_ctx["sp_to_taxid"].get(lf, "")
        disp = focal_ctx["leaf_display"].get(lf, lf)
        leaf_txt[lf] = f"{disp} - {tx}" if tx else disp

    fig_h = max(11.5, n_leaves * 0.168)
    fig = plt.figure(figsize=(12.2, fig_h))
    ax = fig.add_axes([0.05, 0.04, 0.88, 0.90])

    rcanvas = RectTreeCanvas(ax, focal_tree, leaf_order=leaves, use_age=False)
    rcanvas.draw_tree(
        leaf_clade_map=focal_ctx["leaf_clade"],
        clade_colors=focal_ctx["clade_colors"],
        default_color="#555555",
        lw=0.85,
        zorder=3,
    )
    rcanvas.draw_leaf_backgrounds_and_labels(
        leaf_to_text=leaf_txt,
        leaf_to_clade=focal_ctx["leaf_clade"],
        clade_colors=focal_ctx["clade_colors"],
        box_width_frac=0.44,
        fontsize=6.3,
        bg_alpha=0.62,
        zorder=2,
    )
    # Give modest left margin for root-adjacent pie labels so nothing clips
    x_min, x_max = ax.get_xlim()
    ax.set_xlim(-rcanvas.max_x * 0.14, x_max)

    fig.suptitle(title_text, fontsize=11.5, fontweight="bold", y=0.968)
    fig.text(0.5, 0.950, subtitle_text, ha="center", va="top", fontsize=8.5, color="#555555")

    # Place Origin Kingdom Legend & Clade Range Legend in the open bottom-left corner of the ladderized tree
    tot_by_cat = Counter()
    for d in node_to_counts.values():
        tot_by_cat.update(d)

    origin_handles = [
        Patch(
            facecolor=cat_colors[c],
            edgecolor="white",
            linewidth=0.4,
            label=f"{'Chromalveolate' if c == 'Chromalveolata' else c} (n={tot_by_cat[c]:,})",
        )
        for c in active_cats
    ]
    clade_handles = [
        Patch(facecolor=col, edgecolor="none", alpha=0.68, label=cl)
        for cl, col in focal_ctx["clade_colors"].items()
    ]

    leg1 = ax.legend(
        handles=origin_handles,
        title="Partner Taxonomic Origin",
        loc="lower left",
        bbox_to_anchor=(0.01, 0.01),
        frameon=True,
        facecolor="white",
        edgecolor="#dddddd",
        fontsize=7.2,
        title_fontsize=7.8,
    )
    leg1.set_zorder(15)
    ax.add_artist(leg1)

    leg2 = ax.legend(
        handles=clade_handles,
        title="Focal Clades",
        loc="lower left",
        bbox_to_anchor=(0.01, 0.02 + 0.021 * (len(origin_handles) + 2)),
        frameon=True,
        facecolor="white",
        edgecolor="#dddddd",
        fontsize=7.0,
        title_fontsize=7.6,
    )
    leg2.set_zorder(15)

    # IMPORTANT: Draw physical-circle node pies AFTER all axes limits/titles/legends are finalized!
    # Pass label_min_total=10**9 to suppress naive centered labels that could slip behind adjacent child pie_axes,
    # then render collision-free labels on a top-level overlay axes (zorder=25, above all pie_axes)!
    max_node_tot = max((sum(d.values()) for d in node_to_counts.values()), default=0)
    lbl_thresh = 1 if max_node_tot <= 30 else (3 if max_node_tot <= 150 else 8)
    rcanvas.draw_node_pies(
        fig,
        node_to_counts=node_to_counts,
        categories=active_cats,
        cat_colors=cat_colors,
        min_radius_in=0.055,
        max_radius_in=0.22,
        label_min_total=10**9,
        fontsize=6.1,
    )

    # Render crisp node labels on a transparent figure-level overlay ABOVE all inset pie axes
    ov_ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], facecolor="none", zorder=25)
    ov_ax.set_xlim(0.0, 1.0)
    ov_ax.set_ylim(0.0, 1.0)
    ov_ax.axis("off")

    fig_w_in, fig_h_in = fig.get_size_inches()
    pie_nodes = {n: sum(d.values()) for n, d in node_to_counts.items() if sum(d.values()) > 0}
    pie_fig_pos = {}
    for n, tot in pie_nodes.items():
        if n not in rcanvas.node_x:
            continue
        xd, yd = rcanvas.node_x[n], rcanvas.node_y[n]
        fx, fy = fig.transFigure.inverted().transform(ax.transData.transform((xd, yd)))
        scale = math.log10(tot + 1) / max(1e-6, math.log10(max(1, max_node_tot) + 1))
        r_in = 0.055 + scale * (0.22 - 0.055)
        pie_fig_pos[n] = (fx, fy, r_in / fig_w_in, r_in / fig_h_in)

    placed_lbl_boxes = []
    for n, tot in sorted(pie_nodes.items(), key=lambda kv: -kv[1]):
        if tot < lbl_thresh or n not in pie_fig_pos:
            continue
        fx, fy, rx, ry = pie_fig_pos[n]
        sn = _node_clean_label(n)
        show_name = sn and not sn.isdigit() and len(n.get_leaves()) >= 3
        lbl = f"{sn}\nn={tot:,}" if show_name else f"n={tot:,}"
        hw = max(0.022, len(sn if show_name else f"n={tot:,}") * 0.0034)
        hh = 0.011 if show_name else 0.0065

        # Detect if another pie sits immediately to the lower-right (staircase topology)
        has_lr_neighbor = any(
            m is not n and (0.0 < (mx - fx) < 0.075) and (-0.045 < (my - fy) < 0.015)
            for m, (mx, my, _, _) in pie_fig_pos.items()
        )
        candidates = (
            [(fx - rx - hw * 0.88, fy - ry * 0.55), (fx, fy - ry - hh - 0.003), (fx - rx - hw * 0.92, fy + ry * 0.45)]
            if has_lr_neighbor
            else [(fx, fy - ry - hh - 0.003), (fx - rx - hw * 0.88, fy - ry * 0.45), (fx, fy + ry + hh + 0.003)]
        )
        for cx, cy in candidates:
            # Avoid colliding with other pies or already placed label boxes
            hit_pie = any(
                m is not n and abs(cx - mx) < (hw + mrx * 0.92) and abs(cy - my) < (hh + mry * 0.92)
                for m, (mx, my, mrx, mry) in pie_fig_pos.items()
            )
            hit_lbl = any(
                abs(cx - bx) < (hw + bhw) and abs(cy - by) < (hh + bhh)
                for bx, by, bhw, bhh in placed_lbl_boxes
            )
            if not hit_pie and not hit_lbl:
                placed_lbl_boxes.append((cx, cy, hw, hh))
                ov_ax.text(
                    cx, cy, lbl,
                    ha="center", va="center", fontsize=6.0, fontweight="bold", color="#1a1a1a",
                    bbox={"boxstyle": "round,pad=0.10", "facecolor": "white", "edgecolor": "none", "alpha": 0.80},
                )
                break

    fig_paths = save_pub_figure(fig, os.path.join(outdir, tag), dpi=300)

    # Save node counts TSV
    tsv_path = os.path.join(outdir, f"{tag}_node_counts.tsv")
    with open(tsv_path, "w", encoding="utf-8") as wf:
        wf.write("node_name\ttaxid\tis_leaf\tn_species_descendants\ttotal_genes\t" + "\t".join(active_cats) + "\n")
        for n, d in sorted(node_to_counts.items(), key=lambda kv: -sum(kv[1].values())):
            tot = sum(d.values())
            if tot <= 0:
                continue
            wf.write(
                f"{_node_clean_label(n)}\t{getattr(n, 'taxid', '')}\t{int(n.is_leaf())}\t"
                f"{len(n.get_leaves())}\t{tot}\t"
                + "\t".join(str(d.get(c, 0)) for c in active_cats)
                + "\n"
            )

    # Track A: Native iTOL DATASET_PIECHART + TREE_COLORS bundle
    itol_sub = os.path.join(outdir, f"itol_{tag}")
    for lf_node in focal_tree.get_leaves():
        lf_node.add_feature("display_label", focal_ctx["leaf_display"].get(lf_node.name, lf_node.name))
    nwk_str, orig_to_id, id_to_label = _export_itol_clean_tree(focal_tree, id_prefix="NP")
    builder = ITOLBundleBuilder(itol_sub, tag, tree_newick_str=nwk_str)
    builder.add_labels(id_to_label)

    tc_entries = []
    for lf_node in focal_tree.get_leaves():
        nid = orig_to_id[lf_node]
        cl = focal_ctx["leaf_clade"].get(lf_node.name, "")
        col = focal_ctx["clade_colors"].get(cl, "#cccccc")
        tc_entries.append(("range", nid, col, cl))
        tc_entries.append(("branch", nid, col, "normal", "1.5"))
    builder.add_tree_colors(tc_entries)

    pie_data = {}
    max_tot = max(1, max_node_tot)
    for n, d in node_to_counts.items():
        tot = sum(d.values())
        if tot <= 0 or n not in orig_to_id:
            continue
        rad = 8.0 + (math.log10(tot + 1) / max(1e-6, math.log10(max_tot + 1))) * 28.0
        vals = [d.get(c, 0) for c in active_cats]
        # position = -1 places pie directly on internal/leaf node in iTOL v6
        pie_data[orig_to_id[n]] = (-1, rad, vals)

    builder.add_piechart(
        tag,
        field_labels=active_cats,
        field_colors=[cat_colors[c] for c in active_cats],
        node_to_radius_vals=pie_data,
    )
    zip_p, push_p = builder.finalize()

    return {
        "tag": tag,
        "total_mapped_genes": int(sum(sum(d.values()) for d in node_to_counts.values())),
        "nodes_with_pies": int(sum(1 for d in node_to_counts.values() if sum(d.values()) > 0)),
        "figures": fig_paths,
        "tsv": tsv_path,
        "itol_zip": zip_p,
        "itol_push": push_p,
    }


def run_skill_nodepie(
    ds,
    tax,
    outdir,
    mode="all",
    egt_mode="auto",
    receptor_mode="strict",
):
    """Reproduce Figures S2-S5: Phylogenetic distribution of EGT/HGT genes at every
    evolutionary node of the focal species tree (both Track B Vector & Track A iTOL PIECHART).
    """
    apply_pub_style()
    outdir = os.path.abspath(outdir)
    os.makedirs(outdir, exist_ok=True)

    focal_ctx = _build_focal_context(ds, tax, egt_mode=egt_mode)
    split_egt = focal_ctx["split_egt"]
    active_egt = focal_ctx["active_egt"]
    infer_unres = (receptor_mode == "inclusive")

    buckets = {
        "receptor_egt": defaultdict(Counter),
        "donor_egt": defaultdict(Counter),
        "receptor_hgt": defaultdict(Counter),
        "donor_hgt": defaultdict(Counter),
    }

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            is_inferred = False
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif infer_unres and r.get("msmh_out") and not _is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
                is_inferred = True
            else:
                continue

            if eff_role == "asReceptor":
                d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
                if _is_partner_focal(tax, focal_ctx, d_str, m_out):
                    continue
                f_node = _map_focal_node("" if is_inferred else r.get("receptor_node", ""), r, focal_ctx, tax)
                if f_node is None:
                    continue
                kgd = tax.classify_high_taxon(d_str, m_out)
                if kgd == "Unknown":
                    kgd = "Other_Euk"
                is_egt = tax.node_is_egt(d_str, m_out, active_egt) if split_egt else False
                buckets["receptor_egt" if is_egt else "receptor_hgt"][f_node][kgd] += 1

            elif eff_role == "asDonor":
                p_node_str, p_mmsh = _resolve_donor_partner_for_asdonor(r, tax, focal_ctx)
                if _is_partner_focal(tax, focal_ctx, p_node_str, p_mmsh):
                    continue
                f_node = _map_focal_node(r.get("donor_node", ""), r, focal_ctx, tax)
                if f_node is None:
                    continue
                kgd = tax.classify_high_taxon(p_node_str, p_mmsh)
                if kgd == "Unknown":
                    kgd = "Other_Euk"
                is_egt = tax.node_is_egt(p_node_str, p_mmsh, active_egt) if split_egt else False
                buckets["donor_egt" if is_egt else "donor_hgt"][f_node][kgd] += 1

    norm_mode = str(mode).strip().lower().replace("-", "_")
    focal_nm = focal_ctx["focal_lca_name"]
    n_sp = len(ds.species_list)

    if split_egt:
        all_specs = [
            ("receptor_egt", "Figure_S2_Receptor_EGT",
             f"Phylogenetic Distribution of EGT-Derived Genes Acquired across {focal_nm} ({n_sp} Species)",
             f"Role: asReceptor EGT | Mode: {receptor_mode} | Pie area scaled by total acquired EGT genes per evolutionary node"),
            ("donor_egt", "Figure_S3_Donor_EGT",
             f"Phylogenetic Distribution of Genes Donated via EGT from {focal_nm} ({n_sp} Species)",
             f"Role: asDonor EGT | Mode: {receptor_mode} | Pie area scaled by total donated EGT genes per evolutionary node"),
            ("receptor_hgt", "Figure_S4_Receptor_HGT",
             f"Phylogenetic Distribution of HGT-Derived Genes Acquired across {focal_nm} ({n_sp} Species)",
             f"Role: asReceptor HGT | Mode: {receptor_mode} | Pie area scaled by total acquired HGT genes per evolutionary node"),
            ("donor_hgt", "Figure_S5_Donor_HGT",
             f"Phylogenetic Distribution of Genes Donated via HGT from {focal_nm} ({n_sp} Species)",
             f"Role: asDonor HGT | Mode: {receptor_mode} | Pie area scaled by total donated HGT genes per evolutionary node"),
        ]
    else:
        # Non-EGT focal clades automatically produce clean Receptor_HGT & Donor_HGT sets
        merged_rec = defaultdict(Counter)
        merged_don = defaultdict(Counter)
        for k in ("receptor_egt", "receptor_hgt"):
            for n, c in buckets[k].items():
                merged_rec[n].update(c)
        for k in ("donor_egt", "donor_hgt"):
            for n, c in buckets[k].items():
                merged_don[n].update(c)
        buckets["receptor_hgt"] = merged_rec
        buckets["donor_hgt"] = merged_don
        all_specs = [
            ("receptor_hgt", "Figure_Receptor_HGT",
             f"Phylogenetic Distribution of Acquired HGT Genes across {focal_nm} ({n_sp} Species)",
             f"Role: asReceptor HGT | Mode: {receptor_mode}"),
            ("donor_hgt", "Figure_Donor_HGT",
             f"Phylogenetic Distribution of Donated HGT Genes from {focal_nm} ({n_sp} Species)",
             f"Role: asDonor HGT | Mode: {receptor_mode}"),
        ]

    selected = all_specs if norm_mode == "all" else [s for s in all_specs if s[0] == norm_mode]
    outputs = {}
    for key, tag, title_t, sub_t in selected:
        outputs[key] = _render_single_nodepie_figure(
            tag=tag,
            title_text=title_t,
            subtitle_text=sub_t,
            focal_ctx=focal_ctx,
            node_to_counts=buckets[key],
            outdir=outdir,
        )
    return outputs


# ===========================================================================
# 3. Skill: mmsh-matrix (Reproduces Figures S6 & S7 Dual-Tree Bubble Matrix)
# ===========================================================================

def _draw_vertical_bottom_species_tree(ax, focal_ctx):
    """Draw the focal species tree vertically in the bottom panel of Figures S6/S7:
    - Top (y near max_y): vertical italic species names on clade-colored strips aligned to x = 0..N-1
    - Middle: rectangular tree branches going downward to the root
    - Bottom: bold vertical/horizontal major focal clade labels
    """
    tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_sp = len(leaves)
    leaf_x = {lf: float(i) for i, lf in enumerate(leaves)}

    depths = {}
    node_x = {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            depths[n] = 0
            node_x[n] = leaf_x.get(n.name, 0.0)
        else:
            depths[n] = 1 + max(depths[c] for c in n.children)
            node_x[n] = sum(node_x[c] for c in n.children) / len(n.children)

    max_d = float(max(1, max(depths.values()) if depths else 1))
    # Place tips at y = max_d, root at y = 0, and species label band at y = [max_d, max_d + band_h]
    node_y = {n: max_d - float(d) for n, d in depths.items()}
    band_h = max_d * 0.95

    def cl_col(node):
        cls = {focal_ctx["leaf_clade"].get(lf.name, "") for lf in node.get_leaves()} - {""}
        if len(cls) == 1:
            return focal_ctx["clade_colors"].get(next(iter(cls)), "#555555")
        return "#555555"

    segs, cols = [], []
    for n in tree.traverse("preorder"):
        if n.is_leaf():
            continue
        xp, yp = node_x[n], node_y[n]
        xs = [node_x[c] for c in n.children]
        segs.append([(min(xs), yp), (max(xs), yp)])
        cols.append(cl_col(n))
        for c in n.children:
            xc, yc = node_x[c], node_y[c]
            segs.append([(xc, yp), (xc, yc)])
            cols.append(cl_col(c))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.75, capstyle="round", zorder=3))

    # Colored background strips + vertical italic species names at top (touching bubble matrix!)
    sp_fs = max(4.2, min(6.2, 540.0 / max(40, n_sp)))
    for i, lf in enumerate(leaves):
        cl = focal_ctx["leaf_clade"].get(lf, "")
        col = focal_ctx["clade_colors"].get(cl, "#dddddd")
        # Light tint behind tree column + richer strip behind species label
        ax.add_patch(Rectangle((i - 0.5, 0.0), 1.0, max_d, facecolor=col, edgecolor="none", alpha=0.14, zorder=1))
        ax.add_patch(Rectangle((i - 0.5, max_d), 1.0, band_h, facecolor=col, edgecolor="none", alpha=0.45, zorder=2))
        disp = focal_ctx["leaf_display"].get(lf, lf)
        if len(disp) > 25:
            disp = disp[:23] + "."
        ax.text(
            i, max_d + band_h * 0.04, disp,
            rotation=90, va="bottom", ha="center",
            fontsize=sp_fs, fontstyle="italic", color="#111111", zorder=5,
        )

    # Clade bracket labels along bottom
    runs = []
    cur_c, i0 = None, 0
    for i, lf in enumerate(leaves):
        cl = focal_ctx["leaf_clade"].get(lf, "")
        if cl != cur_c:
            if cur_c is not None:
                runs.append((cur_c, i0, i - 1))
            cur_c, i0 = cl, i
    if cur_c is not None:
        runs.append((cur_c, i0, n_sp - 1))

    for cl, s0, s1 in runs:
        if not cl:
            continue
        xm = (s0 + s1) / 2.0
        col = focal_ctx["clade_colors"].get(cl, "#222222")
        ax.plot([s0 - 0.35, s1 + 0.35], [-max_d * 0.06, -max_d * 0.06], color=col, lw=2.0, solid_capstyle="butt", zorder=5)
        ax.text(
            xm, -max_d * 0.11, cl,
            rotation=90 if (s1 - s0) < 6 else 0,
            va="top", ha="center", fontsize=8.8, fontweight="bold", color=col, zorder=6,
        )

    ax.set_xlim(-0.5, n_sp - 0.5)
    ax.set_ylim(-max_d * 0.52, max_d + band_h * 1.02)
    ax.axis("off")


def _render_single_mmsh_figure(
    tag,
    role_title,
    partner_axis_title,
    phylum_sp_counts,
    phylum_meta,
    focal_ctx,
    tax,
    outdir,
):
    """Render Figure S6 or S7:
      [Top-Left]    Outgroup Phylum NCBI Tree
      [Top-Center]  Phylum x Focal Species Scaled Bubble Matrix
      [Top-Right]   Phylum Total Gene Count Horizontal Bars
      [Bottom-Left] Concentric 25%/50%/75%/100% Bubble Scale + Kingdom Color Legend
      [Bottom-Mid]  Vertical Focal Species Tree with Clade Strips
    """
    focal_leaves = focal_ctx["ordered_leaves"]
    n_sp = len(focal_leaves)

    # Build outgroup phylum NCBI tree
    phylum_to_tx = {p_key: meta["taxid"] for p_key, meta in phylum_meta.items() if meta.get("taxid") in tax.parent_of}
    if phylum_to_tx:
        phy_tree = tax.build_species_tree(phylum_to_tx, collapse_singletons=True)
        phy_order = [lf.name for lf in phy_tree.get_leaves()]
        # Append any string-only fallback phyla without NCBI taxids at end
        for pk in sorted(phylum_meta.keys()):
            if pk not in phy_order:
                phy_order.append(pk)
    else:
        phy_tree = None
        phy_order = sorted(phylum_meta.keys())

    n_phy = max(1, len(phy_order))
    mat = np.zeros((n_phy, n_sp), dtype=int)
    for i, pk in enumerate(phy_order):
        sp_cnt = phylum_sp_counts.get(pk, {})
        for j, sp in enumerate(focal_leaves):
            mat[i, j] = int(sp_cnt.get(sp, 0))

    row_totals = mat.sum(axis=1)
    max_cell = int(mat.max()) if mat.size > 0 else 0

    fig_h = max(9.5, n_phy * 0.21 + 4.4)
    fig_w = max(16.0, n_sp * 0.095 + 6.2)
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(
        2, 3,
        width_ratios=[3.65, max(6.5, n_sp * 0.065), 1.65],
        height_ratios=[max(3.2, n_phy * 0.12), 2.35],
        wspace=0.025,
        hspace=0.025,
    )

    ax_ptree = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[0, 2])
    ax_leg = fig.add_subplot(gs[1, 0])
    ax_stree = fig.add_subplot(gs[1, 1])
    ax_empty = fig.add_subplot(gs[1, 2])
    ax_empty.axis("off")

    # ---- 1) Left Outgroup Phylum Tree ----
    phy_kgd_map = {pk: phylum_meta[pk]["kgd"] for pk in phy_order}
    if phy_tree is not None and len(phy_tree.get_leaves()) > 0:
        pcanvas = RectTreeCanvas(ax_ptree, phy_tree, leaf_order=[pk for pk in phy_order if pk in phylum_to_tx], use_age=False)
        pcanvas.draw_tree(leaf_clade_map=phy_kgd_map, clade_colors=ORIGIN_PALETTE, default_color="#555555", lw=0.75, zorder=3)
        max_px = pcanvas.max_x
        # Label major internal supergroup/kingdom nodes cleanly without overlapping branches
        labeled_k = set()
        for nd in phy_tree.traverse("preorder"):
            if nd.is_leaf():
                continue
            sn = _node_clean_label(nd)
            if sn in ("Bacteria", "Archaea", "Fungi", "Metazoa", "Chromalveolata", "Viruses", "Amoebozoa") and sn not in labeled_k and len(nd.get_leaves()) >= 2:
                labeled_k.add(sn)
                xd, yd = pcanvas.node_x[nd], pcanvas.node_y[nd]
                ax_ptree.text(
                    xd - max_px * 0.02, yd, sn,
                    ha="right", va="center", fontsize=6.8, fontweight="bold",
                    color=ORIGIN_PALETTE.get(sn, "#333333"),
                    bbox={"boxstyle": "round,pad=0.08", "facecolor": "white", "edgecolor": "none", "alpha": 0.78},
                    zorder=6,
                )
    else:
        max_px = 1.0

    phy_fs = max(5.5, min(7.5, 360.0 / max(25, n_phy)))
    for i, pk in enumerate(phy_order):
        disp = phylum_meta[pk]["name"]
        kgd = phylum_meta[pk]["kgd"]
        col = ORIGIN_PALETTE.get(kgd, "#666666")
        ax_ptree.scatter([max_px * 1.02], [i], s=18, marker="s", color=col, zorder=5)
        ax_ptree.text(max_px * 1.055, i, disp, va="center", ha="left", fontsize=phy_fs, color="#111111", zorder=5)

    ax_ptree.set_xlim(-max_px * 0.22, max_px * 1.98)
    ax_ptree.set_ylim(n_phy - 0.5, -0.5)
    ax_ptree.axis("off")
    ax_ptree.set_title(partner_axis_title, fontsize=9.5, fontweight="bold", pad=8)

    # ---- 2) Central Scaled Bubble Matrix ----
    for i in range(n_phy):
        ax_mat.axhline(i, color="#eeeeee", lw=0.35, zorder=0)
    for j in range(0, n_sp, max(1, n_sp // 25)):
        ax_mat.axvline(j, color="#f3f3f3", lw=0.3, zorder=0)

    max_area = max(36.0, min(230.0, (560.0 / max(15, n_phy)) ** 2 * 0.85))

    def area_for_val(v):
        if max_cell <= 0 or v <= 0:
            return 0.0
        # Area proportional to count fraction (so radius ~ sqrt(count)), with crisp minimum dot visibility
        return 5.0 + (float(v) / float(max_cell)) * (max_area - 5.0)

    nz_rows, nz_cols = np.nonzero(mat)
    if len(nz_rows) > 0:
        xs = nz_cols.astype(float)
        ys = nz_rows.astype(float)
        vals = mat[nz_rows, nz_cols]
        areas = np.array([area_for_val(v) for v in vals])
        b_cols = [ORIGIN_PALETTE.get(phylum_meta[phy_order[r]]["kgd"], "#3182bd") for r in nz_rows]
        ax_mat.scatter(xs, ys, s=areas, c=b_cols, alpha=0.66, edgecolors=b_cols, linewidths=0.45, zorder=4)
    else:
        ax_mat.text(n_sp / 2.0, n_phy / 2.0, "No outgroup records in current mode", ha="center", va="center", fontsize=9, color="#777777")

    ax_mat.set_xlim(-0.5, n_sp - 0.5)
    ax_mat.set_ylim(n_phy - 0.5, -0.5)
    ax_mat.set_xticks([])
    ax_mat.set_yticks([])
    for spn in ax_mat.spines.values():
        spn.set_color("#cccccc")
        spn.set_linewidth(0.5)
    ax_mat.set_title("Absolute Count Distribution", fontsize=9.5, fontweight="bold", pad=8)

    # ---- 3) Right Total Horizontal Bar Chart ----
    bar_cols = [ORIGIN_PALETTE.get(phylum_meta[pk]["kgd"], "#3182bd") for pk in phy_order]
    ax_bar.barh(np.arange(n_phy), row_totals, height=0.62, color=bar_cols, alpha=0.86, edgecolor="none", zorder=3)
    ax_bar.set_ylim(n_phy - 0.5, -0.5)
    ax_bar.set_yticks([])
    rmax = max(1, int(row_totals.max())) if row_totals.size > 0 else 1
    ax_bar.set_xlim(0, rmax * 1.16)
    for yi, rv in enumerate(row_totals):
        if rv > 0 and n_phy <= 65:
            ax_bar.text(rv + rmax * 0.02, yi, f"{int(rv):,}", va="center", ha="left", fontsize=5.8, color="#333333")
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.grid(axis="x", linestyle="--", lw=0.35, color="#e0e0e0", zorder=0)
    ax_bar.set_title("Absolute Count", fontsize=9.5, fontweight="bold", pad=8)
    ax_bar.tick_params(axis="x", labelsize=7.2)

    # ---- 4) Bottom Focal Species Tree ----
    _draw_vertical_bottom_species_tree(ax_stree, focal_ctx)

    # ---- 5) Bottom-Left Bubble Scale Legend (25%, 50%, 75%, 100% of max_cell) + Kingdom Palette ----
    ax_leg.axis("off")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    if max_cell > 0:
        ax_leg.text(0.06, 0.92, f"Bubble Scale (Max = {max_cell:,})", fontsize=8.2, fontweight="bold", color="#222222", va="top")
        for idx, pct in enumerate((0.25, 0.50, 0.75, 1.00)):
            val_ref = max(1, int(round(max_cell * pct)))
            yy = 0.76 - idx * 0.135
            ax_leg.scatter([0.16], [yy], s=area_for_val(val_ref), facecolor="none", edgecolor="#222222", linewidths=0.9)
            ax_leg.text(0.28, yy, f"{int(pct * 100)}% ({val_ref:,})", va="center", ha="left", fontsize=7.4, color="#333333")

    present_k = list(dict.fromkeys(phylum_meta[pk]["kgd"] for pk in phy_order))
    k_handles = [
        Patch(facecolor=ORIGIN_PALETTE.get(k, "#666666"), edgecolor="none", alpha=0.82,
              label=("Chromalveolate" if k == "Chromalveolata" else k))
        for k in present_k
    ]
    if k_handles:
        ax_leg.legend(
            handles=k_handles,
            title="Outgroup Supergroups",
            loc="lower left",
            bbox_to_anchor=(0.02, 0.01),
            frameon=True,
            facecolor="white",
            edgecolor="#e0e0e0",
            fontsize=7.0,
            title_fontsize=7.5,
            ncol=2 if len(k_handles) > 4 else 1,
        )

    fig.suptitle(role_title, fontsize=11.5, fontweight="bold", y=0.992)
    fig_paths = save_pub_figure(fig, os.path.join(outdir, tag), dpi=300)

    # Export TSV matrix
    tsv_path = os.path.join(outdir, f"{tag}_matrix.tsv")
    with open(tsv_path, "w", encoding="utf-8") as wf:
        wf.write("phylum\ttaxid\tkingdom\ttotal_count\t" + "\t".join(focal_leaves) + "\n")
        for i, pk in enumerate(phy_order):
            m = phylum_meta[pk]
            wf.write(
                f"{m['name']}\t{m['taxid']}\t{m['kgd']}\t{int(row_totals[i])}\t"
                + "\t".join(str(int(mat[i, j])) for j in range(n_sp))
                + "\n"
            )

    # Also export Track A iTOL DATASET_HEATMAP bundle on the focal species tree
    itol_sub = os.path.join(outdir, f"itol_{tag}")
    focal_tree = focal_ctx["focal_tree"]
    for lf_node in focal_tree.get_leaves():
        lf_node.add_feature("display_label", focal_ctx["leaf_display"].get(lf_node.name, lf_node.name))
    nwk_str, orig_to_id, id_to_label = _export_itol_clean_tree(focal_tree, id_prefix="MM")
    builder = ITOLBundleBuilder(itol_sub, tag, tree_newick_str=nwk_str)
    builder.add_labels(id_to_label)
    if n_phy > 0 and max_cell > 0:
        lf_by_name = {lf.name: orig_to_id[lf] for lf in focal_tree.get_leaves()}
        node_to_row = {
            lf_by_name[sp]: [int(mat[i, j]) for i in range(n_phy)]
            for j, sp in enumerate(focal_leaves) if sp in lf_by_name
        }
        builder.add_heatmap(
            tag,
            field_labels=[phylum_meta[pk]["name"] for pk in phy_order],
            node_to_row=node_to_row,
            color_min="#ffffff",
            color_max="#1b5e91",
        )
    zip_p, push_p = builder.finalize()

    return {
        "tag": tag,
        "phyla_count": len(phy_order),
        "species_count": n_sp,
        "total_events": int(row_totals.sum()),
        "max_cell_count": max_cell,
        "figures": fig_paths,
        "matrix_tsv": tsv_path,
        "itol_zip": zip_p,
    }


def run_skill_mmsh_matrix(ds, tax, outdir, receptor_mode="strict"):
    """Reproduce Figure S6 (asReceptor MSMH_OUT phylum x focal species bubble matrix)
    and Figure S7 (asDonor MMSH_IN/recipient phylum x focal species bubble matrix).
    """
    apply_pub_style()
    outdir = os.path.abspath(outdir)
    os.makedirs(outdir, exist_ok=True)

    focal_ctx = _build_focal_context(ds, tax, egt_mode="auto")
    infer_unres = (receptor_mode == "inclusive")
    focal_nm = focal_ctx["focal_lca_name"]
    n_sp = len(ds.species_list)

    rec_counts = defaultdict(Counter)
    rec_meta = {}
    don_counts = defaultdict(Counter)
    don_meta = {}

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif infer_unres and r.get("msmh_out") and not _is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
            else:
                continue

            if eff_role == "asReceptor":
                d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
                if _is_partner_focal(tax, focal_ctx, d_str, m_out):
                    continue
                seen_p = set()
                tokens = [t.strip() for t in m_out.split(",") if t.strip()] or [""]
                for tok in tokens:
                    if tok and _is_partner_focal(tax, focal_ctx, "", tok):
                        continue
                    p_nm, p_tx, kgd = _resolve_partner_phylum_smart(tax, d_str, tok)
                    if not p_nm:
                        continue
                    pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                    if pkey not in seen_p:
                        seen_p.add(pkey)
                        rec_counts[pkey][sp] += 1
                        rec_meta[pkey] = {"name": p_nm, "taxid": p_tx, "kgd": ("Other_Euk" if kgd == "Unknown" else kgd)}

            elif eff_role == "asDonor":
                p_node_str, p_mmsh = _resolve_donor_partner_for_asdonor(r, tax, focal_ctx)
                if _is_partner_focal(tax, focal_ctx, p_node_str, p_mmsh):
                    continue
                seen_p = set()
                tokens = [t.strip() for t in (p_mmsh or "").split(",") if t.strip()] or [""]
                for tok in tokens:
                    if tok and _is_partner_focal(tax, focal_ctx, "", tok):
                        continue
                    p_nm, p_tx, kgd = _resolve_partner_phylum_smart(tax, p_node_str, tok)
                    if not p_nm:
                        continue
                    pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                    if pkey not in seen_p:
                        seen_p.add(pkey)
                        don_counts[pkey][sp] += 1
                        don_meta[pkey] = {"name": p_nm, "taxid": p_tx, "kgd": ("Other_Euk" if kgd == "Unknown" else kgd)}

    res_s6 = _render_single_mmsh_figure(
        tag="Figure_S6_MMSH_Receptor",
        role_title=f"Phylogenetic Distribution of Outgroup Homologs for asReceptor HGT in {n_sp} {focal_nm} Genomes ({receptor_mode} mode)",
        partner_axis_title="Phyla of Gene Origin",
        phylum_sp_counts=rec_counts,
        phylum_meta=rec_meta,
        focal_ctx=focal_ctx,
        tax=tax,
        outdir=outdir,
    )

    res_s7 = _render_single_mmsh_figure(
        tag="Figure_S7_MMSH_Donor",
        role_title=f"Phylogenetic Distribution of Recipient Homologs for asDonor HGT from {n_sp} {focal_nm} Genomes ({receptor_mode} mode)",
        partner_axis_title="Phyla of Gene Destination",
        phylum_sp_counts=don_counts,
        phylum_meta=don_meta,
        focal_ctx=focal_ctx,
        tax=tax,
        outdir=outdir,
    )

    return {"receptor_s6": res_s6, "donor_s7": res_s7}
