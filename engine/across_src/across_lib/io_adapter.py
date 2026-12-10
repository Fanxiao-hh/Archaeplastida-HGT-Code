import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: io_adapter.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/io_adapter', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Unified data loader supporting 21/22/23-column HGT tables, per-gene NodeLevel deduplication,
built-in REvolutionH-tl query_orthology (ortholog/paralog), native timeHGT intervals, and rescued supplements.
"""

import csv
import json
import os
import re
from collections import Counter, defaultdict

NA_TOKENS = {"", "NA", "N/A", "None", "null", "."}


def _clean_val(s):
    if s is None:
        return ""
    s = s.strip()
    return "" if s in NA_TOKENS else s


def _parse_float(s):
    s = _clean_val(s)
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _parse_time_hgt(s):
    """Parse either a single float ('117.0') or a conditional stem interval ('812.242-1421.11').

    Returns (midpoint_or_point, younger_bound, older_bound, raw_str).
    """
    s = _clean_val(s)
    if not s:
        return None, None, None, ""
    m = re.match(r"^([0-9]+(?:\.[0-9]+(?:e[+-]?\d+)?)?)\s*-\s*([0-9]+(?:\.[0-9]+(?:e[+-]?\d+)?)?)$", s, re.I)
    if m:
        lo = float(m.group(1))
        hi = float(m.group(2))
        if lo > hi:
            lo, hi = hi, lo
        return 0.5 * (lo + hi), lo, hi, s
    val = _parse_float(s)
    if val is not None:
        return val, val, val, s
    return None, None, None, s


def _parse_metric_pair(s):
    """Parse '51.67(100.0)' -> (51.67, 100.0)."""
    s = _clean_val(s)
    if not s:
        return None, None
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)\(([^)]+)\)$", s)
    if m:
        return _parse_float(m.group(1)), _parse_float(m.group(2))
    return _parse_float(s), None


def derive_shortname(gene_name):
    """Derive Shortname from full GeneName when the 21-column global table omits Shortname."""
    core = gene_name.split("@@")[0]
    if "." in core:
        idx = core.rfind("--")
        if idx != -1:
            after = core[idx + 2:]
            dot = after.find(".")
            if dot != -1:
                return after[dot + 1:]
        parts = core.split(".", 1)
        return parts[1]
    return core


def _looks_exogenous_partner(donor_node, msmh_out, focal_keywords=("Archaeplastida", "Viridiplantae", "Rhodophyta", "Glaucophyta", "Glaucocystophyceae")):
    dn = _clean_val(donor_node)
    mo = _clean_val(msmh_out)
    if dn:
        return not any(k.lower() in dn.lower() for k in focal_keywords)
    if mo:
        first_mo = mo.split(",")[0].strip()
        return not any(k.lower() in first_mo.lower() for k in focal_keywords)
    return False


def _record_dedup_priority(rec):
    """Rank multiple NodeLevel rows of the SAME GeneName so the most informative cross-lineage / resolved row wins."""
    role = rec.get("role", "unresolved")
    is_rec = 1 if role == "asReceptor" else 0
    is_don = 1 if role == "asDonor" else 0
    is_exog = 1 if _looks_exogenous_partner(rec.get("donor_node"), rec.get("msmh_out")) else 0
    has_th = 1 if rec.get("time_hgt") is not None else 0
    ai_val = float(rec.get("ai")) if rec.get("ai") is not None else -999.0
    nl_str = str(rec.get("node_level") or "")
    nl = int(nl_str) if nl_str.isdigit() else 999
    # Prefer:
    #  1) Exogenous asReceptor (cross-kingdom acquisition)
    #  2) Valid timeHGT molecular clock age
    #  3) Resolved asReceptor > asDonor > exogenous unresolved > intra unresolved
    #  4) Higher AI score, then lower NodeLevel
    return (
        is_rec * is_exog,
        has_th * is_rec,
        is_rec,
        is_don,
        is_exog,
        has_th,
        round(ai_val, 3),
        -nl,
    )


def parse_hgt_table(path, shortname_to_species=None, species_override=None,
                    exclude_species=None, exclude_taxids=None, deduplicate_genes=True):
    """Case-insensitive, header-driven parser for 21/22/23-col HGT tables with per-gene NodeLevel deduplication."""
    exclude_species = set(exclude_species or ())
    exclude_taxids = set(str(x) for x in (exclude_taxids or ()))
    raw_records = []
    qc = Counter()

    if not os.path.isfile(path):
        return raw_records, qc

    with open(path, encoding="utf-8", errors="replace") as f:
        col_map = None
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if col_map is None:
                raw_cols = [c.lstrip("#").strip() for c in line.split("\t")]
                col_map = {c.lower(): i for i, c in enumerate(raw_cols)}
                continue
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 8:
                continue

            def get(names, default=""):
                if isinstance(names, str):
                    names = (names,)
                for nm in names:
                    idx = col_map.get(nm.lower())
                    if idx is not None and idx < len(p):
                        return _clean_val(p[idx])
                return default

            gname = get("genename")
            if not gname:
                continue
            taxid = gname.split("@@")[-1].strip() if "@@" in gname else ""
            sname = get("shortname") or derive_shortname(gname)

            sp = species_override or ""
            hog = ""
            if not sp and shortname_to_species and sname in shortname_to_species:
                sp, q_tx, hog = shortname_to_species[sname]
                if not taxid:
                    taxid = q_tx
            elif shortname_to_species and sname in shortname_to_species:
                _, _, hog = shortname_to_species[sname]

            if not sp:
                m = re.match(r"^(A\d{3})_", sname)
                if m and shortname_to_species and f"__PREFIX__{m.group(1)}" in shortname_to_species:
                    sp = shortname_to_species[f"__PREFIX__{m.group(1)}"][0]

            sp_code = sp.split("_", 1)[0] if "_" in sp else sp
            if taxid in exclude_taxids or sp in exclude_species or sp_code in exclude_species:
                qc["excluded_qc_rows"] += 1
                continue

            role = get("role") or "unresolved"
            dnode = get("donornode")
            dn_time = _parse_float(get("dntime"))
            rnode = get("receptornode")
            rn_time = _parse_float(get("rntime"))
            th_mid, th_lo, th_hi, th_raw = _parse_time_hgt(get(("timehgt", "hgttime(mya)")))
            msmh_out = get(("msmh_out", "msmh_out"))
            mmsh_in = get(("mmsh_in", "msmh_in"))
            ai, che = _parse_metric_pair(get("ai(che)"))
            hu, chs = _parse_metric_pair(get("hu(chs)"))
            hbl, chbl = _parse_metric_pair(get("hbl(chbl)"))

            rec = {
                "gene_name": gname,
                "shortname": sname,
                "species": sp,
                "taxid": taxid,
                "role": role,
                "donor_node": dnode,
                "dn_time": dn_time,
                "receptor_node": rnode,
                "rn_time": rn_time,
                "time_hgt": th_mid,
                "time_hgt_younger": th_lo,
                "time_hgt_older": th_hi,
                "time_hgt_raw": th_raw,
                "msmh_out": msmh_out,
                "mmsh_in": mmsh_in,
                "ai": ai, "che": che,
                "hu": hu, "chs": chs,
                "hbl": hbl, "chbl": chbl,
                "node_level": get("nodelevel"),
                "EXFamilyID": get("exfamilyid"),
                "TreeID": get(("treeid", "referencetree")),
                "og1157": get(("og1157term", "ogfamily")),
                "eggnog": get("eggnogterm"),
                "panther": get("pantherterm"),
                "superfamily": get("superfamilyterm"),
                "interpro": get("interproscanterm"),
                "go": get("goterm"),
                "kegg": get("keggterm"),
                "pfam": get("pfamterm"),
                "ko": get("ko"),
                "hog": hog or get(("hog", "oma_hog", "ogfamily")),
            }
            raw_records.append(rec)

    if not deduplicate_genes:
        for r in raw_records:
            qc[f"role_{r['role']}"] += 1
        return raw_records, qc

    best_by_gene = {}
    exog_mmsh_by_gene = {}
    for r in raw_records:
        key = (r["species"], r["shortname"]) if r["species"] else ("", r["gene_name"])
        if _looks_exogenous_partner(r["donor_node"], r["msmh_out"]) and r["msmh_out"]:
            exog_mmsh_by_gene.setdefault(key, r["msmh_out"])
        prev = best_by_gene.get(key)
        if prev is None or _record_dedup_priority(r) > _record_dedup_priority(prev):
            best_by_gene[key] = r
        elif prev.get("time_hgt") is None and r.get("time_hgt") is not None:
            prev["time_hgt"] = r["time_hgt"]
            prev["time_hgt_younger"] = r["time_hgt_younger"]
            prev["time_hgt_older"] = r["time_hgt_older"]
            prev["time_hgt_raw"] = r["time_hgt_raw"]

    qc["deduplicated_duplicate_rows"] += len(raw_records) - len(best_by_gene)
    records = list(best_by_gene.values())
    for r in records:
        key = (r["species"], r["shortname"]) if r["species"] else ("", r["gene_name"])
        if key in exog_mmsh_by_gene:
            r["exog_msmh_out"] = exog_mmsh_by_gene[key]
        qc[f"role_{r['role']}"] += 1
    return records, qc


def _load_builtin_orthology_and_timehgt(source_dir, exclude_sp, exclude_tx):
    """Discover and load built-in REvolutionH-tl query_orthology and timeHGT outputs from
    source_dir or sibling `data_arch124_orthology_timehgt` / `results/query_orthology`.
    """
    parent_ws = os.path.dirname(os.path.abspath(source_dir))
    search_roots = [
        source_dir,
        os.path.join(source_dir, "results"),
        os.path.join(parent_ws, "data_arch124_orthology_timehgt"),
        os.path.join(parent_ws, "ca_rescue_audit"),
        os.path.join(os.path.dirname(parent_ws), "data_arch124_orthology_timehgt"),
    ]

    if os.path.isfile(os.path.join(source_dir, "calibration.json")):
        search_roots = [source_dir]

    gene_ortho = {}       # shortname -> {hog, ortho_group_id, duplication_class, in_paralog_copy_n, hog_copy_n, ortholog_species_n}
    sp_ortho_summary = {} # sp_stem -> dict of REvolutionH-tl summary counts
    time_hgt_map = {}     # gene_name or shortname -> (mid, lo, hi, raw)

    # 1a) Pre-aggregated REvolutionH-tl orthology summary across search_roots
    for root in search_roots:
        if not os.path.isdir(root):
            continue
        sp_sum_p = os.path.join(root, "arch123_species_orthology_wgd_summary.tsv")
        if os.path.isfile(sp_sum_p) and not sp_ortho_summary:
            with open(sp_sum_p, encoding="utf-8", errors="replace") as f:
                rdr = csv.DictReader(f, delimiter="\t")
                for row in rdr:
                    sp = (row.get("species_stem") or "").strip()
                    sp_code = sp.split("_", 1)[0] if "_" in sp else sp
                    if sp and sp not in exclude_sp and sp_code not in exclude_sp:
                        sp_ortho_summary[sp] = {
                            k: (int(v) if str(v).isdigit() else v)
                            for k, v in row.items()
                        }

        gene_p = os.path.join(root, "arch123_gene_orthology_paralog.tsv")
        if os.path.isfile(gene_p) and not gene_ortho:
            with open(gene_p, encoding="utf-8", errors="replace") as f:
                rdr = csv.DictReader(f, delimiter="\t")
                for row in rdr:
                    sn = (row.get("protein_id") or "").strip()
                    sp = (row.get("species_stem") or "").strip()
                    sp_code = sp.split("_", 1)[0] if "_" in sp else sp
                    if not sn or sp in exclude_sp or sp_code in exclude_sp:
                        continue
                    bare_sn = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sn)
                    o_item = {
                        "species": sp,
                        "hog": (row.get("OMA_HOG") or "").strip(),
                        "status": (row.get("REvolutionH_status") or "").strip(),
                        "ortho_group_id": (row.get("ortho_group_id") or "").strip(),
                        "ortholog_species_n": int(row.get("ortholog_species_n") or 1),
                        "in_paralog_copy_n": int(row.get("in_paralog_copy_n") or 1),
                        "hog_copy_n": int(row.get("hog_copy_n") or 1),
                        "duplication_class": (row.get("duplication_class") or "").strip(),
                    }
                    gene_ortho[sn] = o_item
                    gene_ortho.setdefault(bare_sn, o_item)

    # 1b) Generic fallback: standard panplant_hgt_pipeline `query_orthology/members.tsv` (works on ANY domain dataset!)
    for root in search_roots:
        if not os.path.isdir(root):
            continue
        mem_p = os.path.join(root, "query_orthology", "members.tsv")
        if os.path.isfile(mem_p) and not gene_ortho:
            # Two-pass count of species & copies per (OMA_HOG, ortho_group_first_nid)
            og_sp_sets = defaultdict(set)
            og_sp_copies = Counter()
            hog_sp_copies = Counter()
            mem_rows = []
            with open(mem_p, encoding="utf-8", errors="replace") as f:
                rdr = csv.DictReader(f, delimiter="\t")
                for row in rdr:
                    if (row.get("role") or "TARGET") != "TARGET":
                        continue
                    nid = (row.get("NID") or "").strip()
                    tx = nid.split("@@")[-1] if "@@" in nid else ""
                    sn = (row.get("protein_id") or "").strip()
                    src = os.path.basename((row.get("source") or "").strip())
                    for ext in (".faa", ".pep", ".fasta", ".fa"):
                        if src.endswith(ext):
                            src = src[:-len(ext)]
                            break
                    sp_code = src.split("_", 1)[0] if "_" in src else src
                    if tx in exclude_tx or src in exclude_sp or sp_code in exclude_sp:
                        continue
                    hog = (row.get("OMA_HOG") or "").strip()
                    og = (row.get("ortho_group_first_nid") or nid).strip()
                    st = (row.get("status") or "").strip()
                    og_sp_sets[(hog, og)].add(src)
                    og_sp_copies[(hog, og, src)] += 1
                    hog_sp_copies[(hog, src)] += 1
                    mem_rows.append((src, sn, hog, og, st))
            sp_agg = defaultdict(Counter)
            for src, sn, hog, og, st in mem_rows:
                n_osp = len(og_sp_sets[(hog, og)])
                in_cp = og_sp_copies[(hog, og, src)]
                hg_cp = hog_sp_copies[(hog, src)]
                if in_cp > 1:
                    dcls = "in_paralog_expanded"
                elif hg_cp > 1:
                    dcls = "out_paralog_in_hog"
                elif n_osp > 1:
                    dcls = "single_copy_ortholog"
                else:
                    dcls = "singleton"
                bare_sn = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sn)
                o_rec = {
                    "species": src,
                    "hog": hog,
                    "status": st,
                    "ortho_group_id": og,
                    "ortholog_species_n": n_osp,
                    "in_paralog_copy_n": in_cp,
                    "hog_copy_n": hg_cp,
                    "duplication_class": dcls,
                }
                gene_ortho[sn] = o_rec
                gene_ortho.setdefault(bare_sn, o_rec)
                sp_agg[src]["total_genes"] += 1
                sp_agg[src][dcls] += 1
            for src, c in sp_agg.items():
                sp_ortho_summary[src] = {
                    "species_stem": src,
                    "total_genes": c["total_genes"],
                    "single_copy_ortholog": c["single_copy_ortholog"],
                    "in_paralog_expanded": c["in_paralog_expanded"],
                    "out_paralog_in_hog": c["out_paralog_in_hog"],
                    "singleton": c["singleton"],
                }

        # 2) Native `HGT_time_info.txt` & rescued `HGT_time_info_rescued.tsv`
        for th_fn in ("HGT_time_info.txt", "HGT_time_info_rescued.tsv"):
            th_p = os.path.join(root, th_fn)
            if os.path.isfile(th_p):
                with open(th_p, encoding="utf-8", errors="replace") as f:
                    hdr = f.readline().lstrip("#").rstrip("\n").split("\t")
                    for ln in f:
                        if not ln.strip() or ln.startswith("#"):
                            continue
                        vals = ln.rstrip("\n").split("\t")
                        row = dict(zip(hdr, vals))
                        gn = (row.get("GeneName") or "").strip()
                        sn = (row.get("Shortname") or "").strip() or derive_shortname(gn)
                        mid, lo, hi, raw = _parse_time_hgt(row.get("HGTtime(Mya)", ""))
                        if mid is not None:
                            bare_th = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sn)
                            time_hgt_map.setdefault(gn, (mid, lo, hi, raw))
                            time_hgt_map.setdefault(sn, (mid, lo, hi, raw))
                            time_hgt_map.setdefault(bare_th, (mid, lo, hi, raw))

    return gene_ortho, sp_ortho_summary, time_hgt_map


class UnifiedDataset:
    """In-memory cross-genome dataset loaded from either per-species `*_dir/` or global `work/.panplant_hgt_pipeline6/global/`."""

    def __init__(self, source_dir, species_list, species_taxid, species_protein_count,
                 species_core_ids, species_gene_hog, records_by_species, qc_summary, layout_mode,
                 gene_orthology=None, species_orthology_summary=None):
        self.source_dir = source_dir
        self.species_list = species_list
        self.species_taxid = species_taxid
        self.species_protein_count = species_protein_count
        self.species_core_ids = species_core_ids
        self.species_gene_hog = species_gene_hog
        self.records_by_species = records_by_species
        self.qc_summary = qc_summary
        self.layout_mode = layout_mode
        self.gene_orthology = gene_orthology or {}
        self.species_orthology_summary = species_orthology_summary or {}

    @classmethod
    def load(cls, source_dir, target="all", exclude_species=None, exclude_taxids=None,
             hgtinfo_name="HGT_final_info.txt", qid_name="Query_sequences_id.txt",
             supplement_hgt=None):
        source_dir = os.path.abspath(source_dir)
        exclude_sp = set(exclude_species or ())
        exclude_tx = set(str(x) for x in (exclude_taxids or ()))
        qc_total = Counter()

        raw_dirs = sorted(
            d[:-4] for d in os.listdir(source_dir)
            if d.endswith("_dir") and os.path.isdir(os.path.join(source_dir, d))
        )

        # Prefer timeHGT-enriched global table if available in sibling orthology_timehgt folder
        parent_ws = os.path.dirname(source_dir)
        sibling_with_th = os.path.join(parent_ws, "data_arch124_orthology_timehgt", "HGT_global.info.annotation.with_timeHGT.txt")
        local_with_th = os.path.join(source_dir, "HGT_global.info.annotation.with_timeHGT.txt")
        global_hgt_path = (
            local_with_th if os.path.isfile(local_with_th)
            else os.path.join(source_dir, "HGT_global.info.annotation.txt")
        )
        global_qid_path = os.path.join(source_dir, qid_name)
        has_per_sp_hgt = any(
            os.path.isfile(os.path.join(source_dir, sp + "_dir", hgtinfo_name))
            for sp in raw_dirs[:10]
        )
        layout_mode = "per_species" if has_per_sp_hgt else ("global_interim" if os.path.isfile(global_hgt_path) else "per_species")
        if layout_mode == "global_interim" and os.path.isfile(sibling_with_th):
            global_hgt_path = sibling_with_th

        shortname_map = {}
        species_taxid = {}
        species_protein_count = Counter()
        species_gene_hog = defaultdict(dict)
        species_core_ids = defaultdict(set)

        meta_json = os.path.join(source_dir, "species_assembly_meta.json")
        if not os.path.isfile(meta_json):
            alt_meta = os.path.join(parent_ws, "data_arch124_interim", "species_assembly_meta.json")
            if os.path.isfile(alt_meta):
                meta_json = alt_meta
        asm_meta = {}
        if os.path.isfile(meta_json):
            with open(meta_json, encoding="utf-8") as mf:
                asm_meta = json.load(mf)
        for sp in raw_dirs:
            code = sp.split("_", 1)[0] if "_" in sp else sp
            if code in asm_meta:
                m = asm_meta[code]
                if m.get("taxid"):
                    species_taxid[sp] = str(m["taxid"]).strip()
                if m.get("protein_identifiers"):
                    species_protein_count[sp] = int(m["protein_identifiers"])

        if os.path.isfile(global_qid_path):
            qid_prot_counter = Counter()
            with open(global_qid_path, encoding="utf-8", errors="replace") as f:
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 7:
                        continue
                    nid = p[0].strip()
                    sname = p[2].strip()
                    faa_path = p[3].strip()
                    hog = _clean_val(p[6])
                    tx = nid.split("@@")[-1].strip() if "@@" in nid else ""
                    sp_stem = os.path.basename(faa_path)
                    for ext in (".faa", ".pep", ".fasta", ".fa"):
                        if sp_stem.endswith(ext):
                            sp_stem = sp_stem[:-len(ext)]
                            break
                    if not sp_stem:
                        continue
                    sp_code = sp_stem.split("_", 1)[0] if "_" in sp_stem else sp_stem
                    if tx in exclude_tx or sp_stem in exclude_sp or sp_code in exclude_sp:
                        qc_total["excluded_qid_proteins"] += 1
                        continue
                    species_taxid.setdefault(sp_stem, tx)
                    qid_prot_counter[sp_stem] += 1
                    bare_sn = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sname)
                    pref_sn = f"{sp_code}_{bare_sn}" if (sp_code and not bare_sn.startswith(sp_code + "_")) else sname
                    if hog:
                        species_gene_hog[sp_stem][sname] = hog
                        species_gene_hog[sp_stem].setdefault(bare_sn, hog)
                        species_gene_hog[sp_stem].setdefault(pref_sn, hog)
                    shortname_map[sname] = (sp_stem, tx, hog)
                    shortname_map.setdefault(bare_sn, (sp_stem, tx, hog))
                    shortname_map.setdefault(pref_sn, (sp_stem, tx, hog))
                    if sp_code.startswith("A") and len(sp_code) == 4:
                        shortname_map.setdefault(f"__PREFIX__{sp_code}", (sp_stem, tx, ""))
            for sp_stem, cnt in qid_prot_counter.items():
                species_protein_count.setdefault(sp_stem, cnt)

        candidate_species = raw_dirs if raw_dirs else sorted(species_protein_count.keys())
        filtered_species = []
        for sp in candidate_species:
            sp_code = sp.split("_", 1)[0] if "_" in sp else sp
            tx = species_taxid.get(sp, "")
            if sp in exclude_sp or sp_code in exclude_sp or (tx and tx in exclude_tx):
                qc_total["excluded_species_dirs"] += 1
                continue
            filtered_species.append(sp)

        if target and str(target).strip().lower() != "all":
            if os.path.isfile(str(target)):
                want = {l.strip().removesuffix("_dir") for l in open(target) if l.strip() and not l.startswith("#")}
            else:
                want = {t.strip().removesuffix("_dir") for t in str(target).split(",") if t.strip()}
            filtered_species = [s for s in filtered_species if s in want or s.split("_", 1)[0] in want]

        for sp in filtered_species:
            sdir = os.path.join(source_dir, sp + "_dir")
            core_p = os.path.join(sdir, "COREids.txt")
            if os.path.isfile(core_p):
                with open(core_p, encoding="utf-8", errors="replace") as f:
                    for ln in f:
                        cid = ln.strip().split("\t")[0]
                        if cid and not cid.startswith("#"):
                            species_core_ids[sp].add(cid)
            sp_qid = os.path.join(sdir, qid_name)
            if not os.path.isfile(global_qid_path) and os.path.isfile(sp_qid):
                with open(sp_qid, encoding="utf-8", errors="replace") as f:
                    for ln in f:
                        p = ln.rstrip("\n").split("\t")
                        if len(p) < 7:
                            continue
                        nid, sname = p[0].strip(), p[2].strip()
                        hog = _clean_val(p[6])
                        tx = nid.split("@@")[-1].strip() if "@@" in nid else ""
                        if tx:
                            species_taxid.setdefault(sp, tx)
                        species_protein_count[sp] += 1
                        if hog:
                            species_gene_hog[sp][sname] = hog
                        shortname_map[sname] = (sp, tx, hog)
                        sp_code = sp.split("_", 1)[0] if "_" in sp else ""
                        if sp_code.startswith("A") and len(sp_code) == 4:
                            shortname_map.setdefault(f"__PREFIX__{sp_code}", (sp, tx, ""))

        # Load built-in REvolutionH-tl query_orthology & native timeHGT
        gene_ortho, sp_ortho_summary, time_hgt_map = _load_builtin_orthology_and_timehgt(
            source_dir, exclude_sp, exclude_tx
        )
        # Backfill any missing gene -> HOG entries from query_orthology
        for sn, oinfo in gene_ortho.items():
            sp = oinfo.get("species", "")
            hg = oinfo.get("hog", "")
            if sp and hg and sn not in species_gene_hog[sp]:
                species_gene_hog[sp][sn] = hg

        # Supplement query-limited fastoma_ref results with the measured BUSCO and
        # recipient search against the same database, keyed by the FASTA header.
        full_hogs = os.path.join(source_dir, "query_orthology", "figure1_proteome_hogs.tsv")
        if os.path.isfile(full_hogs):
            by_code = {sp.split("_", 1)[0]: sp for sp in filtered_species}
            with open(full_hogs, encoding="utf-8") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    protein, hog = row["qseqid"], row["hogid"]
                    code, bare = protein.split("_", 1)
                    if code in by_code and hog.startswith("HOG:"):
                        lookup = species_gene_hog[by_code[code]]
                        lookup[protein] = lookup[bare] = hog

        records_by_species = defaultdict(list)
        if layout_mode == "global_interim":
            recs, qc = parse_hgt_table(
                global_hgt_path,
                shortname_to_species=shortname_map,
                exclude_species=exclude_sp,
                exclude_taxids=exclude_tx,
                deduplicate_genes=True,
            )
            qc_total.update(qc)
            allowed = set(filtered_species)
            for r in recs:
                if r["species"] in allowed:
                    records_by_species[r["species"]].append(r)
                    if r["taxid"] and r["species"] not in species_taxid:
                        species_taxid[r["species"]] = r["taxid"]
        else:
            for sp in filtered_species:
                info_p = os.path.join(source_dir, sp + "_dir", hgtinfo_name)
                recs, qc = parse_hgt_table(
                    info_p,
                    shortname_to_species=shortname_map,
                    species_override=sp,
                    exclude_species=exclude_sp,
                    exclude_taxids=exclude_tx,
                    deduplicate_genes=True,
                )
                qc_total.update(qc)
                if recs and recs[0]["taxid"] in exclude_tx:
                    qc_total["excluded_species_dirs"] += 1
                    continue
                for r in recs:
                    if not r["hog"]:
                        r["hog"] = species_gene_hog[sp].get(r["shortname"], "")
                    if r["taxid"] and sp not in species_taxid:
                        species_taxid[sp] = r["taxid"]
                records_by_species[sp] = recs

        # Merge optional rescued/supplement HGT table (e.g. CA / AIH / Fig 5 wet-lab rescued candidates)
        supp_candidates = [
            supplement_hgt,
            os.path.join(source_dir, "supplement_hgt.tsv"),
            os.path.join(source_dir, "supplement_rescued_hgt.tsv"),
            os.path.join(parent_ws, "ca_rescue_audit", "rescued_hgt_supplement.tsv"),
        ]
        for sp_path in supp_candidates:
            if sp_path and os.path.isfile(sp_path):
                s_recs, s_qc = parse_hgt_table(
                    sp_path,
                    shortname_to_species=shortname_map,
                    exclude_species=exclude_sp,
                    exclude_taxids=exclude_tx,
                    deduplicate_genes=True,
                )
                qc_total["supplement_rescued_genes"] += len(s_recs)
                allowed = set(filtered_species)
                for sr in s_recs:
                    sp_target = sr["species"]
                    if sp_target not in allowed:
                        continue
                    sr_bare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", sr["shortname"])
                    if not sr["hog"]:
                        sr["hog"] = species_gene_hog[sp_target].get(sr["shortname"]) or species_gene_hog[sp_target].get(sr_bare, "")
                    cur_list = records_by_species[sp_target]
                    replaced = False
                    for idx_c, cr in enumerate(cur_list):
                        cr_bare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", cr["shortname"])
                        if cr["shortname"] == sr["shortname"] or cr_bare == sr_bare or cr["gene_name"] == sr["gene_name"]:
                            # Preserve rich functional terms from cr if sr lacks them, while updating rescued role/node/time
                            for fk in ("og1157", "eggnog", "panther", "superfamily", "interpro", "go", "kegg", "pfam", "ko", "hog"):
                                if not sr.get(fk) and cr.get(fk):
                                    sr[fk] = cr[fk]
                            cur_list[idx_c] = sr
                            replaced = True
                            break
                    if not replaced:
                        cur_list.append(sr)
                break

        # Backfill any missing functional annotations from global annotation ledger if present in workspace
        for cand_ann in (
            os.path.join(source_dir, "HGT_global.info.annotation.with_timeHGT.txt"),
            os.path.join(source_dir, "HGT_global.info.annotation.txt"),
            sibling_with_th,
            os.path.join(parent_ws, "data_arch124_interim", "HGT_global.info.annotation.txt"),
        ):
            if cand_ann and os.path.isfile(cand_ann):
                ann_recs, _ = parse_hgt_table(
                    cand_ann,
                    shortname_to_species=shortname_map,
                    exclude_species=exclude_sp,
                    exclude_taxids=exclude_tx,
                    deduplicate_genes=True,
                )
                ann_idx = {}
                for ar in ann_recs:
                    abare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", ar["shortname"])
                    ann_idx[(ar["species"], abare)] = ar
                    ann_idx[("", abare)] = ar
                for sp_k, rlist in records_by_species.items():
                    for r in rlist:
                        rbare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", r["shortname"])
                        ar = ann_idx.get((sp_k, rbare)) or ann_idx.get(("", rbare))
                        if ar:
                            for fk in ("og1157", "eggnog", "panther", "superfamily", "interpro", "go", "kegg", "pfam", "ko"):
                                if not r.get(fk) and ar.get(fk):
                                    r[fk] = ar[fk]
                break

        # Attach timeHGT intervals & query_orthology metadata to every HGT record
        n_timehgt_attached = 0
        for sp, rlist in records_by_species.items():
            for r in rlist:
                r_bare = re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", r["shortname"])
                if r.get("time_hgt") is None:
                    qualified = sp.split("_", 1)[0] + "_" + r_bare
                    th = time_hgt_map.get(r["gene_name"]) or time_hgt_map.get(qualified)
                    if th is None and not os.path.isfile(os.path.join(source_dir, "calibration.json")):
                        th = time_hgt_map.get(r["shortname"]) or time_hgt_map.get(r_bare)
                    if th:
                        r["time_hgt"], r["time_hgt_younger"], r["time_hgt_older"], r["time_hgt_raw"] = th
                if r.get("time_hgt") is not None:
                    n_timehgt_attached += 1
                qualified = sp.split("_", 1)[0] + "_" + r_bare
                oinfo = gene_ortho.get(qualified) or gene_ortho.get(r["shortname"]) or gene_ortho.get(r_bare)
                if oinfo and oinfo["species"] != sp:
                    oinfo = None
                if oinfo:
                    r["ortho_group_id"] = oinfo["ortho_group_id"]
                    r["duplication_class"] = oinfo["duplication_class"]
                    r["in_paralog_copy_n"] = oinfo["in_paralog_copy_n"]
                    r["hog_copy_n"] = oinfo["hog_copy_n"]
                    r["ortholog_species_n"] = oinfo["ortholog_species_n"]
                    if not r.get("hog") and oinfo.get("hog"):
                        r["hog"] = oinfo["hog"]
        qc_total["records_with_timeHGT"] = n_timehgt_attached
        qc_total["orthology_typed_genes"] = len({id(v) for v in gene_ortho.values()})

        final_species = [
            sp for sp in filtered_species
            if species_taxid.get(sp, "") not in exclude_tx
        ]
        final_set = set(final_species)
        clean_taxid = {sp: tx for sp, tx in species_taxid.items() if sp in final_set and tx not in exclude_tx}
        clean_prot = {sp: cnt for sp, cnt in species_protein_count.items() if sp in final_set}
        clean_core = {sp: s for sp, s in species_core_ids.items() if sp in final_set}
        clean_ghog = {sp: d for sp, d in species_gene_hog.items() if sp in final_set}
        clean_recs = defaultdict(list, {sp: rl for sp, rl in records_by_species.items() if sp in final_set})
        clean_sp_ortho = {sp: d for sp, d in sp_ortho_summary.items() if sp in final_set}

        return cls(
            source_dir=source_dir,
            species_list=final_species,
            species_taxid=clean_taxid,
            species_protein_count=clean_prot,
            species_core_ids=clean_core,
            species_gene_hog=clean_ghog,
            records_by_species=clean_recs,
            qc_summary=dict(qc_total),
            layout_mode=layout_mode,
            gene_orthology=gene_ortho,
            species_orthology_summary=clean_sp_ortho,
        )

    def resolve_effective_role(self, rec, infer_unresolved_receptor=False):
        r = rec.get("role", "unresolved")
        if r in ("asReceptor", "asDonor"):
            return r
        if r == "unresolved" and infer_unresolved_receptor and _looks_exogenous_partner(
                rec.get("donor_node"), rec.get("msmh_out")):
            return "asReceptor"
        return "unresolved"

    def group_id_for_record(self, rec, group_by="auto"):
        if group_by == "ortho_group":
            return rec.get("ortho_group_id") or rec.get("hog") or ""
        if group_by == "hog":
            return rec.get("hog") or ""
        if group_by == "og1157":
            return rec.get("og1157") or rec.get("hog") or ""
        if group_by == "superfamily":
            return rec.get("superfamily") or ""
        if group_by == "eggnog":
            eg = rec.get("eggnog") or ""
            return eg.split("@")[0].split(",")[0] if eg else ""
        eg = rec.get("eggnog") or ""
        eg_root = eg.split("@")[0].split(",")[0] if eg else ""
        return rec.get("hog") or rec.get("og1157") or eg_root or rec.get("superfamily") or rec.get("panther") or ""

    def materialize_standard_dirs(self, out_root):
        os.makedirs(out_root, exist_ok=True)
        hdr = (
            "#GeneName\tShortname\tRole\tDonorNode\tDNtime\tReceptorNode\tRNtime\ttimeHGT\t"
            "MSMH_OUT\tMSMH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\tOG1157Term\t"
            "EGGNOGTerm\tPANTHERTerm\tSuperFamilyTerm\tInterproscanTerm\tGOTerm\tKEGGTerm\tPfamTerm\tKO\n"
        )
        def fmt_pair(a, b):
            if a is None:
                return "NA"
            return f"{a}({b})" if b is not None else str(a)

        for sp in self.species_list:
            sdir = os.path.join(out_root, sp + "_dir")
            os.makedirs(sdir, exist_ok=True)
            with open(os.path.join(sdir, "HGT_final_info.txt"), "w", encoding="utf-8") as wf:
                wf.write(hdr)
                for r in self.records_by_species.get(sp, []):
                    th_str = r.get("time_hgt_raw") or (str(r["time_hgt"]) if r.get("time_hgt") is not None else "NA")
                    row = [
                        r["gene_name"],
                        r["shortname"],
                        r["role"],
                        r["donor_node"] or "NA",
                        str(r["dn_time"]) if r["dn_time"] is not None else "NA",
                        r["receptor_node"] or "NA",
                        str(r["rn_time"]) if r["rn_time"] is not None else "NA",
                        th_str,
                        r["msmh_out"] or "NA",
                        r["mmsh_in"] or "NA",
                        fmt_pair(r["ai"], r["che"]),
                        fmt_pair(r["hu"], r["chs"]),
                        fmt_pair(r["hbl"], r["chbl"]),
                        r["node_level"] or "NA",
                        r["og1157"] or "NA",
                        r["eggnog"] or "NA",
                        r["panther"] or "NA",
                        r["superfamily"] or "NA",
                        r["interpro"] or "NA",
                        r["go"] or "NA",
                        r["kegg"] or "NA",
                        r["pfam"] or "NA",
                        r["ko"] or "NA",
                    ]
                    wf.write("\t".join(row) + "\n")
            if self.species_core_ids.get(sp):
                with open(os.path.join(sdir, "COREids.txt"), "w", encoding="utf-8") as cf:
                    for cid in sorted(self.species_core_ids[sp]):
                        cf.write(cid + "\n")
            if self.species_gene_hog.get(sp):
                tx = self.species_taxid.get(sp, "0")
                with open(os.path.join(sdir, "Query_sequences_id.txt"), "w", encoding="utf-8") as qf:
                    for i, (sn, hg) in enumerate(self.species_gene_hog[sp].items()):
                        qf.write(f"n__{i}@@{tx}\t{sp}.{sn}@@{tx}\t{sn}\t{sp}.faa\t{sp}\tMULTISEQS\t{hg}\tNA\n")
        return out_root
