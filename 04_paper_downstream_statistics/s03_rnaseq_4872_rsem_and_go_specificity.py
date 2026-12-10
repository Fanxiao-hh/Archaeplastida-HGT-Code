#!/usr/bin/env python3
"""transcriptome_harvester.py — Multi-Phylum Transcriptome Vault Matcher, Public NCBI GEO/SRA &
EBI Expression Atlas Auto-Harvester, and HGT vs. CORE Expression Domestication Analytics Engine.

Part of AcrossGenomes v2.0 & AcrossGenomes Agent Writing Module (Weapon A).
100% deterministic statistics, zero hallucination, read-only safe on local/remote vaults.
"""

from __future__ import annotations

import argparse
import csv
import glob
import gzip
import io
import json
import math
import os
import re
import statistics
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

try:
    from scipy import stats as scipy_stats
except ImportError:
    scipy_stats = None

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_VAULT_JSON = os.path.join(HERE, "TRANSCRIPTOME_VAULT_CATALOG.json")
DEFAULT_ARCH124_EXPR_TSV = os.path.join(HERE, "arch124_real_expression.tsv")
DEFAULT_TABLE_S8_XLSX = "data/imeta_revision_inputs S8.xlsx"
DEFAULT_TAXDUMP_DIR = "data/cohort_123_M3_clean"

NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EBI_GXA_EXPERIMENTS_URL = "https://www.ebi.ac.uk/gxa/json/experiments"
EBI_GXA_TPM_TEMPLATE = (
    "https://www.ebi.ac.uk/gxa/experiments-content/{accession}/resources/"
    "ExperimentDownloadSupplier.RnaSeqBaseline/tpms.tsv"
)
NCBI_GEO_RNASEQ_COUNTS_TEMPLATE = (
    "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={gse}&format=file"
)


# ---------------------------------------------------------------------------
# 1. Mathematical & Statistical Primitives (Mean, CV, Yanai's tau, Wilcoxon)
# ---------------------------------------------------------------------------

def compute_yanai_tau(tpm_values: Sequence[float], log_transform: bool = True) -> float:
    """Compute Yanai's tissue/condition specificity index tau in [0, 1] (Yanai et al. 2005 Bioinformatics).
    tau -> 0 indicates broad housekeeping-like expression; tau -> 1 indicates strict condition/tissue specificity.
    """
    n = len(tpm_values)
    if n <= 1:
        return 0.0
    xs = [math.log2(max(0.0, float(v)) + 1.0) if log_transform else max(0.0, float(v)) for v in tpm_values]
    x_max = max(xs)
    if x_max <= 1e-12:
        return 1.0
    return float(sum(1.0 - (x / x_max) for x in xs) / (n - 1))


def summarize_gene_expression_vector(tpm_values: Sequence[float], tau_threshold: float = 0.80) -> Dict[str, Any]:
    """Compute mean TPM, log2(mean_TPM+1), CV, Yanai's tau, tissue-specific flag, and unexpressed flag."""
    vals = [max(0.0, float(v)) for v in tpm_values if v is not None and math.isfinite(float(v))]
    k = len(vals)
    if k == 0:
        return {
            "n_samples": 0,
            "mean_tpm": 0.0,
            "log2_mean_tpm": 0.0,
            "cv": 0.0,
            "tau": 1.0,
            "is_specific": 1,
            "is_unexpressed": 1,
        }
    mean_tpm = sum(vals) / k
    log2_mean = math.log2(mean_tpm + 1.0)
    if k >= 2 and mean_tpm > 1e-9:
        var = sum((v - mean_tpm) ** 2 for v in vals) / (k - 1)
        cv = math.sqrt(max(0.0, var)) / mean_tpm
        tau = compute_yanai_tau(vals, log_transform=True)
    else:
        cv = 0.0
        tau = 1.0 if mean_tpm < 1.0 else 0.0
    return {
        "n_samples": k,
        "mean_tpm": round(mean_tpm, 4),
        "log2_mean_tpm": round(log2_mean, 5),
        "cv": round(cv, 5),
        "tau": round(tau, 5),
        "is_specific": 1 if tau >= tau_threshold else 0,
        "is_unexpressed": 1 if mean_tpm < 1.0 else 0,
    }


def _mannwhitney_summary(vec_hgt: Sequence[float], vec_core: Sequence[float]) -> Dict[str, Any]:
    h = [float(x) for x in vec_hgt if x is not None and math.isfinite(float(x))]
    c = [float(x) for x in vec_core if x is not None and math.isfinite(float(x))]
    if not h or not c:
        return {"n_hgt": len(h), "n_core": len(c), "p_value": None}
    res: Dict[str, Any] = {
        "n_hgt": len(h),
        "n_core": len(c),
        "hgt_mean": round(statistics.mean(h), 5),
        "core_mean": round(statistics.mean(c), 5),
        "hgt_median": round(statistics.median(h), 5),
        "core_median": round(statistics.median(c), 5),
        "log2_core_over_hgt": round(
            math.log2((max(0.0, statistics.mean(c)) + 1e-3) / (max(0.0, statistics.mean(h)) + 1e-3)), 5
        ),
    }
    if scipy_stats is not None and len(h) >= 2 and len(c) >= 2:
        u_stat, p_val = scipy_stats.mannwhitneyu(h, c, alternative="two-sided")
        cliffs_delta = (2.0 * float(u_stat)) / (len(h) * len(c)) - 1.0
        res["mannwhitney_u"] = float(u_stat)
        res["p_value"] = float(p_val)
        res["cliffs_delta"] = round(cliffs_delta, 5)
    return res


# ---------------------------------------------------------------------------
# 2. Local Taxonomy & Multi-Phylum Transcriptome Vault Matcher
# ---------------------------------------------------------------------------

def resolve_taxon_local(query: str, taxdump_dir: str = DEFAULT_TAXDUMP_DIR) -> Dict[str, str]:
    """Resolve species name <-> NCBI TaxID from local nodes.dmp / names.dmp if available."""
    q = (query or "").strip()
    if not q:
        return {"query": "", "taxid": "", "scientific_name": ""}
    names_dmp = os.path.join(taxdump_dir, "names.dmp")
    is_num = q.isdigit()
    if not os.path.isfile(names_dmp):
        return {"query": q, "taxid": q if is_num else "", "scientific_name": "" if is_num else q}

    q_low = q.lower().replace("_", " ")
    sci_by_tid: Dict[str, str] = {}
    matched_tid = q if is_num else ""
    with open(names_dmp, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            parts = [p.strip() for p in ln.split("|")]
            if len(parts) < 4:
                continue
            tid, name_txt, _, name_cls = parts[0], parts[1], parts[2], parts[3]
            if name_cls == "scientific name":
                sci_by_tid[tid] = name_txt
            if not matched_tid and name_txt.lower() == q_low:
                matched_tid = tid
    return {
        "query": q,
        "taxid": matched_tid,
        "scientific_name": sci_by_tid.get(matched_tid, "" if is_num else q.replace("_", " ")),
    }


def match_local_vault(
    species_query: str,
    vault_json: str = DEFAULT_VAULT_JSON,
    table_s8_xlsx: str = DEFAULT_TABLE_S8_XLSX,
    taxdump_dir: str = DEFAULT_TAXDUMP_DIR,
) -> Dict[str, Any]:
    """Search local curated Transcriptome Vault (`TRANSCRIPTOME_VAULT_CATALOG.json`) & `Table S8.xlsx`."""
    tax_info = resolve_taxon_local(species_query, taxdump_dir=taxdump_dir)
    q_raw = (species_query or "").strip().lower()
    q_norm = q_raw.replace("_", " ")
    q_us = q_norm.replace(" ", "_")
    tid = tax_info.get("taxid", "")
    sci_low = tax_info.get("scientific_name", "").lower()

    vault_hits: List[Dict[str, Any]] = []
    vault_total = 0
    vault_phyla_summary: Dict[str, int] = {}
    if os.path.isfile(vault_json):
        with open(vault_json, encoding="utf-8") as fh:
            vdoc = json.load(fh)
        datasets = vdoc.get("datasets", vdoc if isinstance(vdoc, list) else [])
        vault_total = len(datasets)
        vault_phyla_summary = vdoc.get("summary_by_phylum", {})
        for entry in datasets:
            e_tid = str(entry.get("taxid") or "")
            e_sp = str(entry.get("species") or "").lower()
            e_dir = str(entry.get("vault_dir_name") or "").lower()
            e_code = str(entry.get("arch124_code") or "").lower()
            if (
                not q_raw
                or (tid and e_tid == tid)
                or (sci_low and sci_low in e_sp)
                or q_norm in e_sp
                or q_us in e_dir
                or q_raw == e_code
            ):
                vault_hits.append(entry)

    s8_hits: List[Dict[str, Any]] = []
    if os.path.isfile(table_s8_xlsx):
        try:
            import openpyxl
            wb = openpyxl.load_workbook(table_s8_xlsx, read_only=True)
            ws = wb[wb.sheetnames[0]]
            for idx, row in enumerate(ws.iter_rows(values_only=True)):
                if idx < 2 or not row or not row[0]:
                    continue
                sp_clean = str(row[0]).replace("_RNA-seq_results", "").strip()
                sp_space = sp_clean.replace("_", " ")
                if not q_raw or q_norm in sp_space.lower() or (sci_low and sci_low in sp_space.lower()):
                    runs = [str(c).strip() for c in row[1:] if c and str(c).strip()]
                    s8_hits.append({
                        "species": sp_space,
                        "sra_run_count": len(runs),
                        "sample_runs_with_condition": runs[:8],
                    })
            wb.close()
        except Exception:
            pass

    return {
        "resolved_taxon": tax_info,
        "vault_catalog_path": vault_json,
        "vault_total_entries": vault_total,
        "vault_summary_by_phylum": vault_phyla_summary,
        "vault_matched_count": len(vault_hits),
        "vault_matches": vault_hits[:25],
        "table_s8_matches": s8_hits[:15],
    }


# ---------------------------------------------------------------------------
# 3. Live Public Database Harvester (NCBI GEO / SRA E-Utilities + EBI Atlas)
# ---------------------------------------------------------------------------

def _http_get_json(url: str, timeout: int = 10) -> Any:
    req = urllib.request.Request(url, headers={"User-Agent": "AcrossGenomes-TranscriptomeHarvester/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def _http_get_text(url: str, timeout: int = 12) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "AcrossGenomes-TranscriptomeHarvester/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read()
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        return raw.decode("utf-8", errors="replace")


def query_public_transcriptome_apis(
    species_or_taxid: str,
    max_records: int = 10,
    ncbi_api_key: Optional[str] = None,
    download_matrix_dir: Optional[str] = None,
    timeout: int = 10,
) -> Dict[str, Any]:
    """Query NCBI GEO DataSets (`gds`), NCBI SRA (`sra`), and EBI Expression Atlas REST APIs for a species/TaxID.
    Optionally downloads baseline TPM matrices from EBI Expression Atlas or NCBI GEO RNA-seq counts when available.
    """
    tax_info = resolve_taxon_local(species_or_taxid)
    tid = tax_info.get("taxid", "")
    sci_name = tax_info.get("scientific_name") or species_or_taxid.strip()
    api_Param = f"&api_key={urllib.parse.quote(ncbi_api_key)}" if ncbi_api_key else ""

    # If TaxID was given without local sci_name, query NCBI taxonomy esummary
    if (not sci_name or sci_name.isdigit()) and species_or_taxid.strip().isdigit():
        tid = species_or_taxid.strip()
        try:
            u_tax = f"{NCBI_EUTILS_BASE}/esummary.fcgi?db=taxonomy&id={tid}&retmode=json{api_Param}"
            td = _http_get_json(u_tax, timeout=timeout)
            rec = (td.get("result") or {}).get(tid) or {}
            if rec.get("scientificname"):
                sci_name = rec["scientificname"]
                tax_info["scientific_name"] = sci_name
        except Exception:
            pass

    org_clause = f"txid{tid}[Organism:exp]" if tid else f'"{sci_name}"[Organism]'
    result: Dict[str, Any] = {
        "query": species_or_taxid,
        "resolved_taxid": tid,
        "scientific_name": sci_name,
        "ncbi_geo": {"total_series": 0, "series": []},
        "ncbi_sra": {"total_runs": 0, "runs": []},
        "ebi_expression_atlas": {"total_experiments": 0, "experiments": []},
        "downloaded_matrices": [],
    }

    # 3A. NCBI GEO DataSets (db=gds, GSE series with high-throughput RNA-seq)
    try:
        gds_term = urllib.parse.quote(
            f'{org_clause} AND "gse"[Entry Type] AND '
            f'("expression profiling by high throughput sequencing"[DataSet Type] OR "rna-seq"[All Fields])'
        )
        es_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi?db=gds&term={gds_term}&retmax={max_records}&retmode=json{api_Param}"
        es = (_http_get_json(es_url, timeout=timeout).get("esearchresult") or {})
        result["ncbi_geo"]["total_series"] = int(es.get("count") or 0)
        id_list = es.get("idlist") or []
        if id_list:
            sum_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi?db=gds&id={','.join(id_list)}&retmode=json{api_Param}"
            sdoc = (_http_get_json(sum_url, timeout=timeout).get("result") or {})
            for gid in id_list:
                it = sdoc.get(gid) or {}
                gse_acc = it.get("accession", "")
                supp_ftp = it.get("ftplink", "")
                result["ncbi_geo"]["series"].append({
                    "gds_uid": gid,
                    "accession": gse_acc,
                    "title": it.get("title", ""),
                    "n_samples": it.get("n_samples", 0),
                    "bioproject": it.get("bioproject", ""),
                    "ftp_suppl_link": supp_ftp,
                    "ncbi_rnaseq_tpm_url": (
                        f"https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={gse_acc}&format=file"
                        if gse_acc.startswith("GSE") else ""
                    ),
                })
    except Exception as exc:
        result["ncbi_geo"]["note"] = f"GEO query unavailable/timeout: {exc}"

    # 3B. NCBI SRA RNA-seq runs (db=sra)
    try:
        sra_term = urllib.parse.quote(
            f'{org_clause} AND "biomol rna"[Properties] AND "strategy rna seq"[Properties]'
        )
        sra_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi?db=sra&term={sra_term}&retmax={max_records}&retmode=json{api_Param}"
        es_sra = (_http_get_json(sra_url, timeout=timeout).get("esearchresult") or {})
        result["ncbi_sra"]["total_runs"] = int(es_sra.get("count") or 0)
        sra_ids = es_sra.get("idlist") or []
        if sra_ids:
            sum_sra_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi?db=sra&id={','.join(sra_ids)}&retmode=json{api_Param}"
            sra_doc = (_http_get_json(sum_sra_url, timeout=timeout).get("result") or {})
            for sid in sra_ids:
                it = sra_doc.get(sid) or {}
                expxml = it.get("expxml", "")
                runs_xml = it.get("runs", "")
                srr_list = re.findall(r'acc="([SED]RR\d+)"', runs_xml)
                title_m = re.search(r"<Title>(.*?)</Title>", expxml)
                plat_m = re.search(r'instrument_model="([^"]+)"', expxml)
                result["ncbi_sra"]["runs"].append({
                    "sra_uid": sid,
                    "run_accessions": srr_list,
                    "title": title_m.group(1) if title_m else "",
                    "instrument": plat_m.group(1) if plat_m else "",
                })
    except Exception as exc:
        result["ncbi_sra"]["note"] = f"SRA query unavailable/timeout: {exc}"

    # 3C. EBI Expression Atlas (Baseline & Differential TPM/FPKM matrices)
    try:
        sp_param = urllib.parse.quote(sci_name.lower())
        ebi_url = f"{EBI_GXA_EXPERIMENTS_URL}?species={sp_param}"
        ebi_doc = _http_get_json(ebi_url, timeout=timeout)
        raw_exps = ebi_doc.get("experiments") or []
        sci_low_q = sci_name.lower()
        exps = [
            e for e in raw_exps
            if sci_low_q in str(e.get("species") or "").lower()
            or (sci_low_q.split()[0] in str(e.get("species") or "").lower() and len(sci_low_q.split()) == 1)
        ]
        result["ebi_expression_atlas"]["total_experiments"] = len(exps)
        for ex in exps[:max_records]:
            acc = ex.get("experimentAccession", "")
            etype = ex.get("experimentType", "")
            is_base = "BASELINE" in etype.upper()
            tpm_url = EBI_GXA_TPM_TEMPLATE.format(accession=acc) if (acc and is_base) else ""
            entry_info = {
                "accession": acc,
                "type": etype,
                "description": ex.get("experimentDescription", ""),
                "number_of_assays": ex.get("numberOfAssays", 0),
                "baseline_tpm_tsv_url": tpm_url,
            }
            result["ebi_expression_atlas"]["experiments"].append(entry_info)
            # Optional auto-download of first EBI Baseline TPM matrix
            if download_matrix_dir and tpm_url and not result["downloaded_matrices"]:
                os.makedirs(download_matrix_dir, exist_ok=True)
                out_f = os.path.join(download_matrix_dir, f"{sci_name.replace(' ', '_')}_{acc}_tpms.tsv")
                try:
                    txt = _http_get_text(tpm_url, timeout=20)
                    if txt and "\t" in txt:
                        with open(out_f, "w", encoding="utf-8") as wf:
                            wf.write(txt)
                        result["downloaded_matrices"].append({"source": "EBI_Expression_Atlas", "accession": acc, "path": out_f})
                except Exception:
                    pass
    except Exception as exc:
        result["ebi_expression_atlas"]["note"] = f"EBI Atlas query unavailable/timeout: {exc}"

    return result


# ---------------------------------------------------------------------------
# 4. Matrix Parsers & HGT vs. CORE Expression Evolution Pipeline
# ---------------------------------------------------------------------------

def parse_expression_matrix_or_rsem_dir(
    input_path: str,
    tau_threshold: float = 0.80,
) -> Dict[str, Dict[str, Any]]:
    """Parse either:
    1) Directory of RSEM `*.genes.results` files (`gene_id`, `TPM` col 6)
    2) EBI Expression Atlas `tpms.tsv` (`Gene ID`, `Gene Name`, condition columns)
    3) Generic GEO/custom TSV/CSV gene x sample matrix OR pre-summarized `arch124_real_expression.tsv`.
    Returns `{gene_id: {mean_tpm, log2_mean_tpm, cv, tau, is_specific, is_unexpressed, n_samples, ...}}`.
    """
    gene_stats: Dict[str, Dict[str, Any]] = {}
    if os.path.isdir(input_path):
        rsem_files = sorted(glob.glob(os.path.join(input_path, "*.genes.results")))
        per_gene: Dict[str, List[float]] = defaultdict(list)
        for rf in rsem_files:
            with open(rf, encoding="utf-8", errors="replace") as fh:
                fh.readline()
                for ln in fh:
                    p = ln.rstrip("\r\n").split("\t")
                    if len(p) >= 6:
                        try:
                            per_gene[p[0].strip()].append(float(p[5]))
                        except ValueError:
                            continue
        n_runs = len(rsem_files)
        for gid, vec in per_gene.items():
            if len(vec) < n_runs:
                vec = vec + [0.0] * (n_runs - len(vec))
            gene_stats[gid] = summarize_gene_expression_vector(vec, tau_threshold=tau_threshold)
        return gene_stats

    if not os.path.isfile(input_path):
        raise FileNotFoundError(f"Expression input not found: {input_path}")

    op = gzip.open if input_path.endswith(".gz") else open
    with op(input_path, "rt", encoding="utf-8", errors="replace") as fh:
        header: Optional[List[str]] = None
        delim = "\t"
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            if header is None:
                delim = "\t" if "\t" in ln else ","
                header = [c.strip() for c in ln.rstrip("\r\n").split(delim)]
                h_low = [c.lower() for c in header]
                # Check if already pre-summarized (like arch124_real_expression.tsv)
                is_presummarized = ("mean_tpm" in h_low and "cv" in h_low)
                continue
            cols = ln.rstrip("\r\n").split(delim)
            if not cols or not cols[0].strip():
                continue
            if is_presummarized:
                row = {header[i].lower(): cols[i].strip() for i in range(min(len(header), len(cols)))}
                gid = row.get("shortname") or row.get("gene_id") or cols[0].strip()
                sp = row.get("species", "")
                key = f"{sp}::{gid}" if sp else gid
                l2m = float(row.get("mean_tpm") or 0.0)
                raw_m = float(row.get("raw_mean_tpm") or max(0.0, (2.0 ** l2m) - 1.0))
                tau_v = float(row.get("tau_specificity") or row.get("specificity") or 0.0)
                gene_stats[key] = {
                    "species": sp,
                    "gene_id": gid,
                    "gene_type": row.get("gene_type", ""),
                    "n_samples": int(float(row.get("n_sra_runs") or 1)),
                    "mean_tpm": raw_m,
                    "log2_mean_tpm": l2m,
                    "cv": float(row.get("cv") or 0.0),
                    "tau": tau_v,
                    "is_specific": int(float(row.get("specificity") or (1 if tau_v >= tau_threshold else 0))),
                    "is_unexpressed": int(float(row.get("unexpressed_flag") or (1 if raw_m < 1.0 else 0))),
                    "rn_time": float(row["rn_time"]) if row.get("rn_time") not in (None, "", "NA") else None,
                    "ks": float(row["ks"]) if row.get("ks") not in (None, "", "NA") else None,
                }
            else:
                gid = cols[0].strip()
                # EBI Atlas tpms.tsv has col 0 = Gene ID, col 1 = Gene Name, cols 2..N = numeric TPMs
                start_idx = 2 if (len(header) > 2 and header[1].lower() in ("gene name", "symbol", "description")) else 1
                vals = []
                for v in cols[start_idx:]:
                    v_s = v.strip()
                    if not v_s or v_s in ("NA", "NaN", "null"):
                        vals.append(0.0)
                    else:
                        try:
                            vals.append(float(v_s))
                        except ValueError:
                            pass
                if vals:
                    gene_stats[gid] = summarize_gene_expression_vector(vals, tau_threshold=tau_threshold)
    return gene_stats


def _read_id_set(path_or_csv: Optional[str]) -> set:
    if not path_or_csv:
        return set()
    if os.path.isfile(path_or_csv):
        with open(path_or_csv, encoding="utf-8", errors="replace") as fh:
            return {ln.strip().split()[0] for ln in fh if ln.strip() and not ln.startswith("#")}
    return {x.strip() for x in path_or_csv.split(",") if x.strip()}


def compare_hgt_vs_core_expression(
    expr_source: str,
    hgt_ids: Optional[Iterable[str]] = None,
    core_ids: Optional[Iterable[str]] = None,
    species_filter: str = "",
) -> Dict[str, Any]:
    """Compare HGT vs. CORE expression level, CV, Yanai's tau, silent fraction, and integration age trend."""
    stats_map = parse_expression_matrix_or_rsem_dir(expr_source)
    h_set = set(hgt_ids or ())
    c_set = set(core_ids or ())
    sp_kw = species_filter.strip().lower()

    h_rows, c_rows = [], []
    age_pts: List[Tuple[float, float]] = []

    for k, rec in stats_map.items():
        sp = str(rec.get("species", ""))
        if sp_kw and sp_kw not in sp.lower() and sp_kw not in k.lower():
            continue
        gid = rec.get("gene_id", k)
        raw_gid = re.sub(r"^A\d{3}_", "", gid)
        gtype = str(rec.get("gene_type", "")).lower()
        if gid in h_set or raw_gid in h_set or gtype == "hgt":
            h_rows.append(rec)
            if rec.get("rn_time") is not None and rec["rn_time"] > 0:
                age_pts.append((float(rec["rn_time"]), float(rec["log2_mean_tpm"])))
        elif gid in c_set or raw_gid in c_set or gtype == "core":
            c_rows.append(rec)

    temporal_trend: Dict[str, Any] = {"n_dated_hgt_genes": len(age_pts)}
    if len(age_pts) >= 5 and scipy_stats is not None:
        xs = [p[0] for p in age_pts]
        ys = [p[1] for p in age_pts]
        lr = scipy_stats.linregress(xs, ys)
        rho, p_rho = scipy_stats.spearmanr(xs, ys)
        temporal_trend.update({
            "ols_slope_per_mya": round(float(lr.slope), 6),
            "ols_intercept": round(float(lr.intercept), 5),
            "ols_r_square": round(float(lr.rvalue ** 2), 5),
            "ols_p_value": float(lr.pvalue),
            "spearman_rho": round(float(rho), 5),
            "spearman_p_value": float(p_rho),
        })

    return {
        "ok": True,
        "expression_source": expr_source,
        "species_filter": species_filter or "ALL",
        "n_hgt_matched": len(h_rows),
        "n_core_matched": len(c_rows),
        "log2_mean_tpm_comparison": _mannwhitney_summary(
            [r["log2_mean_tpm"] for r in h_rows], [r["log2_mean_tpm"] for r in c_rows]
        ),
        "cv_comparison": _mannwhitney_summary(
            [r["cv"] for r in h_rows], [r["cv"] for r in c_rows]
        ),
        "tau_specificity_comparison": _mannwhitney_summary(
            [r["tau"] for r in h_rows], [r["tau"] for r in c_rows]
        ),
        "silent_fraction": {
            "hgt_unexpressed_pct": round(100.0 * sum(r["is_unexpressed"] for r in h_rows) / max(1, len(h_rows)), 2),
            "core_unexpressed_pct": round(100.0 * sum(r["is_unexpressed"] for r in c_rows) / max(1, len(c_rows)), 2),
            "hgt_tissue_specific_pct": round(100.0 * sum(r["is_specific"] for r in h_rows) / max(1, len(h_rows)), 2),
            "core_tissue_specific_pct": round(100.0 * sum(r["is_specific"] for r in c_rows) / max(1, len(c_rows)), 2),
        },
        "temporal_domestication_curve": temporal_trend,
    }


def auto_harvest_and_compare(
    species_query: str = "Arabidopsis thaliana",
    expr_source: Optional[str] = None,
    hgt_ids_file: Optional[str] = None,
    core_ids_file: Optional[str] = None,
    check_online: bool = True,
    download_dir: Optional[str] = None,
) -> Dict[str, Any]:
    """End-to-end unified pipeline for AcrossGenomes Writing Module & MCP."""
    vault_res = match_local_vault(species_query)
    online_res = (
        query_public_transcriptome_apis(species_query, download_matrix_dir=download_dir)
        if check_online else {"queried": False}
    )

    active_expr = expr_source
    if not active_expr and os.path.isfile(DEFAULT_ARCH124_EXPR_TSV):
        # Use local pre-extracted Archaeplastida real RSEM matrix if species matches
        if vault_res["vault_matches"]:
            active_expr = DEFAULT_ARCH124_EXPR_TSV
    if not active_expr and online_res.get("downloaded_matrices"):
        active_expr = online_res["downloaded_matrices"][0]["path"]

    comp_res = None
    if active_expr and os.path.exists(active_expr):
        sp_filt = ""
        if active_expr == DEFAULT_ARCH124_EXPR_TSV and species_query.lower() not in ("all", "archaeplastida", ""):
            # Filter by matched arch124_code or species suffix
            for m in vault_res["vault_matches"]:
                if m.get("arch124_code"):
                    sp_filt = m["arch124_code"]
                    break
            if not sp_filt:
                sp_filt = species_query.split()[0]
        comp_res = compare_hgt_vs_core_expression(
            active_expr,
            hgt_ids=_read_id_set(hgt_ids_file),
            core_ids=_read_id_set(core_ids_file),
            species_filter=sp_filt,
        )

    return {
        "ok": True,
        "species_query": species_query,
        "local_vault": vault_res,
        "public_apis": online_res,
        "hgt_vs_core_comparison": comp_res,
    }


# ---------------------------------------------------------------------------
# 5. CLI Entrypoint
# ---------------------------------------------------------------------------

def build_cli() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="transcriptome_harvester",
        description="Multi-phylum Transcriptome Vault matcher, NCBI GEO/SRA & EBI Atlas harvester, and HGT vs CORE expression analyzer.",
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    s_v = sub.add_parser("vault-search", help="Search curated multi-phylum Transcriptome Vault & Table S8")
    s_v.add_argument("--query", default="", help="Species scientific name, TaxID, or A-code (empty for summary)")
    s_v.add_argument("--vault-json", default=DEFAULT_VAULT_JSON)

    s_h = sub.add_parser("harvest-online", help="Query live NCBI GEO/SRA E-Utilities & EBI Expression Atlas APIs")
    s_h.add_argument("--query", required=True, help="Species scientific name or NCBI TaxID (e.g. 'Arabidopsis thaliana' or '3702')")
    s_h.add_argument("--max-records", type=int, default=8)
    s_h.add_argument("--download-dir", default=None, help="Optional directory to auto-download EBI Atlas baseline tpms.tsv")

    s_c = sub.add_parser("compare-hgt-core", help="Compute HGT vs CORE expression Mean, CV, Yanai's tau & temporal curve")
    s_c.add_argument("--expr", default=DEFAULT_ARCH124_EXPR_TSV, help="Expression matrix TSV/CSV or RSEM results directory")
    s_c.add_argument("--hgt-ids", default=None, help="Optional file or comma-list of HGT gene/protein IDs")
    s_c.add_argument("--core-ids", default=None, help="Optional file or comma-list of CORE gene/protein IDs")
    s_c.add_argument("--species", default="", help="Optional species code/name filter (e.g. A044)")
    s_c.add_argument("--out-json", default=None)

    s_a = sub.add_parser("auto", help="Run full Vault-first + GEO/SRA/Atlas fallback + HGT vs CORE comparison")
    s_a.add_argument("--query", default="Arabidopsis thaliana")
    s_a.add_argument("--no-online", action="store_true")
    s_a.add_argument("--download-dir", default=None)
    s_a.add_argument("--out-json", default=None)

    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_cli().parse_args(argv)
    if args.cmd == "vault-search":
        out = match_local_vault(args.query, vault_json=args.vault_json)
    elif args.cmd == "harvest-online":
        out = query_public_transcriptome_apis(args.query, max_records=args.max_records, download_matrix_dir=args.download_dir)
    elif args.cmd == "compare-hgt-core":
        out = compare_hgt_vs_core_expression(
            args.expr,
            hgt_ids=_read_id_set(args.hgt_ids),
            core_ids=_read_id_set(args.core_ids),
            species_filter=args.species,
        )
        if args.out_json:
            with open(args.out_json, "w", encoding="utf-8") as wf:
                json.dump(out, wf, ensure_ascii=False, indent=2)
    elif args.cmd == "auto":
        out = auto_harvest_and_compare(
            species_query=args.query,
            check_online=not args.no_online,
            download_dir=args.download_dir,
        )
        if args.out_json:
            with open(args.out_json, "w", encoding="utf-8") as wf:
                json.dump(out, wf, ensure_ascii=False, indent=2)
    else:
        return 1

    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
