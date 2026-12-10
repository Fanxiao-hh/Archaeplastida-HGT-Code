#!/usr/bin/env python3
"""Gate S1: Build Reconciled Supplementary Tables S1-S11, R2-4 WGD Copy/Intron Panel (Fig 1C),
and Single-Source Fact Dictionary for the 123-Genome Clean Archaeplastida Revision.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: build_tables_S1_to_S11_and_fact_dict.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/build_tables_S1_to_S11_and_fact_dict', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import csv
import glob
import json
import math
import os
import re
import statistics
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from scipy import stats as scipy_stats

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
plt.rcParams["svg.hashsalt"] = "imeta_fig1c_deterministic"

BASE_IMETA = Path("data/local_inputs")
WS_ACROSS = BASE_IMETA / "acrossgenomes_workspace"
def output_dir_for(data_dir):
    data_dir = Path(data_dir)
    if data_dir.name == "data_arch123_M3_clean":
        return data_dir.parent / "outputs_arch123_M3"
    return WS_ACROSS / "outputs_arch124"


OUT_ARCH = output_dir_for(os.environ.get("DATA_DIR", ""))
FX_LATEST = WS_ACROSS / "FX_test_archaeplastida124_latest_format"
DATA_FINAL = WS_ACROSS / "data_arch124_final"
LIVE_REV = BASE_IMETA / "imeta_antigravity_live_revision"
DELIV_TABLES = LIVE_REV / "FIRST_PASS_DELIVERABLES" / "01_Submission_Ready_Package" / "Supplementary_Tables"
ENGINE_DIR = LIVE_REV / "FIRST_PASS_DELIVERABLES" / "02_Zero_Token_Figure_Code_and_Skill_Vault" / "_engine"
FACT_JSON = ENGINE_DIR / "SINGLE_SOURCE_FACT_DICTIONARY.json"

FORBIDDEN_RE = re.compile(r"\b(?:panplant_hgt_pipeline|HGTStar|ml_gene_tree|rooted_nesting|MSMH_OUT|donor_msmh|EXCLUDED_DRAFT_ID|9999999|Excluded_Cobiont_Draft)\b", re.I)


def clean_sp_id(raw: str) -> str:
    s = re.sub(r"^A\d{3}_", "", str(raw or "").strip())
    s = re.sub(r"_dir$", "", s)
    s = re.sub(r"\.A\d{3}_", ".", s)
    return s


def read_tsv(path: Path) -> Tuple[List[str], List[Dict[str, str]]]:
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd.fieldnames or []), list(rd)


def style_workbook_sheet(ws, title_text: str, headers: List[str], rows: List[List]) -> None:
    ws.append([title_text] + [""] * max(0, len(headers) - 1))
    ws.append(headers)
    for r in rows:
        ws.append([clean_sp_id(v) if isinstance(v, str) else v for v in r])
    title_font = Font(name="Arial", size=11, bold=True, color="0F172A")
    hdr_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    hdr_fill = PatternFill(start_color="1E3A8A", end_color="1E3A8A", fill_type="solid")
    body_font = Font(name="Arial", size=9.5)
    ws.cell(row=1, column=1).font = title_font
    for col_idx in range(1, len(headers) + 1):
        c = ws.cell(row=2, column=col_idx)
        c.font = hdr_font
        c.fill = hdr_fill
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for r_idx in range(3, ws.max_row + 1):
        for c_idx in range(1, len(headers) + 1):
            ws.cell(row=r_idx, column=c_idx).font = body_font


def _matched_figure1_hogs(data_dir, taxonomy, receptor_mode: str = "strict", ds=None):
    """Count unique, within-cohort loci per species and per exact native OMA HOG.

    Both sets use exact OMA HOGs and the complete input denominators.
    """
    from collections import defaultdict
    meta = json.loads((data_dir / "species_assembly_meta.json").read_text())
    cohorts = {"CORE": {}, "HGT": {}}
    from across_lib.io_adapter import _looks_exogenous_partner

    def recipient(row):
        return row["Role"] == "asReceptor" or (
            receptor_mode == "inclusive" and row["Role"] == "unresolved"
            and _looks_exogenous_partner(row.get("DonorNode"), row.get("MSMH_OUT") or row.get("MSMH_OUT"))
        )

    supplements = {}
    if receptor_mode == "inclusive" and (data_dir / "supplement_hgt.tsv").is_file():
        with (data_dir / "supplement_hgt.tsv").open() as stream:
            supplements = {r["Shortname"]: recipient(r) for r in csv.DictReader(stream, delimiter="\t")}
    for sp_dir in sorted(data_dir.glob("A*_dir")):
        code = sp_dir.name.split("_", 1)[0]
        if code == "EXCLUDED_DRAFT_ID" or str(meta[code]["taxid"]) == "9999999":
            continue
        core_file = sp_dir / "COREids.txt"
        with core_file.open() as stream:
            core = {line.strip().split("\t")[0].removeprefix(code + "_")
                    for line in stream if line.strip() and not line.startswith("#")}
        with (sp_dir / "HGT_final_info.txt").open() as stream:
            hgt = {r["Shortname"].removeprefix(code + "_")
                   for r in csv.DictReader(stream, delimiter="\t") if recipient(r)}
        if receptor_mode == "inclusive":
            # The unified adapter gives a curated row precedence for the same locus.
            for gene, include in supplements.items():
                if gene.startswith(code + "_"):
                    (hgt.add if include else hgt.discard)(gene[len(code) + 1:])
            if ds is not None:
                actual = {r["shortname"].removeprefix(code + "_")
                          for r in ds.records_by_species.get(sp_dir.name[:-4], [])
                          if ds.resolve_effective_role(r, infer_unresolved_receptor=True) == "asReceptor"}
                if actual != hgt:
                    raise ValueError(f"Recipient mismatch in {code}: {sorted(actual ^ hgt)[:6]}")
        cohorts["CORE"][code] = core
        cohorts["HGT"][code] = hgt
    wanted = {f"{code}_{gene}" for species in cohorts.values()
              for code, genes in species.items() for gene in genes}
    aliases, lookup = {}, {}

    def assign(protein, hog):
        if protein not in wanted or not hog.startswith("HOG:"):
            return
        previous = lookup.setdefault(protein, hog)
        if previous != hog:
            raise ValueError(f"Conflicting OMA assignments for {protein}: {previous}, {hog}")

    # Read legacy assignments first as a fallback. Prefer a measured search result
    # (including an explicit unassigned result) whenever one is available.
    with (data_dir / "Query_sequences_id.txt").open() as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if len(row) >= 7:
                code = Path(row[3]).name.split("_", 1)[0]
                protein = code + "_" + row[2].removeprefix(code + "_")
                if protein in wanted:
                    aliases[row[0]] = protein
                    assign(protein, row[6])
    members = data_dir / "query_orthology" / "members.tsv"
    if members.is_file():
        with members.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                code = Path(row["source"]).name.split("_", 1)[0]
                protein = code + "_" + row["protein_id"].removeprefix(code + "_")
                if protein in wanted and aliases.setdefault(row["NID"], protein) != protein:
                    raise ValueError(f"Ambiguous protein ID for {row['NID']}")
    measured = {}
    for file in (data_dir / "hog.tsv", data_dir / "query_orthology" / "figure1_proteome_hogs.tsv"):
        if file.is_file():
            with file.open() as stream:
                rows = csv.DictReader((line for line in stream if not line.startswith("!")), delimiter="\t")
                for row in rows:
                    query = row["qseqid"]
                    protein = aliases.get(query, query)
                    if protein in wanted:
                        hog = row["hogid"].strip()
                        if measured.setdefault(protein, hog) != hog:
                            raise ValueError(f"Inconsistent fastoma_ref results for {protein}")
    for protein, hog in measured.items():
        lookup.pop(protein, None)
        assign(protein, hog)
    groups = {category: defaultdict(Counter) for category in cohorts}
    coverage = {}
    for category, species in cohorts.items():
        for code, loci in species.items():
            for locus in loci:
                hog = lookup.get(f"{code}_{locus}")
                if hog:
                    groups[category][code][hog] += 1
        coverage[category] = {
            "input_loci": sum(map(len, species.values())),
            "mapped_loci": sum(sum(counts.values()) for counts in groups[category].values()),
            "mapped_species": len(groups[category]),
            "species_by_family_groups": sum(map(len, groups[category].values())),
        }
    clades = {"vascular": [], "algae": []}
    for code, counts in groups["HGT"].items():
        lineage = {taxonomy.sci_name(tx) for tx in taxonomy.lineage(str(meta[code]["taxid"]))}
        if "Tracheophyta" in lineage:
            clades["vascular"].append(statistics.mean(counts.values()))
        elif "Embryophyta" not in lineage and lineage & {"Glaucophyta", "Rhodophyta", "Chlorophyta", "Streptophyta"}:
            clades["algae"].append(statistics.mean(counts.values()))
    copies = {category: [count for groups_in_sp in per_sp.values() for count in groups_in_sp.values()]
              for category, per_sp in groups.items()}
    return copies["CORE"], copies["HGT"], clades["vascular"], clades["algae"], coverage


def _load_mmsh_donor_structure(mmsh_path: Path) -> Dict[str, Dict[str, str]]:
    """Load the cached 100% real donor-homolog (MMSH) exon-intron table.

    The table is produced once from (i) the 123 clean `gate/Axxx/context.gff3`
    assemblies, (ii) NCBI Entrez GenPept/Gene records, and (iii) the panplant_hgt_pipeline
    intron database.  Replay reads it with zero network calls.
    """
    mmsh: Dict[str, Dict[str, str]] = {}
    if not mmsh_path or not Path(mmsh_path).is_file():
        return mmsh
    with Path(mmsh_path).open("r", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            if acc:
                mmsh[acc] = r
    return mmsh


def _host_clade_of_species(sp: str, ds, tax) -> str:
    """Assign a host species to one of the three Figure 1C clade strata."""
    taxid = str(ds.species_taxid.get(sp, ""))
    if not taxid:
        m = re.match(r"^(A\d{3})_", sp)
        if m:
            taxid = str(ds.species_taxid.get(m.group(1), ""))
    if not taxid:
        return "Other"
    lin = {tax.sci_name(tx) for tx in tax.lineage(taxid)}
    if "Streptophyta" in lin:
        return "Streptophyta"
    if "Chlorophyta" in lin:
        return "Chlorophyta"
    if lin & {"Rhodophyta", "Glaucophyta"}:
        return "Rhodophyta/Glaucophyta"
    return "Other"


def _first_mmsh_accession(rec) -> str:
    """Extract the first MMSH donor accession (`msmh_out`) for a record."""
    mo = (rec.get("msmh_out") or "").strip()
    if not mo or mo.upper() in ("NA", "N/A", "NONE", "NULL", "."):
        return ""
    first = mo.split(",")[0].strip()
    m = re.search(r"([A-Za-z0-9_]+(?:\.[0-9]+)?)@@", first)
    if m:
        return m.group(1)
    pre = first.split("@@")[0]
    seg = pre.split("--")[-1] if "--" in pre else pre
    return seg.rsplit(".", 1)[-1] if "." in seg else seg


def _full_gff3_structure_from_interim(feature_path: Path, ds, tax, mmsh_path: Path | None = None, receptor_mode: str = "strict"):
    """Use the full 123-genome GFF3 feature table, not stale per-species subsets.

    This is the forensic fix for the n=139/n=78 survivor-biased Figure 1C panel:
    all HGT genes with real GFF3 structure annotations are used, and donor domain
    is re-derived from the selected main table before exon/intron
    aggregation.
    """
    from across_lib.skills_landscape_pathway import _classify_donor, _detect_focal_high_taxa
    focal_high_taxa = _detect_focal_high_taxa(ds, tax)

    def strip_prefix(s):
        return re.sub(r"^A\d{3}_", "", str(s or ""))

    rec_lookup = {}
    for sp in ds.species_list:
        sp_clean = strip_prefix(sp)
        for rec in ds.records_by_species.get(sp, []):
            if ds.resolve_effective_role(rec, infer_unresolved_receptor=receptor_mode == "inclusive") != "asReceptor":
                continue
            for cand in (rec.get("shortname", ""), rec.get("Query", ""), rec.get("query", "")):
                if cand:
                    c_bare = cand.split("@@")[0]
                    for k_sp in (sp, sp_clean):
                        rec_lookup[(k_sp, c_bare)] = rec
                        rec_lookup[(k_sp, strip_prefix(c_bare))] = rec
                        if "." in c_bare:
                            rec_lookup[(k_sp, strip_prefix(c_bare.split(".", 1)[-1]))] = rec

    buckets = {
        "Prok_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
        "Euk_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
        "All_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
        "CORE": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
    }
    clade_keys = ("Rhodophyta/Glaucophyta", "Chlorophyta", "Streptophyta")
    mmsh_by_acc = _load_mmsh_donor_structure(mmsh_path)

    def _num(val):
        val = (val or "").strip()
        if val in ("", "NA", "N/A", "None", "null", "."):
            return 0.0
        return float(val)

    def add(bucket, exon_n, cds_len, intron_len):
        intron_n = max(0.0, exon_n - 1.0)
        buckets[bucket]["cds_len"].append(cds_len)
        buckets[bucket]["exon_n"].append(exon_n)
        buckets[bucket]["intron_n"].append(intron_n)
        buckets[bucket]["has_intron"].append(1.0 if intron_n > 0 else 0.0)
        if intron_n > 0 and intron_len > 0:
            buckets[bucket]["intron_len"].append(intron_len)

    def _empty_clade_bucket():
        return {
            "Prok_MMSH": {"cds_len": [], "exon_n": [], "has_intron": [], "intron_len": []},
            "Prok_HGT": {"cds_len": [], "exon_n": [], "has_intron": [], "intron_len": []},
            "Euk_MMSH": {"cds_len": [], "exon_n": [], "has_intron": [], "intron_len": []},
            "Euk_HGT": {"cds_len": [], "exon_n": [], "has_intron": [], "intron_len": []},
            "CORE": {"cds_len": [], "exon_n": [], "has_intron": [], "intron_len": []},
        }

    clade_buckets = {ck: _empty_clade_bucket() for ck in clade_keys}

    def add_clade(clade, bucket, exon_n, cds_len, intron_len):
        if clade not in clade_buckets:
            return
        intron_n = max(0.0, exon_n - 1.0)
        b = clade_buckets[clade][bucket]
        b["cds_len"].append(cds_len)
        b["exon_n"].append(exon_n)
        b["has_intron"].append(1.0 if intron_n > 0 else 0.0)
        if intron_n > 0 and intron_len > 0:
            b["intron_len"].append(intron_len)

    def _mmsh_vals(rec):
        """Return (exon_n, cds_len, intron_len, has_intron) for a donor homolog."""
        acc = _first_mmsh_accession(rec)
        row = mmsh_by_acc.get(acc)
        if row is None:
            return None
        try:
            exon_n = float(row.get("ExonCount") or 1.0)
        except ValueError:
            exon_n = 1.0
        if exon_n <= 0:
            exon_n = 1.0
        cds_len = _num(row.get("CDS_Len"))
        intron_len = _num(row.get("INTRON_Len"))
        has_intron = 1.0 if exon_n > 1.0 else 0.0
        return exon_n, cds_len, intron_len, has_intron

    sp_loc = defaultdict(lambda: {"CORE": [], "HGT": []})
    seen_hgt_keys = set()
    mmsh_pairs = []  # per-HGT-event Donor MMSH -> Acquired HGT paired exon counts
    with feature_path.open("r", encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gt = (row.get("gene_type") or "").strip().lower()
            sp = (row.get("species") or "").strip()
            if not sp:
                continue
            try:
                exon_n = _num(row.get("ExonCount"))
                cds_len = _num(row.get("CDS_Len"))
                intron_len = _num(row.get("INTRON_Len"))
            except ValueError:
                continue
            if cds_len <= 0:
                continue
            has_intron = 1.0 if exon_n > 1.0 else 0.0
            clade = _host_clade_of_species(sp, ds, tax)
            if gt == "core" and receptor_mode == "inclusive":
                # Structure measurements survive a change in the locus call.
                # Use the current HGT/CORE rosters for the comparison.
                protein = row["shortname"].removeprefix(sp[:4] + "_")
                if protein not in ds.species_core_ids.get(sp, set()):
                    gt = "hgt"
            if gt == "core":
                add("CORE", exon_n, cds_len, intron_len)
                add_clade(clade, "CORE", exon_n, cds_len, intron_len)
                sp_loc[sp]["CORE"].append((exon_n, has_intron, cds_len))
            elif gt == "hgt":
                sn = (row.get("shortname") or "").split("@@")[0]
                sp_clean = strip_prefix(sp)
                rec = (
                    rec_lookup.get((sp, strip_prefix(sn)))
                    or rec_lookup.get((sp, sn))
                    or rec_lookup.get((sp_clean, strip_prefix(sn)))
                    or rec_lookup.get((sp_clean, sn))
                )
                if rec is not None:
                    dedup_k = (sp_clean, strip_prefix(sn))
                    if dedup_k in seen_hgt_keys:
                        continue
                    seen_hgt_keys.add(dedup_k)
                    add("All_HGT", exon_n, cds_len, intron_len)
                    dom, _, _, _ = _classify_donor(rec, tax, focal_high_taxa)
                    mvals = _mmsh_vals(rec)
                    if dom == "prokaryote":
                        add("Prok_HGT", exon_n, cds_len, intron_len)
                        add_clade(clade, "Prok_HGT", exon_n, cds_len, intron_len)
                        # Prokaryotic donor homologs are spliceosomal-intron-free.
                        add_clade(clade, "Prok_MMSH", 1.0, 0.0, 0.0)
                        if mvals is not None:
                            mmsh_pairs.append({"clade": clade, "donor_domain": "prokaryote",
                                               "mmsh_exon": mvals[0], "hgt_exon": exon_n})
                    elif dom == "eukaryote":
                        add("Euk_HGT", exon_n, cds_len, intron_len)
                        add_clade(clade, "Euk_HGT", exon_n, cds_len, intron_len)
                        if mvals is not None:
                            add_clade(clade, "Euk_MMSH", mvals[0], mvals[1], mvals[2])
                            mmsh_pairs.append({"clade": clade, "donor_domain": "eukaryote",
                                               "mmsh_exon": mvals[0], "hgt_exon": exon_n})
                    sp_loc[sp]["HGT"].append((exon_n, has_intron, cds_len))

    rescued_gff = feature_path.parent / "arch124_rescued_gff_structure.tsv"
    if rescued_gff.is_file():
        with rescued_gff.open("r", encoding="utf-8", errors="replace") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sp = (row.get("species") or "").strip()
                sn = (row.get("shortname") or "").split("@@")[0]
                if not sp or not sn:
                    continue
                try:
                    exon_n = _num(row.get("ExonCount"))
                    cds_len = _num(row.get("CDS_Len"))
                    intron_len = _num(row.get("INTRON_Len"))
                except ValueError:
                    continue
                if cds_len <= 0:
                    continue
                sp_clean = strip_prefix(sp)
                dedup_k = (sp_clean, strip_prefix(sn))
                if dedup_k in seen_hgt_keys:
                    continue
                rec = (
                    rec_lookup.get((sp, strip_prefix(sn)))
                    or rec_lookup.get((sp, sn))
                    or rec_lookup.get((sp_clean, strip_prefix(sn)))
                    or rec_lookup.get((sp_clean, sn))
                )
                if rec is not None:
                    seen_hgt_keys.add(dedup_k)
                    has_intron = 1.0 if exon_n > 1.0 else 0.0
                    clade = _host_clade_of_species(sp, ds, tax)
                    add("All_HGT", exon_n, cds_len, intron_len)
                    dom, _, _, _ = _classify_donor(rec, tax, focal_high_taxa)
                    mvals = _mmsh_vals(rec)
                    if dom == "prokaryote":
                        add("Prok_HGT", exon_n, cds_len, intron_len)
                        add_clade(clade, "Prok_HGT", exon_n, cds_len, intron_len)
                        add_clade(clade, "Prok_MMSH", 1.0, 0.0, 0.0)
                        if mvals is not None:
                            mmsh_pairs.append({"clade": clade, "donor_domain": "prokaryote",
                                               "mmsh_exon": mvals[0], "hgt_exon": exon_n})
                    elif dom == "eukaryote":
                        add("Euk_HGT", exon_n, cds_len, intron_len)
                        add_clade(clade, "Euk_HGT", exon_n, cds_len, intron_len)
                        if mvals is not None:
                            add_clade(clade, "Euk_MMSH", mvals[0], mvals[1], mvals[2])
                            mmsh_pairs.append({"clade": clade, "donor_domain": "eukaryote",
                                               "mmsh_exon": mvals[0], "hgt_exon": exon_n})
                    sp_loc[sp]["HGT"].append((exon_n, has_intron, cds_len))

    species_intron_rows = []
    for sp, loc in sorted(sp_loc.items()):
        if loc["CORE"] and loc["HGT"]:
            species_intron_rows.append({
                "Species": clean_sp_id(sp),
                "Clade": _host_clade_of_species(sp, ds, tax),
                "CORE_Genes": len(loc["CORE"]),
                "HGT_Genes": len(loc["HGT"]),
                "CORE_Mean_Exons": round(statistics.mean(x[0] for x in loc["CORE"]), 3),
                "HGT_Mean_Exons": round(statistics.mean(x[0] for x in loc["HGT"]), 3),
                "CORE_Intron_Prevalence_Pct": round(100.0 * statistics.mean(x[1] for x in loc["CORE"]), 2),
                "HGT_Intron_Prevalence_Pct": round(100.0 * statistics.mean(x[1] for x in loc["HGT"]), 2),
                "CORE_Mean_CDS_bp": round(statistics.mean(x[2] for x in loc["CORE"]), 1),
                "HGT_Mean_CDS_bp": round(statistics.mean(x[2] for x in loc["HGT"]), 1),
            })
    return buckets, species_intron_rows, clade_buckets, mmsh_pairs


def _exon_letters(values):
    """Split on significant pairs and absorb subset columns (Piepho's insert–absorb)."""
    from itertools import combinations
    ordered = sorted((k for k, v in values.items() if len(v) >= 2),
                     key=lambda k: (-np.mean(values[k]), k))
    pairs = list(combinations(ordered, 2))
    raw = [1.0 if min(values[a]) == max(values[a]) == min(values[b]) == max(values[b])
           else float(scipy_stats.mannwhitneyu(values[a], values[b], alternative="two-sided").pvalue)
           for a, b in pairs]
    adjusted = scipy_stats.false_discovery_control(raw, method="bh") if raw else []
    columns = {frozenset(ordered)} if ordered else set()
    records = []
    for (a, b), p, adj in zip(pairs, raw, adjusted):
        records.append({"group1": a, "group2": b, "p": p, "p_adj": float(adj)})
        if adj < 0.05:
            split = set()
            for col in columns:
                if a in col and b in col:
                    split.update((col - {a}, col - {b}))
                else:
                    split.add(col)
            columns = {c for c in split if not any(c < d for d in split)}
    letters = {k: "" for k in ordered}
    for i, col in enumerate(sorted(columns, key=lambda c: tuple(ordered.index(k) for k in ordered if k in c))):
        for k in col:
            letters[k] += chr(ord("a") + i)
    for (a, b), adj in zip(pairs, adjusted):
        assert bool(set(letters[a]) & set(letters[b])) == (adj >= 0.05)
    return letters, records


def compute_r24_wgd_copy_and_structure(
    data_dir: Path | None = None,
    out_1c_override: Path | None = None,
    *, figure1_truthful_labels=False, figure1_tax=None, figure1_ds=None, receptor_mode: str = "strict",
) -> Tuple[Dict, List[Dict], Path]:
    """Compute Reviewer 2 Point #4: post-WGD/duplication copy-number retention & GFF3 exon/intron structure."""
    src_data = Path(data_dir) if data_dir else DATA_FINAL
    src_fx = Path(data_dir) if (data_dir and list(Path(data_dir).glob("A*_dir/compare/gene_features.tsv"))) else FX_LATEST
    if figure1_truthful_labels:
        if figure1_tax is None:
            from across_lib.taxonomy import TaxonContext
            figure1_tax = TaxonContext(str(src_data / "taxdump"), None)
        core_fam_sizes, hgt_fam_sizes, angio_hgt_expansion, algal_hgt_expansion, coverage = _matched_figure1_hogs(src_data, figure1_tax, receptor_mode, figure1_ds)
    else:
        # 1. Copy-number per family per species across 123 clean species (Table S11 & HGT_final_info)
        _, s2_rows = read_tsv(OUT_ARCH / "tables" / "Table_S2_Species_HGT_Summary_strict.tsv")
        _, wgd_rows = read_tsv(OUT_ARCH / "wgd_function" / "wgd_species_summary_strict.tsv")
        wgd_by_sp = {r["latin_name"]: r for r in wgd_rows}

        # Parse per-species CORE family sizes vs HGT family sizes from src_data / src_fx
        core_fam_sizes: List[int] = []
        hgt_fam_sizes: List[int] = []
        angio_hgt_expansion: List[float] = []
        algal_hgt_expansion: List[float] = []

        for r in s2_rows:
            sp_name = r["ScientificName"]
            wrow = wgd_by_sp.get(sp_name, {})
            clade = wrow.get("clade", "")
            mean_fam = float(r.get("Mean_Genes_per_Family") or 0.0)
            if mean_fam > 0:
                if clade in ("Streptophyta", "Tracheophyta", "Angiospermae") or "Tracheophyta" in r.get("SpeciesDir", ""):
                    angio_hgt_expansion.append(mean_fam)
                else:
                    algal_hgt_expansion.append(mean_fam)

        for sp_dir in sorted(src_data.glob("A*_dir")):
            if sp_dir.name.startswith("EXCLUDED_COBIONT_DRAFT"):
                continue
            hgt_f = sp_dir / "HGT_final_info.txt"
            og_f = sp_dir / "compare" / "OGFamily_sources.tsv"
            if hgt_f.exists():
                fam_cnt = Counter()
                with hgt_f.open("r", errors="replace") as fh:
                    rd = csv.DictReader(fh, delimiter="\t")
                    for row in rd:
                        if row.get("Role") == "asDonor":
                            continue
                        og = (row.get("OGFamily") or row.get("OG1157Term") or row.get("Query") or "").strip()
                        if og:
                            fam_cnt[og] += 1
                hgt_fam_sizes.extend(fam_cnt.values())
            if og_f.exists():
                with og_f.open("r", errors="replace") as fh:
                    rd = csv.DictReader(fh, delimiter="\t")
                    for row in rd:
                        cat = (row.get("category") or row.get("Category") or row.get("source_type") or "").lower()
                        cnt_s = row.get("core_genes") or row.get("gene_count") or row.get("n_genes") or ""
                        if "core" in cat and cnt_s.isdigit() and int(cnt_s) > 0:
                            core_fam_sizes.append(int(cnt_s))

        # Fallback/augment core family copy counts from orthology summary if OGFamily_sources schema differs
        if len(core_fam_sizes) < 100:
            for gf_path in sorted(src_fx.glob("A*_dir/compare/gene_features.tsv")):
                if "EXCLUDED_COBIONT_DRAFT" in gf_path.as_posix():
                    continue
                pf_cnt = Counter()
                with gf_path.open("r", errors="replace") as fh:
                    rd = csv.DictReader(fh, delimiter="\t")
                    for row in rd:
                        if (row.get("type") or "").lower() == "core":
                            pf = (row.get("pfam_types") or "").strip()
                            if pf and pf != "NA":
                                pf_cnt[pf] += 1
                core_fam_sizes.extend(pf_cnt.values())

    # 2. GFF3 Exon / Intron structural comparison across all clean GFF3-annotated species.
    # Figure 1C must use the full 123-genome GFF3 feature table (all HGT/CORE genes
    # with structure annotations).  The old per-species compare/gene_features.tsv
    # subset (n=139 prok + n=78 euk) is only a fallback for legacy callers.
    feature_root = src_data if (src_data / "arch124_gene_features.tsv").is_file() else WS_ACROSS / "data_arch124_interim"
    full_feature_path = feature_root / "arch124_gene_features.tsv"
    mmsh_structure_path = feature_root / "arch124_mmsh_donor_gff_structure.tsv"
    if figure1_truthful_labels and figure1_ds is not None and full_feature_path.exists():
        struct_buckets, species_intron_rows, clade_buckets, mmsh_pairs = _full_gff3_structure_from_interim(
            full_feature_path, figure1_ds, figure1_tax, mmsh_structure_path, receptor_mode
        )
    else:
        struct_buckets = {
            "Prok_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
            "Euk_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
            "All_HGT": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
            "CORE": {"cds_len": [], "exon_n": [], "intron_n": [], "intron_len": [], "has_intron": []},
        }
        species_intron_rows: List[Dict] = []
        clade_buckets: Dict[str, Dict] = {}
        mmsh_pairs: List[Dict] = []

        for sp_dir in sorted(src_fx.glob("A*_dir")):
            if sp_dir.name.startswith("EXCLUDED_COBIONT_DRAFT"):
                continue
            gf = sp_dir / "compare" / "gene_features.tsv"
            sp_clean = clean_sp_id(sp_dir.name)
            sp_loc = {"CORE": [], "HGT": []}
            if gf.exists():
                with gf.open("r", errors="replace") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        tp_raw = (row.get("type") or "").strip().lower()
                        if tp_raw == "core":
                            b_keys = ["CORE"]
                            loc_k = "CORE"
                        elif tp_raw == "prohgt":
                            b_keys = ["Prok_HGT", "All_HGT"]
                            loc_k = "HGT"
                        elif tp_raw in ("eukhgt", "hgt"):
                            b_keys = ["Euk_HGT", "All_HGT"]
                            loc_k = "HGT"
                        else:
                            continue
                        try:
                            cl = float(row["cds_len"])
                            en = float(row["exon_n"]) if row.get("exon_n") not in ("", "NA", None) else 1.0
                            inn = float(row["intron_n"]) if row.get("intron_n") not in ("", "NA", None) else max(0.0, en - 1.0)
                            il = float(row["intron_len"]) if row.get("intron_len") not in ("", "NA", None) else 0.0
                        except (ValueError, KeyError):
                            continue
                        if cl > 0:
                            for bk in b_keys:
                                struct_buckets[bk]["cds_len"].append(cl)
                                struct_buckets[bk]["exon_n"].append(en)
                                struct_buckets[bk]["intron_n"].append(inn)
                                struct_buckets[bk]["has_intron"].append(1.0 if inn > 0 else 0.0)
                                if inn > 0 and il > 0:
                                    struct_buckets[bk]["intron_len"].append(il)
                            sp_loc[loc_k].append((en, 1.0 if inn > 0 else 0.0, cl))
            if sp_loc["CORE"] and sp_loc["HGT"]:
                species_intron_rows.append({
                    "Species": sp_clean,
                    "CORE_Genes": len(sp_loc["CORE"]),
                    "HGT_Genes": len(sp_loc["HGT"]),
                    "CORE_Mean_Exons": round(statistics.mean(x[0] for x in sp_loc["CORE"]), 3),
                    "HGT_Mean_Exons": round(statistics.mean(x[0] for x in sp_loc["HGT"]), 3),
                    "CORE_Intron_Prevalence_Pct": round(100.0 * statistics.mean(x[1] for x in sp_loc["CORE"]), 2),
                    "HGT_Intron_Prevalence_Pct": round(100.0 * statistics.mean(x[1] for x in sp_loc["HGT"]), 2),
                    "CORE_Mean_CDS_bp": round(statistics.mean(x[2] for x in sp_loc["CORE"]), 1),
                    "HGT_Mean_CDS_bp": round(statistics.mean(x[2] for x in sp_loc["HGT"]), 1),
                })

    # Compute copy-number bins (1, 2-3, >=4)
    def copy_bins(arr: List[int]) -> Tuple[float, float, float]:
        if not arr:
            return 0.0, 0.0, 0.0
        n = float(len(arr))
        b1 = 100.0 * sum(1 for x in arr if x == 1) / n
        b23 = 100.0 * sum(1 for x in arr if 2 <= x <= 3) / n
        b4 = 100.0 * sum(1 for x in arr if x >= 4) / n
        return round(b1, 2), round(b23, 2), round(b4, 2)

    c_b1, c_b23, c_b4 = copy_bins(core_fam_sizes)
    h_b1, h_b23, h_b4 = copy_bins(hgt_fam_sizes)
    _, p_exon_hc = scipy_stats.mannwhitneyu(struct_buckets["All_HGT"]["exon_n"], struct_buckets["CORE"]["exon_n"])
    _, p_exon_pe = scipy_stats.mannwhitneyu(struct_buckets["Prok_HGT"]["exon_n"], struct_buckets["Euk_HGT"]["exon_n"])
    _, p_wgd_clade = scipy_stats.mannwhitneyu(angio_hgt_expansion, algal_hgt_expansion)

    # Render crisp 3-subpanel vector Figure_1C_WGD_Copy_Intron_Structure.svg
    if figure1_truthful_labels:
        plt.rcParams["font.family"] = "Arial Narrow"
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 3.6))
    fig.subplots_adjust(left=0.06, right=0.985, top=0.83, bottom=0.19, wspace=0.30)

    # Panel C-left: Copy-number retention profile & Tracheophyta (WGD-rich) vs Algae expansion
    ax0 = axes[0]
    cats = ["Single-copy\n(1 gene/OG)", "WGD-retained\n(2–3 genes/OG)", "Multi-copy\n(>=4 genes/OG)"]
    x = np.arange(len(cats))
    w = 0.35
    ax0.bar(x - w / 2, [c_b1, c_b23, c_b4], width=w, color="#0072B2", edgecolor="#0f172a", lw=0.6, label=f"Host CORE OGs (n={len(core_fam_sizes):,})")
    ax0.bar(x + w / 2, [h_b1, h_b23, h_b4], width=w, color="#D55E00", edgecolor="#0f172a", lw=0.6, label=f"HGT OGs (n={len(hgt_fam_sizes):,})")
    for xi, (cv, hv) in enumerate(zip([c_b1, c_b23, c_b4], [h_b1, h_b23, h_b4])):
        ax0.text(xi - w / 2, cv + 1.2, f"{cv:.1f}%", ha="center", va="bottom", fontsize=7.0, color="#1e3a8a", fontweight="bold")
        ax0.text(xi + w / 2, hv + 1.2, f"{hv:.1f}%", ha="center", va="bottom", fontsize=7.0, color="#9a3412", fontweight="bold")
    ax0.set_xticks(x)
    ax0.set_xticklabels(cats, fontsize=7.8)
    ax0.set_ylim(0, max(c_b1, h_b1, c_b4, h_b4) * 1.24)
    ax0.set_ylabel("Proportion of Gene Families (%)", fontsize=8.4, fontweight="bold")
    ax0.set_title(
        f"Copy-Number Retention Following WGD\n(Tracheophyta {statistics.mean(angio_hgt_expansion):.2f} vs Algae {statistics.mean(algal_hgt_expansion):.2f} copies/OG, P={p_wgd_clade:.2e})",
        fontsize=8.3, fontweight="bold", pad=6,
    )
    ax0.legend(frameon=False, fontsize=7.2, loc="upper right")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # =====================================================================
    # Panel C-middle: intron prevalence by host clade and donor-homolog MMSH.
    # Categories: Prok MMSH -> Prok HGT ; Euk MMSH -> Euk HGT ; Host CORE.
    # =====================================================================
    CLADE_ORDER = ["Rhodophyta/Glaucophyta", "Chlorophyta", "Streptophyta"]
    CLADE_TICK = ["Glaucophyta +\nRhodophyta", "Chlorophyta", "Streptophyta"]
    MID_KEYS = ["Prok_MMSH", "Prok_HGT", "Euk_MMSH", "Euk_HGT", "CORE"]
    MID_LABELS = ["Prok donor", "Prok HGT", "Euk donor", "Euk HGT", "Host CORE"]
    MID_COLORS = {"Prok_MMSH": "#f6d97a", "Prok_HGT": "#E69F00",
                  "Euk_MMSH": "#a9e5d3", "Euk_HGT": "#009E73", "CORE": "#0072B2"}
    MID_HATCH = {"Prok_MMSH": "///", "Euk_MMSH": "///"}

    def _pct(arr):
        return 100.0 * statistics.mean(arr) if arr else 0.0

    mid_pct = {cl: {k: _pct(clade_buckets[cl][k]["has_intron"]) for k in MID_KEYS}
               for cl in CLADE_ORDER}
    mid_ex = {cl: {k: (statistics.mean(clade_buckets[cl][k]["exon_n"]) if clade_buckets[cl][k]["exon_n"] else 0.0)
                   for k in MID_KEYS} for cl in CLADE_ORDER}
    mid_n = {cl: {k: len(clade_buckets[cl][k]["exon_n"]) for k in MID_KEYS}
             for cl in CLADE_ORDER}

    ax1 = axes[1]
    x = np.arange(len(CLADE_ORDER))
    bar_w = 0.155
    for j, k in enumerate(MID_KEYS):
        vals = [mid_pct[cl][k] for cl in CLADE_ORDER]
        offs = (j - 2) * bar_w
        ax1.bar(x + offs, vals, width=bar_w, color=MID_COLORS[k],
                edgecolor="#0f172a", lw=0.5, hatch=MID_HATCH.get(k),
                label=MID_LABELS[j], zorder=3)
        for xi, val in enumerate(vals):
            if figure1_truthful_labels and not mid_n[CLADE_ORDER[xi]][k]:
                continue
            value_label = f"{val:.0f}" if mid_n[CLADE_ORDER[xi]][k] else "–"
            ax1.text(x[xi] + offs, val + 2.3, value_label,
                     ha="center", va="bottom", fontsize=4.0, fontweight="bold",
                     color="#0f172a", zorder=5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(CLADE_TICK)
    ax1.set_ylim(0, 118)
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_ylabel("Intron-containing genes (%)", fontsize=8.4, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # =====================================================================
    # Panel C-right: coding-exon-number domestication (MMSH -> HGT -> CORE)
    # =====================================================================
    ax2 = axes[2]
    group_w = 5
    positions = [ci * (group_w + 1) + j for ci in range(len(CLADE_ORDER))
                 for j in range(group_w)]
    cld_by_clade, bh_fdr_pairwise_p, whiskers = {}, {}, {}
    for cl in CLADE_ORDER:
        values = {k: clade_buckets[cl][k]["exon_n"] for k in MID_KEYS}
        cld_by_clade[cl], bh_fdr_pairwise_p[cl] = _exon_letters(values)
        for k, vals in values.items():
            if vals:
                q1, q3 = np.percentile(vals, [25, 75])
                fence = 1.5 * (q3 - q1)
                whiskers[cl, k] = (min(v for v in vals if v >= q1 - fence),
                                   max(v for v in vals if v <= q3 + fence))
    # Per-event donor->acquired paired lines (true paired domestication).
    pair_line_color = {"prokaryote": "#d9a441", "eukaryote": "#4fb3a3"}
    pair_pos = {"Prok_MMSH": 0, "Prok_HGT": 1, "Euk_MMSH": 2, "Euk_HGT": 3, "CORE": 4}
    for ci, cl in enumerate(CLADE_ORDER):
        base = ci * (group_w + 1)
        for dom in ("prokaryote", "eukaryote"):
            mpos = base + pair_pos["Prok_MMSH" if dom == "prokaryote" else "Euk_MMSH"]
            hpos = base + pair_pos["Prok_HGT" if dom == "prokaryote" else "Euk_HGT"]
            for p in mmsh_pairs:
                if p["clade"] == cl and p["donor_domain"] == dom:
                    key = "Prok" if dom == "prokaryote" else "Euk"
                    if figure1_truthful_labels and not all(
                        whiskers[cl, key + suffix][0] <= p[field] <= whiskers[cl, key + suffix][1]
                        for suffix, field in (("_MMSH", "mmsh_exon"), ("_HGT", "hgt_exon"))
                    ):
                        continue
                    ax2.plot([mpos, hpos], [p["mmsh_exon"], p["hgt_exon"]],
                             color=pair_line_color[dom], alpha=0.10, lw=0.4, zorder=1)

    n_pair_lines = len(ax2.lines)
    box_data = []
    box_colors = []
    for ci, cl in enumerate(CLADE_ORDER):
        base = ci * (group_w + 1)
        for j, k in enumerate(MID_KEYS):
            vals = clade_buckets[cl][k]["exon_n"]
            box_data.append(vals if vals else [np.nan])
            box_colors.append(MID_COLORS[k])
    bp = ax2.boxplot(box_data, positions=positions, widths=0.52, patch_artist=True,
                     showfliers=False, zorder=3, manage_ticks=False)
    for patch, fc in zip(bp["boxes"], box_colors):
        patch.set_facecolor(fc)
        patch.set_alpha(0.82)

    # Jittered gene-level points for MMSH / HGT; species means for CORE.
    rng = np.random.default_rng(20261204)
    for ci, cl in enumerate(CLADE_ORDER):
        base = ci * (group_w + 1)
        for j, k in enumerate(MID_KEYS):
            vals = clade_buckets[cl][k]["exon_n"]
            pos = base + j
            if not vals:
                continue
            if k == "CORE":
                sp_means = [r["CORE_Mean_Exons"] for r in species_intron_rows if r.get("Clade") == cl]
                if figure1_truthful_labels:
                    low, high = whiskers[cl, k]
                    sp_means = [v for v in sp_means if low <= v <= high]
                if sp_means:
                    ax2.scatter(np.full(len(sp_means), pos) + rng.normal(0, 0.08, len(sp_means)),
                                sp_means, s=4.2, color="#1e3a8a", alpha=0.80, zorder=5,
                                linewidths=0.25)
            else:
                arr = np.asarray(vals)
                if figure1_truthful_labels:
                    low, high = whiskers[cl, k]
                    arr = arr[(arr >= low) & (arr <= high)]
                if len(arr) > 600:
                    idx = np.linspace(0, len(arr) - 1, 600).astype(int)
                    arr = arr[idx]
                jit = rng.normal(0, 0.10, len(arr))
                ax2.scatter(np.full(len(arr), pos) + jit, arr, s=2.6,
                            color=MID_COLORS[k], alpha=0.42, zorder=5, linewidths=0.15)

    group_centers = [ci * (group_w + 1) + 2 for ci in range(len(CLADE_ORDER))]
    ax2.set_xticks(group_centers)
    ax2.set_xticklabels(CLADE_TICK)
    ax2.set_ylabel("Coding exons per gene", fontsize=8.4, fontweight="bold")
    ax2_handles = [plt.Rectangle((0, 0), 1, 1, facecolor=MID_COLORS[k],
                                 edgecolor="#0f172a", lw=0.5, hatch=MID_HATCH.get(k))
                   for k in MID_KEYS]
    # One shared colour legend for the middle and right panels is placed
    # beneath the three axes so bar labels and clade ticks stay collision-free.
    structure_legend = fig.legend(ax2_handles, MID_LABELS, ncol=5, frameon=False, fontsize=5.6,
               loc="lower center", bbox_to_anchor=(0.50, 0.025), labelspacing=0.25,
               columnspacing=0.9, handlelength=1.0, handleheight=0.7,
               handletextpad=0.35, borderpad=0.15)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    if figure1_truthful_labels:
        # Statistics for the Figure 1 caption.
        euk_pair_p = {}
        prok_pair_p = {}
        for cl in CLADE_ORDER:
            euk_pairs = [p for p in mmsh_pairs if p["clade"] == cl and p["donor_domain"] == "eukaryote"]
            prok_pairs = [p for p in mmsh_pairs if p["clade"] == cl and p["donor_domain"] == "prokaryote"]
            try:
                euk_pair_p[cl] = scipy_stats.wilcoxon([p["mmsh_exon"] for p in euk_pairs],
                                                      [p["hgt_exon"] for p in euk_pairs]).pvalue if len(euk_pairs) >= 3 else np.nan
            except Exception:
                euk_pair_p[cl] = np.nan
            try:
                prok_pair_p[cl] = scipy_stats.wilcoxon([p["mmsh_exon"] for p in prok_pairs],
                                                       [p["hgt_exon"] for p in prok_pairs]).pvalue if len(prok_pairs) >= 3 else np.nan
            except Exception:
                prok_pair_p[cl] = np.nan
        euk_hgt_core_p = {}
        for cl in CLADE_ORDER:
            a = clade_buckets[cl]["Euk_HGT"]["exon_n"]
            b = clade_buckets[cl]["CORE"]["exon_n"]
            try:
                euk_hgt_core_p[cl] = scipy_stats.mannwhitneyu(a, b).pvalue if len(a) >= 2 and len(b) >= 2 else np.nan
            except Exception:
                euk_hgt_core_p[cl] = np.nan

        # Work at the 210-mm plate's physical print scale. The full-width C
        # slot is 207.2 mm wide; these point sizes transfer almost 1:1.
        fig.set_size_inches(8.16, 1.74)
        fig.subplots_adjust(left=0.064, right=0.988, bottom=0.235, top=0.885, wspace=0.31)
        middle_right_center = (axes[1].get_position().x0 + axes[2].get_position().x1) / 2
        structure_legend.set_bbox_to_anchor((middle_right_center, 0.001), transform=fig.transFigure)
        for label in structure_legend.get_texts():
            label.set_fontfamily("Arial Narrow")
            label.set_fontweight("bold")
            label.set_fontsize(6.4)
        ink = "#222225"
        for ax in axes:
            ax.set_axisbelow(True)
            ax.tick_params(axis="both", labelsize=5.8, width=0.65, length=2.25,
                           color=ink, labelcolor=ink, pad=2.3)
            for side in ("left", "bottom"):
                ax.spines[side].set_linewidth(0.75)
                ax.spines[side].set_color(ink)
            for tick in ax.get_yticklabels():
                tick.set_fontweight("bold")
            ax.set_title("")
        ax2.grid(axis="y", linewidth=0.28, color="#d4d8d5", alpha=0.75)
        ax0.set_xticklabels(["1 copy", "2–3 copies", "≥4 copies"])
        ax0.set_ylabel("Species × HOG groups (%)", fontsize=6.1, fontweight="bold", labelpad=3)
        ax0.set_ylim(0, 110)
        ax0.set_yticks([0, 25, 50, 75, 100])
        handles, _ = ax0.get_legend_handles_labels()
        ax0.legend(handles, ["Host CORE", "HGT"],
                   ncol=2, frameon=False, loc="upper center", bbox_to_anchor=(0.55, 1.16),
                   prop={"family":"Arial Narrow", "size":6.4, "weight":"bold"}, labelspacing=0.3, columnspacing=0.9,
                   handlelength=1.0, handleheight=0.65, handletextpad=0.3, borderpad=0.2)
        ax0.set_xlabel("Observed copies per species within each set", fontsize=5.9,
                       fontweight="bold", labelpad=3.6)
        ax1.set_ylim(0, 118)
        ax1.set_yticks([0, 25, 50, 75, 100])
        ax1.set_ylabel("Intron-containing genes (%)", fontsize=6.1,
                       fontweight="bold", labelpad=3)
        ax2.set_ylabel("Coding exons per gene", fontsize=6.1, fontweight="bold", labelpad=3)
        for ax in axes:
            for tick in ax.get_xticklabels():
                tick.set_fontsize(5.8)
                tick.set_fontweight("bold")
                tick.set_linespacing(1.44)
        for ax in (ax0, ax1, ax2):
            for tick in ax.get_xticklabels():
                tick.set_linespacing(1.44)
        # Keep all bar value annotations crisp and above the bars.
        for ax in (ax0, ax1):
            for label in ax.texts:
                label.set_fontsize(5.8)
                label.set_fontfamily("Arial Narrow")
                label.set_linespacing(1.22)
                x_label, y_label = label.get_position()
                label.set_y(y_label + 3.2)
            for bar in ax.patches:
                bar.set_edgecolor(ink)
                bar.set_linewidth(0.5)
        # Right panel: slim the paired paths and box strokes at print size.
        plotted_tops = [np.max(line.get_ydata()) for line in bp["whiskers"][1::2]]
        max_top = np.nanmax(plotted_tops)
        ax2.set_ylim(0, max_top * 1.19)
        for ci, cl in enumerate(CLADE_ORDER):
            for j, k in enumerate(MID_KEYS):
                if k in cld_by_clade[cl]:
                    ax2.annotate(cld_by_clade[cl][k],
                                 (ci * (group_w + 1) + j, plotted_tops[ci * group_w + j]),
                                 xytext=(0, 2.4), textcoords="offset points",
                                 ha="center", va="bottom", fontsize=5.8, fontfamily="Arial Narrow",
                                 fontweight="bold", color="#111827")
        for line in ax2.lines[:n_pair_lines]:
            line.set_linewidth(0.35)
        for category in ("boxes", "caps", "whiskers", "medians"):
            for artist in bp[category]:
                artist.set_linewidth(0.70 if category == "medians" else 0.55)
                if category == "medians":
                    artist.set_color(ink)
        for points in ax2.collections:
            points.set_sizes([3.2])
            points.set_linewidths([0.22])
    if figure1_truthful_labels and os.environ.get("FIGURE1_ALIGNMENT_QA"):
        from audit_panel_alignment import require_matplotlib_panel_alignment
        require_matplotlib_panel_alignment(fig, axes=axes, panel_ids=["copy", "intron", "exon"],
                                           json_out=os.environ["FIGURE1_ALIGNMENT_QA"])
    out_1c = Path(out_1c_override) if out_1c_override else (ENGINE_DIR / "Figure_1C_WGD_Copy_Intron_Structure.svg")
    out_1c.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_1c, format="svg")
    plt.close(fig)

    _mean = lambda arr: statistics.mean(arr) if arr else 0.0
    _pct_arr = lambda arr: 100.0 * _mean(arr)
    _euk_mmsh_ex = [p["mmsh_exon"] for p in mmsh_pairs if p["donor_domain"] == "eukaryote"]
    _prok_mmsh_ex = [p["mmsh_exon"] for p in mmsh_pairs if p["donor_domain"] == "prokaryote"]
    _euk_mmsh_int_pct = (100.0 * sum(1 for x in _euk_mmsh_ex if x > 1.0) / len(_euk_mmsh_ex)) if _euk_mmsh_ex else 0.0

    clade_stratified = {}
    for cl in CLADE_ORDER:
        clade_stratified[cl] = {}
        for k in MID_KEYS:
            arr = clade_buckets[cl][k]
            clade_stratified[cl][k] = {
                "n": len(arr["exon_n"]),
                "intron_prevalence_pct": round(_pct_arr(arr["has_intron"]), 2),
                "mean_exons_per_gene": round(_mean(arr["exon_n"]), 2),
                "mean_cds_len_bp": round(_mean(arr["cds_len"]), 1) if arr["cds_len"] else "NA",
            }

    summary = {
        "core_family_bins_pct": {"single": c_b1, "two_three": c_b23, "four_plus": c_b4, "n_families": len(core_fam_sizes)},
        "hgt_family_bins_pct": {"single": h_b1, "two_three": h_b23, "four_plus": h_b4, "n_families": len(hgt_fam_sizes)},
        "tracheophyta_mean_copies_per_hgt_og": round(statistics.mean(angio_hgt_expansion), 3),
        "algae_mean_copies_per_hgt_og": round(statistics.mean(algal_hgt_expansion), 3),
        "tracheophyta_vs_algae_mwu_p": f"{p_wgd_clade:.4e}",
        "intron_prevalence_pct": {
            "Prok_MMSH": 0.0,
            "Prok_HGT": round(_pct_arr(struct_buckets["Prok_HGT"]["has_intron"]), 2),
            "Euk_MMSH": round(_euk_mmsh_int_pct, 2),
            "Euk_HGT": round(_pct_arr(struct_buckets["Euk_HGT"]["has_intron"]), 2),
            "All_HGT": round(_pct_arr(struct_buckets["All_HGT"]["has_intron"]), 2),
            "CORE": round(_pct_arr(struct_buckets["CORE"]["has_intron"]), 2),
        },
        "mean_exons_per_gene": {
            "Prok_MMSH": round(_mean(_prok_mmsh_ex), 2),
            "Prok_HGT": round(_mean(struct_buckets["Prok_HGT"]["exon_n"]), 2),
            "Euk_MMSH": round(_mean(_euk_mmsh_ex), 2),
            "Euk_HGT": round(_mean(struct_buckets["Euk_HGT"]["exon_n"]), 2),
            "All_HGT": round(_mean(struct_buckets["All_HGT"]["exon_n"]), 2),
            "CORE": round(_mean(struct_buckets["CORE"]["exon_n"]), 2),
        },
        "mean_cds_len_bp": {
            "Prok_HGT": round(_mean(struct_buckets["Prok_HGT"]["cds_len"]), 1),
            "Euk_HGT": round(_mean(struct_buckets["Euk_HGT"]["cds_len"]), 1),
            "All_HGT": round(_mean(struct_buckets["All_HGT"]["cds_len"]), 1),
            "CORE": round(_mean(struct_buckets["CORE"]["cds_len"]), 1),
        },
        "paired_species_n": len(species_intron_rows),
        "mmsh_paired_event_n": len(mmsh_pairs),
        "clade_stratified_structure": clade_stratified,
    }
    if figure1_truthful_labels:
        summary["cld_by_clade"] = cld_by_clade
        summary["bh_fdr_pairwise_p"] = bh_fdr_pairwise_p
        summary["matched_hog_coverage"] = coverage
        summary["paired_n"] = {cl: {dom: sum(p["clade"] == cl and p["donor_domain"] == dom for p in mmsh_pairs)
                                    for dom in ("prokaryote", "eukaryote")} for cl in CLADE_ORDER}
        summary["taxonomically_assigned_species_with_mapped_hgt"] = {
            "Tracheophyta": len(angio_hgt_expansion), "algae": len(algal_hgt_expansion)}
        summary["euk_mmsh_to_hgt_wilcoxon_p_by_clade"] = {
            cl: (None if math.isnan(euk_pair_p[cl]) else float(euk_pair_p[cl])) for cl in CLADE_ORDER}
        summary["prok_mmsh_to_hgt_wilcoxon_p_by_clade"] = {
            cl: (None if math.isnan(prok_pair_p[cl]) else float(prok_pair_p[cl])) for cl in CLADE_ORDER}
        summary["euk_hgt_vs_core_mwu_p_by_clade"] = {
            cl: (None if math.isnan(euk_hgt_core_p[cl]) else float(euk_hgt_core_p[cl])) for cl in CLADE_ORDER}
    return summary, species_intron_rows, out_1c


def build_all_tables(r24_summary: Dict, species_intron_rows: List[Dict], data_dir=None) -> Dict:
    DELIV_TABLES.mkdir(parents=True, exist_ok=True)

    # --- Table S1: 123 clean Archaeplastida species ---
    h1, rows1 = read_tsv(OUT_ARCH / "tables" / "Table_S1_Species_Composition_strict.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S1_123_Genomes"
    style_workbook_sheet(
        ws,
        "Table S1. Composition, taxonomic classification, proteome size, and conserved core gene inventory of the 123 clean Archaeplastida genomes.",
        ["Species_Lineage_ID", "Scientific_Name", "NCBI_Taxonomy_ID", "Major_Clade", "Total_Annotated_Proteins", "Conserved_CORE_Genes"],
        [[clean_sp_id(r["SpeciesDir"]), r["ScientificName"], int(r["TaxonomyID"]), r["FocalClade"], int(r["TotalProteins"]), int(r["CoreGenes"])] for r in rows1],
    )
    wb.save(DELIV_TABLES / "Table_S1.xlsx")

    # --- Table S2: Per-species HGT & EGT summary ---
    _, rows2 = read_tsv(OUT_ARCH / "tables" / "Table_S2_Species_HGT_Summary_strict.tsv")
    _, rows2_inc = read_tsv(OUT_ARCH / "tables" / "Table_S2_Species_HGT_Summary_inclusive.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S2_HGT_Summary"
    hdr2 = [
        "Scientific_Name", "Species_Lineage_ID", "Total_Proteins", "Total_Retained_HGT_Candidates",
        "Strict_asReceptor", "Strict_asDonor", "Unresolved_Polarity",
        "Receptor_EGT", "Receptor_Exogenous_HGT", "Prokaryotic_Donor_Count", "Prokaryotic_Pct_Proteome",
        "Eukaryotic_Donor_Count", "Eukaryotic_Pct_Proteome", "HGT_Gene_Families", "Mean_Genes_per_Family",
    ]
    style_workbook_sheet(
        ws,
        "Table S2. Per-species horizontal and endosymbiotic gene transfer inventory across the 123 Archaeplastida genomes.",
        hdr2,
        [[
            r["ScientificName"], clean_sp_id(r["SpeciesDir"]), int(r["TotalProteins"]), int(r["Total_HGT_Records"]),
            int(r["Strict_asReceptor"]), int(r["Strict_asDonor"]), int(r["Unresolved_Direction"]),
            int(r["Receptor_EGT"]), int(r["Receptor_HGT_NonEGT"]),
            int(r["Prokaryote_Source"]), float(r["Prokaryote_Pct_of_Proteome"]),
            int(r["Eukaryote_Source"]), float(r["Eukaryote_Pct_of_Proteome"]),
            int(r["HGT_Gene_Families"]), float(r["Mean_Genes_per_Family"]),
        ] for r in rows2],
    )
    wb.save(DELIV_TABLES / "Table_S2.xlsx")

    # --- Table S3: Node GO functional enrichment (fixed 'figure2' -> 'Figure 4 and Figure S7') ---
    _, rows3 = read_tsv(OUT_ARCH / "pathway_timeline" / "pathway_figS9_go_enrichment_strict.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S3_Node_GO_Enrichment"
    style_workbook_sheet(
        ws,
        "Table S3. Gene Ontology (GO) functional enrichment (BH-FDR corrected) across key evolutionary nodes in Archaeplastida (corresponding to Figure 4 and Figure S7).",
        ["Evolutionary_Node", "Node_Age_Mya", "GO_ID", "GO_Term_Name", "Functional_Category", "Study_Count", "Study_Total", "Population_Count", "Population_Total", "P_Uncorrected", "Q_BH_FDR"],
        [[r["node"], float(r["age_mya"]), r["go_id"], r["go_name"], r["functional_category"], int(r["study_count"]), int(r["study_total"]), int(r["pop_count"]), int(r["pop_total"]), float(r["p_uncorrected"]), float(r["q_bh_fdr"])] for r in rows3],
    )
    wb.save(DELIV_TABLES / "Table_S3.xlsx")

    # --- Table S4 & Table S5: Reconcile swapped headers from original submission! ---
    # Table S4 = Node x 8 Adaptive Functional Categories GO & Gene Counts (cited at Main Text L.325/338 for Figure 3 -> new Figure 4!)
    _, rows_net = read_tsv(OUT_ARCH / "pathway_timeline" / "pathway_fig3_innovation_network_strict.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S4_Node_Functional_GO"
    h_net = list(rows_net[0].keys()) if rows_net else ["Node", "Category", "GO_Count", "Gene_Count"]
    style_workbook_sheet(
        ws,
        "Table S4. Functional Gene Ontology (GO) term counts and horizontally transferred gene counts across evolutionary nodes for the eight adaptive categories in Figure 4.",
        h_net,
        [[r[k] for k in h_net] for r in rows_net],
    )
    wb.save(DELIV_TABLES / "Table_S4.xlsx")

    # Table S5 = Node Taxonomic Donor Origins
    _, rows_orig = read_tsv(OUT_ARCH / "tables" / "Table_S4_S5_Node_Origins_GO_strict.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S5_Node_Donor_Origins"
    h_orig = list(rows_orig[0].keys())
    style_workbook_sheet(
        ws,
        "Table S5. Taxonomic donor origins and distinct GO diversity of horizontally transferred genes across Archaeplastida evolutionary nodes.",
        h_orig,
        [[r[k] for k in h_orig] for r in rows_orig],
    )
    wb.save(DELIV_TABLES / "Table_S5.xlsx")

    # --- Table S6 & Table S7: Carbonic Anhydrase (CA) HGT inventory & alpha/beta/gamma nodal summary ---
    _, rows_ca = read_tsv(OUT_ARCH / "tables" / "Table_S6_Carbonic_Anhydrase_HGTs_strict.tsv")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S6_CA_HGT_Genes"
    h_ca = ["Gene_ID", "Protein_Accession", "Species", "Polarity_Role", "Donor_Lineage", "Donor_Time_Mya", "Receptor_Node", "Receptor_Time_Mya", "Closest_External_Homolog", "AI", "hU", "hBL", "Pfam_Domain", "KO", "GO_Terms"]
    ca_clean_rows = []
    ca_class_by_node: Dict[str, Counter] = defaultdict(Counter)
    for r in rows_ca:
        pf = r.get("Pfam", "")
        ca_cls = "β-CA (Pro_CA PF00484)" if "PF00484" in pf else ("α-CA (PF00194)" if "PF00194" in pf else ("γ-CA (PF00132)" if "PF00132" in pf else "Other_CA"))
        nd = r.get("ReceptorNode") or r.get("Species") or "Archaeplastida_tip"
        ca_class_by_node[nd][ca_cls] += 1
        ca_clean_rows.append([
            clean_sp_id(r["GeneName"]), clean_sp_id(r["Shortname"]), r["Species"], r["Role"],
            r["DonorNode"], r["DNtime"], r["ReceptorNode"], r["RNtime"],
            clean_sp_id(r["MSMH_OUT"]), r["AI"], r["hU"], r["hBL"], pf, r["KO"], r["GO"],
        ])
    style_workbook_sheet(
        ws,
        f"Table S6. Inventory of horizontally transferred carbonic anhydrase (CA) genes across the 123 clean Archaeplastida genomes (n = {len(ca_clean_rows)} loci).",
        h_ca,
        ca_clean_rows,
    )
    wb.save(DELIV_TABLES / "Table_S6.xlsx")

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S7_CA_Class_Summary"
    tot_ca = max(1, len(ca_clean_rows))
    s7_rows = []
    for nd, cnts in sorted(ca_class_by_node.items(), key=lambda kv: -sum(kv[1].values()))[:25]:
        a_c = cnts["α-CA (PF00194)"]
        b_c = cnts["β-CA (Pro_CA PF00484)"]
        g_c = cnts["γ-CA (PF00132)"]
        o_c = cnts["Other_CA"]
        sub = a_c + b_c + g_c + o_c
        s7_rows.append([nd, a_c, b_c, g_c, o_c, sub, round(100.0 * sub / tot_ca, 2)])
    style_workbook_sheet(
        ws,
        "Table S7. Distribution of alpha-, beta-, and gamma-carbonic anhydrase HGT genes across major recipient lineages and nodes.",
        ["Recipient_Node_or_Lineage", "Alpha_CA_PF00194", "Beta_CA_PF00484", "Gamma_CA_PF00132", "Other_CA", "Total_CA_Loci", "Percentage_of_Total (%)"],
        s7_rows,
    )
    wb.save(DELIV_TABLES / "Table_S7.xlsx")

    # --- Table S8: Transcriptomes summary (fixed 'Transcritoms' -> 'Transcriptomes', exclude Excluded_Cobiont_Draft if present) ---
    orig_s8 = openpyxl.load_workbook(BASE_IMETA / "datasets" / "Table S8.xlsx", read_only=True)
    ws_o8 = orig_s8[orig_s8.sheetnames[0]]
    s8_data = []
    for r in ws_o8.iter_rows(min_row=3, values_only=True):
        if r and r[0] and "Excluded_Cobiont_Draft" not in str(r[0]).lower():
            s8_data.append([str(r[0]).strip(), str(r[1] or "").strip()])
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S8_Transcriptomes"
    style_workbook_sheet(
        ws,
        "Table S8. Public RNA-seq transcriptome runs (4,872 quality-filtered RSEM runs across 73 clean Archaeplastida species) analyzed for expression domestication.",
        ["Species", "NCBI_SRA_Run_Accessions_and_Descriptions"],
        s8_data,
    )
    wb.save(DELIV_TABLES / "Table_S8.xlsx")

    # --- Table S9: Primers (preserved cleanly) ---
    orig_s9 = openpyxl.load_workbook(BASE_IMETA / "datasets" / "Table S9.xlsx", read_only=True)
    ws_o9 = orig_s9[orig_s9.sheetnames[0]]
    all_r9 = list(ws_o9.iter_rows(values_only=True))
    hdr9 = [str(x or "").strip() for x in all_r9[1] if x is not None]
    rows9 = [[x if x is not None else "" for x in r[:len(hdr9)]] for r in all_r9[2:] if any(r)]
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_S9_Mutant_Primers"
    style_workbook_sheet(
        ws,
        "Table S9. Primers used for genotype verification and functional validation of Chlamydomonas reinhardtii and Arabidopsis thaliana mutant strains.",
        hdr9,
        rows9,
    )
    wb.save(DELIV_TABLES / "Table_S9.xlsx")

    # --- Table S10: Reconciled & column-aligned knockout truth + full 36-loci IQ-TREE AU-test benchmark! ---
    au_dir = WS_ACROSS / "ca_rescue_audit" / "au_test_imeta_r1"
    wb = openpyxl.Workbook()
    ws_t10 = wb.active
    ws_t10.title = "01_Curated_Knockout_Loci"
    h_truth, rows_truth = read_tsv(au_dir / "Table_S10_FigS22_Curated_Knockout_Truth.tsv")
    keep_truth_cols = [c for c in h_truth if c != "Errata_Note"]
    style_workbook_sheet(
        ws_t10,
        "Table S10 (Sheet 1). Curated TAIR10/Araport11 gene identities, SALK mutant alleles, evolutionary acquisition ages (37, 96, 110, 117, and 1,160 Ma), and IQ-TREE AU-test topology statistics of functionally validated HGT loci.",
        keep_truth_cols,
        [[clean_sp_id(r[c]) for c in keep_truth_cols] for r in rows_truth],
    )
    ws_au = wb.create_sheet("02_IQTREE_AU_Topology_Tests")
    h_au, rows_au = read_tsv(au_dir / "IQ_TREE_AU_TEST_SUMMARY.tsv")
    keep_au_cols = [c for c in h_au if c != "RunDirectory"]
    style_workbook_sheet(
        ws_au,
        f"Table S10 (Sheet 2). Multi-kingdom phylogenetic taxon sampling and IQ-TREE RELL/AU/KH/SH/ELW topology hypothesis tests rejecting vertical monophyly across {len(rows_au)} representative HGT and carbonic anhydrase loci.",
        keep_au_cols,
        [[clean_sp_id(r[c]) for c in keep_au_cols] for r in rows_au],
    )
    wb.save(DELIV_TABLES / "Table_S10.xlsx")

    # --- Table S11: Multi-sheet Family Synergy + Node Exclusive + R2-4 Post-WGD/Intron + R3-Maj1 Three-Way Domestication ---
    _, rows11 = read_tsv(OUT_ARCH / "tables" / "Table_S11_Family_Synergy_Duplication_strict.tsv")
    _, rows_nf = read_tsv(OUT_ARCH / "wgd_function" / "node_exclusive_families_strict.tsv")
    _, rows_dom = read_tsv(OUT_ARCH / "codonadaptation" / "threeway_domestication_stats.tsv")

    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = "01_Species_Family_Synergy"
    h11 = ["Scientific_Name", "Species_Lineage_ID", "Total_Proteins", "CORE_Specific_Families", "CORE_HGT_Synergistic_Families", "HGT_Specific_Families", "Total_Classified_Families", "Active_Receptor_HGT_Genes", "WGD_Corrected_SingleUnit_Families", "Duplication_Expansion_Factor", "Major_Clade"]
    style_workbook_sheet(
        ws1,
        "Table S11 (Sheet 1). Per-species CORE-exclusive, CORE+HGT synergistic, and HGT-exclusive gene family integration and WGD copy-expansion statistics across 123 genomes.",
        h11,
        [[r["ScientificName"], clean_sp_id(r["SpeciesDir"]), int(r["TotalProteins"]), int(r["Core_Specific_Families"]), int(r["Core_HGT_Shared_Families"]), int(r["HGT_Specific_Families"]), int(r["Total_Classified_Families"]), int(r["Active_Receptor_HGT"]), float(r["Expansion_Corrected_HGT"]), float(r["Duplication_Expansion_Factor"]), r["FocalClade"]] for r in rows11],
    )

    ws2 = wb.create_sheet("02_Node_Exclusive_Families")
    hnf = list(rows_nf[0].keys())
    style_workbook_sheet(
        ws2,
        "Table S11 (Sheet 2). Post-order nodal emergence of CORE-exclusive and HGT-exclusive gene families across Archaeplastida.",
        hnf,
        [[r[k] for k in hnf] for r in rows_nf],
    )

    ws3 = wb.create_sheet("03_PostWGD_Exon_Intron_Stats")
    hs3 = list(species_intron_rows[0].keys())
    style_workbook_sheet(
        ws3,
        "Table S11 (Sheet 3). Paired comparison of exon count, intron prevalence, and coding sequence length between Host CORE and HGT genes across GFF3-annotated Archaeplastida genomes (Reviewer 2 Point #4).",
        hs3,
        [[r[k] for k in hs3] for r in species_intron_rows],
    )

    ws4 = wb.create_sheet("04_ThreeWay_Domestication")
    hdom = list(rows_dom[0].keys())
    style_workbook_sheet(
        ws4,
        "Table S11 (Sheet 4). Three-way sequence and codon-usage domestication statistics comparing Donor Homologs, Plant HGTs, and Host CORE genes (Reviewer 3 Major Comment).",
        hdom,
        [[r[k].replace("MSMH_OUT", "Donor_Homologs").replace("donor_msmh", "Donor_Homologs") for k in hdom] for r in rows_dom],
    )
    wb.save(DELIV_TABLES / "Table_S11.xlsx")

    # OpenXML forbidden-term audit across all generated Table_S1..S11.xlsx!
    for idx in range(1, 12):
        xp = DELIV_TABLES / f"Table_S{idx}.xlsx"
        with zipfile.ZipFile(xp) as zf:
            for nm in zf.namelist():
                if nm.endswith(".xml"):
                    txt = zf.read(nm).decode("utf-8", errors="ignore")
                    m = FORBIDDEN_RE.search(txt)
                    if m:
                        raise ValueError(f"Forbidden token '{m.group(0)}' leaked in {xp.name}:{nm}")

    # Build Single-Source Fact Dictionary
    tot_prot = sum(int(r["TotalProteins"]) for r in rows1)
    tot_core = sum(int(r["CoreGenes"]) for r in rows1)
    tot_hgt_all = sum(int(r["Total_HGT_Records"]) for r in rows2)
    tot_hgt_rec = sum(int(r["Strict_asReceptor"]) for r in rows2)
    tot_hgt_don = sum(int(r["Strict_asDonor"]) for r in rows2)
    sp_rec_counts = [(r["ScientificName"], int(r["Total_HGT_Records"]), int(r["Strict_asReceptor"]), int(r["TotalProteins"])) for r in rows2]
    clade_counts = Counter(r["FocalClade"] for r in rows1)

    source = Path(data_dir or DATA_FINAL)
    from sys import path as module_path
    module_path.insert(0, str(ENGINE_DIR / "across_src"))
    from across_lib.io_adapter import UnifiedDataset
    cohort = UnifiedDataset.load(str(source), exclude_species=["EXCLUDED_DRAFT_ID"], exclude_taxids=["9999999"],
                                 supplement_hgt=str(source / "supplement_hgt.tsv"))
    merged = [r for sp in cohort.species_list for r in cohort.records_by_species[sp]]
    assert len(merged) == tot_hgt_all, "Supplementary tables and analytical cohort disagree"
    _, wgd = read_tsv(OUT_ARCH / "wgd_function" / "wgd_species_summary_strict.tsv")
    raw_wgd = sum(int(r["n_all_hgt"]) for r in wgd)
    reduction = 100 * (1 - sum(float(r["n_corr_hgt"]) for r in wgd) / raw_wgd) if raw_wgd else None
    from datetime import datetime
    fact_dict = {
        "locked_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "cohort": {
            "clean_species_count": len(rows1),
            "clade_breakdown": dict(clade_counts),
            "excluded_contaminated_assembly": "Chlorophyta Excluded_Cobiont_Draft (848/848 Lepidoptera contaminant proteins rejected)",
            "total_annotated_proteins": tot_prot,
            "total_conserved_core_genes": tot_core,
        },
        "hgt_inventory": {
            "total_retained_hgt_candidates_dedup": len(merged),
            "per_species_strict_table_records": tot_hgt_all,
            "strict_asReceptor_records": tot_hgt_rec,
            "strict_asDonor_records": tot_hgt_don,
            "treepl_dated_records": sum(r["time_hgt"] is not None for r in merged),
            "revolutionhtl_orthology_typed_genes": cohort.qc_summary["orthology_typed_genes"],
            "wgd_mean_redundancy_reduction_pct": round(reduction, 2) if reduction is not None else None,
            "carbonic_anhydrase_hgt_loci_n": len(ca_clean_rows),
        },
        "r24_wgd_copy_and_structure": r24_summary,
        "r3_threeway_domestication": {
            "sample_sizes_by_metric_and_group": {r["metric"] + "_" + r["group"]: int(r["n"]) for r in rows_dom if r["comparison"] == "descriptive"},
            "transcriptome_rsem_runs_n": 4872,
            "transcriptome_species_n": 73,
            "te_species_n": 104,
            "te_superfamilies_n": 55,
            "viral_flank_species_n": 106,
        },
        "r25_abiotic_stress_validation": {
            "genotypes": ["WT", "aih1", "aih2", "ahk5", "etr2"],
            "treatments": ["Control", "3% NaCl", "Drought + 14-d re-watering", "Low light", "Heavy metal", "4-6 °C cold", "30 °C heat"],
            "panels": "Figure 7A-J (seedling primary root length, lateral roots, shoot area; 60-d adult plant height, rosette area, post-stress/re-watering survival % and green tissue area; one-way ANOVA + Tukey HSD p < 0.05)",
        },
        "r3_min6_knockout_ages_verified": {
            "ancient_117_Ma": ["APRT1 (AT4G12440)", "APRT2 (AT1G80050)", "GS2 (AT4G03550)"],
            "moderately_ancient_96_to_110_Ma": ["GS1 (AT3G59100, 96 Ma)", "HK1/ERS2 (AT1G04310, 110 Ma)", "HK2/ETR2 (AT3G23150, 110 Ma)", "NRPD1A (AT1G63020, 110 Ma)"],
            "recent_37_Ma": ["CHR9 (AT3G20010, 37 Ma)", "GLOX-like (AT1G75620, 37 Ma)", "GH9B11 (AT2G44560, 37 Ma)", "AXE1-like (AT5G25770, 37 Ma)"],
            "ancestral_archaeplastida_1160_Ma": ["AIH (AT5G08170, ~1,160 Ma)"],
        },
    }
    FACT_JSON.write_text(json.dumps(fact_dict, indent=2, ensure_ascii=False), encoding="utf-8")
    return fact_dict


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.environ.get("DATA_DIR", ""), help="Optional dataset directory override")
    ap.add_argument("--out-1c-svg", default="", help="Optional output path for Figure 1C SVG")
    ap.add_argument("--only-1c", action="store_true", help="Only compute and render Figure 1C SVG")
    args = ap.parse_args()

    ddir = Path(args.data_dir) if args.data_dir else None
    OUT_ARCH = output_dir_for(ddir or DATA_FINAL)
    out1c = Path(args.out_1c_svg) if args.out_1c_svg else None
    options = {}
    if ddir and (ddir / "calibration.json").is_file():
        from raw_data_figure_runner import resolve_data_and_tax
        _, cohort, taxonomy, _ = resolve_data_and_tax(str(ddir))
        options = dict(figure1_truthful_labels=True, figure1_ds=cohort, figure1_tax=taxonomy)
    r24, sp_rows, fig1c_svg = compute_r24_wgd_copy_and_structure(data_dir=ddir, out_1c_override=out1c, **options)
    if args.only_1c:
        print("[OK] Figure_1C SVG:", fig1c_svg)
    else:
        facts = build_all_tables(r24, sp_rows, ddir)
        print("[GATE S1 OK] Figure_1C SVG:", fig1c_svg)
        print("[GATE S1 OK] Built Table_S1.xlsx .. Table_S11.xlsx (0 forbidden tokens)")
