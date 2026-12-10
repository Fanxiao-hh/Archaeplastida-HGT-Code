import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: summary_tables.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/summary_tables', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Automated Supplementary Table exporter (Table S1, S2, S4/S5, S6/S7, S11 equivalents in TSV + multi-sheet XLSX)."""

import os
from collections import Counter, defaultdict

from .style import clean_species_display
from .skills_landscape_pathway import _norm_family_id, _record_family_id


def _write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    return path


def export_summary_tables(ds, tax, outdir, receptor_mode="strict"):
    """Generate publication-ready cross-genome summary tables for any taxonomic group."""
    os.makedirs(outdir, exist_ok=True)
    infer_unres = (receptor_mode == "inclusive")
    split_egt = tax.should_split_egt(ds.species_taxid.values(), "auto")

    # 1. Table S1 & Table S2: Species composition + HGT counts
    s1_hdr = ["SpeciesCode", "SpeciesDir", "ScientificName", "TaxonomyID", "FocalClade", "TotalProteins", "CoreGenes"]
    s2_hdr = [
        "ScientificName", "SpeciesDir", "TotalProteins",
        "Total_HGT_Records", "Strict_asReceptor", "Strict_asDonor", "Unresolved_Direction",
        "Active_Receptor_Used", "Receptor_EGT", "Receptor_HGT_NonEGT",
        "Prokaryote_Source", "Prokaryote_Pct_of_Proteome",
        "Eukaryote_Source", "Eukaryote_Pct_of_Proteome",
        "HGT_Gene_Families", "Mean_Genes_per_Family",
    ]
    s1_rows, s2_rows = [], []

    # 2. Table S11: Core vs Shared vs HGT-specific gene families & duplication correction
    s11_hdr = [
        "ScientificName", "SpeciesDir", "TotalProteins",
        "Core_Specific_Families", "Core_HGT_Shared_Families", "HGT_Specific_Families",
        "Total_Classified_Families", "Active_Receptor_HGT", "Annotated_Receptor_HGT",
        "Duplication_Expansion_Factor", "Expansion_Corrected_HGT", "FocalClade",
    ]
    s11_rows = []

    # Node-level & Carbonic Anhydrase accumulators
    node_donor_counts = defaultdict(Counter)
    node_go_set = defaultdict(set)
    ca_rows = []
    ca_node_counts = Counter()

    CA_KEYWORDS = ("PF00194", "PF00484", "PF00132", "K01672", "K01673", "K01674", "GO:0004089", "IPR001148", "IPR001765")

    for sp in ds.species_list:
        tx = ds.species_taxid.get(sp, "")
        sci = clean_species_display(sp, tax.sci_name(tx, ""))
        clade = tax.resolve_focal_clade(tx) if tx else "Unclassified"
        n_prot = ds.species_protein_count.get(sp, 0)
        core_ids = ds.species_core_ids.get(sp, set())
        gene_hog = ds.species_gene_hog.get(sp, {})
        recs = ds.records_by_species.get(sp, [])

        code = sp.split("_", 1)[0] if "_" in sp else sp
        s1_rows.append([code, sp, sci, tx, clade, n_prot, len(core_ids)])

        n_strict_rec = sum(1 for r in recs if r["role"] == "asReceptor")
        n_strict_don = sum(1 for r in recs if r["role"] == "asDonor")
        n_unres = sum(1 for r in recs if r["role"] not in ("asReceptor", "asDonor"))

        active_recs = [r for r in recs if ds.resolve_effective_role(r, infer_unresolved_receptor=infer_unres) == "asReceptor"]
        n_egt = n_hgt_pure = n_prok = n_euk = n_annot = 0
        hgt_fams = set()

        for r in active_recs:
            is_egt = split_egt and tax.node_is_egt(r["donor_node"], r["msmh_out"], "plastid")
            if is_egt:
                n_egt += 1
            else:
                n_hgt_pure += 1
            high_cat = tax.classify_high_taxon(r["donor_node"], r["msmh_out"])
            if high_cat in ("Bacteria", "Archaea"):
                n_prok += 1
            elif high_cat not in ("Unknown", "Viruses"):
                n_euk += 1
            fam = _record_family_id(ds, r, gene_hog)
            if fam:
                hgt_fams.add(fam)
            if any(r.get(k) for k in ("go", "kegg", "ko", "pfam", "eggnog", "interpro")):
                n_annot += 1

            # Node aggregation
            rnode = (r["receptor_node"] or "").split(".")[-1] or sci
            node_donor_counts[rnode][high_cat] += 1
            if r.get("go"):
                for g in r["go"].split(","):
                    if g.strip().startswith("GO:"):
                        node_go_set[rnode].add(g.strip())

            # Carbonic anhydrase check
            blob = " ".join(str(r.get(k, "")) for k in ("pfam", "ko", "go", "interpro", "eggnog", "panther"))
            if any(ck in blob for ck in CA_KEYWORDS):
                ca_rows.append([
                    r["gene_name"], r["shortname"], sci, r["role"], r["donor_node"], r["dn_time"],
                    r["receptor_node"], r["rn_time"], r["msmh_out"], r["ai"], r["hu"], r["hbl"],
                    r["pfam"], r["ko"], r["go"],
                ])
                ca_node_counts[rnode] += 1

        prok_pct = round(100.0 * n_prok / n_prot, 4) if n_prot else 0.0
        euk_pct = round(100.0 * n_euk / n_prot, 4) if n_prot else 0.0
        mean_per_fam = round(len(active_recs) / len(hgt_fams), 3) if hgt_fams else 0.0

        s2_rows.append([
            sci, sp, n_prot, len(recs), n_strict_rec, n_strict_don, n_unres,
            len(active_recs), n_egt, n_hgt_pure,
            n_prok, prok_pct, n_euk, euk_pct, len(hgt_fams), mean_per_fam,
        ])

        # Family overlap with CORE
        core_fams = {_norm_family_id(gene_hog.get(cid)) for cid in core_ids} - {""}
        shared_fams = core_fams & hgt_fams
        core_only = core_fams - hgt_fams
        hgt_only = hgt_fams - core_fams
        tot_fams = len(core_only) + len(shared_fams) + len(hgt_only)
        dup_factor = max(1.0, len(active_recs) / max(1, len(hgt_fams)))
        corr_hgt = round(len(active_recs) / dup_factor, 1)

        s11_rows.append([
            sci, sp, n_prot, len(core_only), len(shared_fams), len(hgt_only),
            tot_fams, len(active_recs), n_annot, round(dup_factor, 3), corr_hgt, clade,
        ])

    # Table S4/S5: Evolutionary node origins & GO counts
    donor_cols = ["Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Viruses", "Other_Euk", "Unknown"]
    s4_hdr = ["EvolutionaryNode", "Total_Receptor_Genes", "Distinct_GO_Terms"] + donor_cols
    s4_rows = []
    for nd, cnts in sorted(node_donor_counts.items(), key=lambda kv: -sum(kv[1].values())):
        tot = sum(cnts.values())
        s4_rows.append([nd, tot, len(node_go_set[nd])] + [cnts.get(c, 0) for c in donor_cols])

    ca_hdr = ["GeneName", "Shortname", "Species", "Role", "DonorNode", "DNtime", "ReceptorNode", "RNtime", "MSMH_OUT", "AI", "hU", "hBL", "Pfam", "KO", "GO"]

    paths = [
        _write_tsv(os.path.join(outdir, f"Table_S1_Species_Composition_{receptor_mode}.tsv"), s1_hdr, s1_rows),
        _write_tsv(os.path.join(outdir, f"Table_S2_Species_HGT_Summary_{receptor_mode}.tsv"), s2_hdr, s2_rows),
        _write_tsv(os.path.join(outdir, f"Table_S4_S5_Node_Origins_GO_{receptor_mode}.tsv"), s4_hdr, s4_rows),
        _write_tsv(os.path.join(outdir, f"Table_S6_Carbonic_Anhydrase_HGTs_{receptor_mode}.tsv"), ca_hdr, ca_rows),
        _write_tsv(os.path.join(outdir, f"Table_S11_Family_Synergy_Duplication_{receptor_mode}.tsv"), s11_hdr, s11_rows),
    ]

    # Also write multi-sheet Excel workbook if openpyxl is available
    try:
        import openpyxl
        wb = openpyxl.Workbook()
        wb.remove(wb.active)
        for title, hdr, rows in (
            ("Table_S1_Species", s1_hdr, s1_rows),
            ("Table_S2_HGT_Summary", s2_hdr, s2_rows),
            ("Table_S4_S5_Nodes", s4_hdr, s4_rows),
            ("Table_S6_CarbonicAnhydrase", ca_hdr, ca_rows),
            ("Table_S11_Families_WGD", s11_hdr, s11_rows),
        ):
            ws = wb.create_sheet(title=title)
            ws.append(hdr)
            for r in rows:
                ws.append(r)
        xlsx_p = os.path.join(outdir, f"Updated_Supplementary_Tables_{receptor_mode}.xlsx")
        wb.save(xlsx_p)
        paths.append(xlsx_p)
    except Exception:
        pass

    return paths
