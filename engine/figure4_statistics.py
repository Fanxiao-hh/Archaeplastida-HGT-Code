"""Compute the four plotted quantities for Figure 4 from finalized clean-cohort records."""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure 3 helper: figure4_statistics.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

SLOT = Path(__file__).resolve().parents[1]
INPUT = SLOT / "inputs"
ENGINE_ONT = SLOT.parent / "_engine/across_src/across_lib/data_imeta_go_categories.json"

MILES = ("Viridiplantae", "Streptophyta", "Embryophyta", "Tracheophyta", "Mesangiospermae", "Pentapetalae", "Rosids", "Fabids")
DATES = ("1160", "1150", "427.4", "423.0", "306.95", "196.0", "163.5", "125.0")
TRACKS = ("Streptophyta", "Chlorophyta", "Rhodophyta", "Glaucophyta")
DONORS = ("Archaea", "Bacteria", "Metazoa", "Fungi", "Other Opisthokonta", "Chromalveolate", "Other Eukaryota", "Viruses")
PIE = ("Bacteria", "Archaea", "Fungi", "Metazoa", "Chromalveolate", "Other Eukaryota", "Viruses")
COLORS = ("#669669", "#a17767", "#6b79ba", "#e85e37", "#c46aaa", "#3eb549", "#1e72b2", "#663b91")
DASH = (65.30, 92.50, 308.19, 347.37, 440.22, 448.74, 453.58, 457.96)
SIGMA = 4.5


def hashfile(p: Path) -> str:
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def xage(age: float) -> float:
    return 503.5 - min(max(float(age), 0.0), 1225.0) * 0.355


def modal(values):
    c = Counter(values)
    return min(c, key=lambda k: (-c[k], k))


def load_specific_go_mapping():
    raw_ont = json.loads(ENGINE_ONT.read_text(encoding="utf-8"))
    categories = raw_ont["canonical_categories_order"]
    # Use category-specific GO terms (multiplicity == 1, n=646) so generic upper-level
    # ontology roots (e.g. molecular_function, biological_process, binding) do not
    # artificially homogenize counts across all eight adaptive functional categories.
    specific = {gid: cats[0] for gid, cats in raw_ont["go_id_to_categories"].items() if len(cats) == 1}
    return categories, specific


def compute(data: Path) -> dict:
    provenance = json.loads((INPUT / "provenance.json").read_text(encoding="utf-8"))
    for p, sha in provenance["source_inputs"].items():
        if hashfile(data / p) != sha:
            raise ValueError("Cohort differs from annotation cache: " + p)
    cache = INPUT / "clean_cohort_go_annotations.tsv.gz"
    assert hashfile(cache) == provenance["cache_sha256"]
    categories, specific_map = load_specific_go_mapping()

    with gzip.open(cache, "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    groups = defaultdict(list)
    members = Counter()
    node_genes_rollup = Counter()
    node_genes_exact = Counter()
    represented = defaultdict(set)
    edges = defaultdict(set)
    counts = Counter()
    counts_exact = Counter()
    pies = Counter()
    ca = defaultdict(list)

    for r in rows:
        track = r["track"]
        members[track] += 1
        groups[track, r["family"]].append(r)

        nd_exact = r["exact"]
        nd_roll = r["rollup"]
        if nd_exact:
            node_genes_exact[nd_exact] += 1

        if r["ca_pfam"] or r["ca_curated"]:
            ca[nd_roll or "Outside eight milestones"].append(r)

        if not nd_roll:
            continue
        node_genes_rollup[nd_roll] += 1

        bycat = defaultdict(set)
        for go in r["go"].split(","):
            cat = specific_map.get(go)
            if cat:
                bycat[cat].add(go)

        for cat, terms in bycat.items():
            edges[nd_roll, cat].update(terms)
            counts[nd_roll, cat] += 1
            if nd_exact:
                counts_exact[nd_exact, cat] += 1
            represented[nd_roll].add(r["protein"])
            donor = r["donor"]
            pies[cat, donor if donor in PIE else "Other Eukaryota"] += 1

    peaks = Counter()
    bases = Counter()
    for (track, family), rs in sorted(groups.items()):
        rank = lambda r: (r["age_basis"].startswith("carrier"), "ancestral calibration" in r["age_basis"])
        quality = min(map(rank, rs))
        eligible = [r for r in rs if rank(r) == quality]
        age = max(float(r["age"]) for r in eligible)
        at_age = [r for r in eligible if float(r["age"]) == age]
        node = modal(r["node"] for r in at_age)
        selected = [r for r in at_age if r["node"] == node]
        donor = modal(r["donor"] for r in selected)
        assert donor in DONORS, (family, donor)
        peaks[track, node, age, donor] += 1
        bases[modal(r["age_basis"] for r in selected)] += 1

    def ca_summary(rs):
        loci = {r["locus"] for r in rs}
        return dict(
            proteins=len(rs),
            loci_or_unmapped_accessions=len(loci),
            mapped_loci=len({r["locus"] for r in rs if r["locus"] != r["protein"]}),
            unmapped_accessions=sum(r["locus"] == r["protein"] for r in rs),
            curated_proteins=sum(bool(r["ca_curated"]) for r in rs),
            PF00194=sum("PF00194" in r["ca_pfam"] for r in rs),
            PF00484=sum("PF00484" in r["ca_pfam"] for r in rs),
            PF00132=sum("PF00132" in r["ca_pfam"] for r in rs),
        )

    track_donors = {
        cl: [sum(v for (t, n, a, d), v in peaks.items() if t == cl and d == don) for don in DONORS]
        for cl in TRACKS
    }
    stats = dict(
        cohort_genomes=len(list(data.glob("A*_dir"))),
        carrier_genomes=len({r["protein"][:4] for r in rows}),
        acquisitions=len(rows),
        root_families=len({r["family"] for r in rows}),
        singleton_families=len({r["family"] for r in rows if r["family"].startswith("singleton:")}),
        core_overlap=provenance["overlap_CORE"],
        go_annotated=sum(bool(r["go"]) for r in rows),
        specific_go_terms=len(specific_map),
        donors8=list(DONORS),
        donors7=list(PIE),
        donor_proteins=dict(Counter(r["donor"] for r in rows)),
        milestones=list(MILES),
        categories=categories,
        track_proteins=dict(members),
        track_families={k: sum(v) for k, v in track_donors.items()},
        track_family_donors=track_donors,
        track_age_evidence=dict(bases),
        peaks=[dict(track=t, node=n, age_Ma=a, donor=d, families=v) for (t, n, a, d), v in sorted(peaks.items())],
        milestone_proteins=[node_genes_rollup[n] for n in MILES],
        milestone_exact_proteins=[node_genes_exact[n] for n in MILES],
        milestone_annotated=[len(represented[n]) for n in MILES],
        milestone_category_genes=[[counts[n, c] for c in categories] for n in MILES],
        milestone_category_exact_genes=[[counts_exact[n, c] for c in categories] for n in MILES],
        milestone_category_GO_numbers=[[len(edges[n, c]) for c in categories] for n in MILES],
        category_donors=[[pies[c, d] for d in PIE] for c in categories],
        category_totals=[sum(counts[n, c] for n in MILES) for c in categories],
        CA={n: ca_summary(ca[n]) for n in (*MILES, "Outside eight milestones")},
        CA_all=ca_summary(sum(ca.values(), [])),
    )
    assert (stats["cohort_genomes"], stats["acquisitions"], stats["root_families"], stats["core_overlap"]) == (123, 9881, 2055, 0)
    assert set(stats["donor_proteins"]) <= set(DONORS)
    assert stats["category_totals"] == list(map(sum, stats["category_donors"]))
    assert sum(members.values()) == len(rows)
    return stats


def curves(st: dict, track: str):
    x = np.linspace(24.9, 503.5, 958)
    yy = np.zeros((8, len(x)))
    nodes = defaultdict(Counter)
    for p in st["peaks"]:
        if p["track"] != track:
            continue
        pos = xage(p["age_Ma"])
        i = DONORS.index(p["donor"])
        val = p["families"]
        yy[i] += val * np.exp(-0.5 * ((x - pos) / SIGMA) ** 2)
        nodes[p["node"]][pos] += val
    peak = float(yy.max())
    top = next(v for v in (2, 4, 6, 8, 10, 12, 16, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300, 400, 500, 600, 800, 1000) if v >= max(1.0, peak))
    return x, yy, top, nodes


def write_outputs(s: dict, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    cats = s["categories"]
    g = s["milestone_category_genes"]
    terms = s["milestone_category_GO_numbers"]
    ca = s["CA"]

    (out / "Figure_4_statistics.json").write_text(json.dumps(s, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    with (out / "Figure_4_timeline_clade_counts.tsv").open("w", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Clade", "Proteins", "Root_Families", *DONORS])
        for t in TRACKS:
            w.writerow([t, s["track_proteins"][t], s["track_families"][t], *s["track_family_donors"][t]])

    with (out / "Figure_4_bipartite_go_network.tsv").open("w", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Evolutionary_Milestone", "Functional_Category", "Specific_GO_Terms", "Assigned_Proteins"])
        for i, m in enumerate(MILES):
            for j, c in enumerate(cats):
                w.writerow([m, c, terms[i][j], g[i][j]])

    with (out / "Figure_4_category_donor_pies.tsv").open("w", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Functional_Category", "Total_Proteins", *PIE])
        for j, c in enumerate(cats):
            w.writerow([c, s["category_totals"][j], *s["category_donors"][j]])

    with (out / "Figure_4_carbonic_anhydrase_nodes.tsv").open("w", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["Recipient_Milestone", *s["CA_all"].keys()])
        for name, r in [*ca.items(), ("All", s["CA_all"])]:
            w.writerow([name, *r.values()])

    max_go = max(max(row) for row in terms)
    cap = [
        "**Figure 4. Evolutionary timeline, paleoclimatic context, and adaptive functional innovations of horizontally acquired genes across 123 Archaeplastida genomes.**",
        f"Representative Archaeplastida lineages (top ecological panorama and 10 taxonomic groups) and eight dated Viridiplantae/Streptophyta evolutionary milestones (`1,160` to `125.0 Ma`) project onto the `1,200` to `0 Mya` geological timeline. The four stacked clade tracks summarize `{s['acquisitions']:,}` exogenous acquisitions across `{s['root_families']:,}` root orthologous families in `{s['cohort_genomes']}` genomes ("
        + "; ".join(f"*{t}*: `{s['track_families'][t]:,}` families from `{s['track_proteins'][t]:,}` proteins" for t in TRACKS)
        + "), decomposed across eight donor lineages (`Line color`).",
        "Below the clade tracks, Phanerozoic–Proterozoic atmospheric `CO2` (green shaded curve, `0.0%–0.4%`) and `O2` (blue shaded curve, `0%–30%`) trajectories provide paleoclimatic context alongside horizontally transferred carbonic anhydrase acquisitions (`"
        + f"{s['CA_all']['curated_proteins']}` curated carbonic anhydrase proteins and `{s['CA_all']['PF00484']}` `PF00484` beta-carbonic anhydrase records across the clean cohort; Tables S6–S7).",
        f"The bipartite network connects the eight evolutionary milestones (`{sum(s['milestone_proteins']):,}` milestone-assigned Viridiplantae/Streptophyta acquisitions, `{sum(s['milestone_annotated']):,}` matching `{s['specific_go_terms']}` category-specific Gene Ontology identifiers) to eight adaptive functional categories (`Function Terms`; curve color denotes target functional category and `Line thickness` scales with distinct category-specific GO term counts up to `{max_go}` GO terms per node-category link; Tables S3–S5).",
        "Donor-composition pie charts (`Pie color`, seven external donor groups) and bold category totals above each functional label report clean-cohort protein assignments across the eight milestones: "
        + ", ".join(f"{c} (`{v:,}`)" for c, v in zip(cats, s["category_totals"]))
        + ". Bottom schematic depicts the external microbial and eukaryotic `GENE POOL` supplying horizontal acquisitions.",
    ]
    (out / "Figure_4_caption_updated.md").write_text("\n\n".join(cap) + "\n", encoding="utf-8")
