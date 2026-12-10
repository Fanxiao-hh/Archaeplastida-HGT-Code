import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: taxonomy.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/taxonomy', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Zero-hardcoding NCBI taxonomy & divergence timeline engine (TaxonContext)."""

import hashlib
import marshal
import os
import tempfile
from collections import defaultdict

# Add bundled pure-Python ete3 fallback if system Python lacks ete3
import sys
for _cand_vpy in (
    os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "vendor_py"),
    "data/local_inputs",
):
    if os.path.isdir(_cand_vpy) and _cand_vpy not in sys.path:
        sys.path.append(_cand_vpy)
        break

from ete3 import Tree as ETree


PLASTID_EUK_TAXIDS = {"33090", "2763", "38254", "2762"}  # Viridiplantae, Rhodophyta, Glaucocystophyceae
CRASH_KEYWORDS = (
    "Chromalveol", "Rhizaria", "Stramenopiles", "Alveolata", "Haptophyta", "Haptista",
    "Cryptophy", "Dinophy", "Dinoflagellata", "Bacillariophy", "Chrysophy", "Ochrophyta",
    "Cercozoa", "Foraminifera", "Ciliophora", "Apicomplexa", "Perkinsozoa", "Oomycota",
    "Eustigmatophy", "Pelagophy", "Dictyochophy", "Raphidophy", "Bolidophy", "PX clade",
)
CRASH_ROOT_TAXIDS = {"2696291", "33634", "33630", "543769", "2830", "3027", "233"}  # Sar, Stramenopiles, Alveolata, Rhizaria, Haptophyta, Cryptophyceae, Chromalveolata


class TaxonContext:
    """Dynamic taxonomy & molecular clock resolver backed by nodes.dmp, names.dmp, and TimeLine.txt."""

    def __init__(self, taxdump_dir, timeline_path=None):
        self.taxdump_dir = taxdump_dir
        self.timeline_path = timeline_path
        self.parent_of = {}
        self.rank_of = {}
        self.name_of = {}
        self.name_to_taxid = {}
        self.time_of = {}
        self._lineage_cache = {}
        nodes_p = os.path.join(taxdump_dir, "nodes.dmp")
        names_p = os.path.join(taxdump_dir, "names.dmp")
        st_n = os.stat(nodes_p)
        st_m = os.stat(names_p) if os.path.isfile(names_p) else None
        sig = f"{os.path.abspath(nodes_p)}:{st_n.st_size}:{st_n.st_mtime_ns}:{st_m.st_size if st_m else 0}:{st_m.st_mtime_ns if st_m else 0}"
        cache_p = os.path.join(tempfile.gettempdir(), f"across_tax_{hashlib.sha1(sig.encode()).hexdigest()[:16]}.marshal")
        loaded_fast = False
        if os.path.isfile(cache_p):
            try:
                with open(cache_p, "rb") as cf:
                    self.parent_of, self.rank_of, self.name_of, self.name_to_taxid = marshal.load(cf)
                loaded_fast = True
            except Exception:
                loaded_fast = False
        if not loaded_fast:
            self._load_nodes(nodes_p)
            if os.path.isfile(names_p):
                self._load_names(names_p)
            try:
                tmp_c = f"{cache_p}.{os.getpid()}"
                with open(tmp_c, "wb") as cf:
                    marshal.dump((self.parent_of, self.rank_of, self.name_of, self.name_to_taxid), cf)
                os.replace(tmp_c, cache_p)
            except Exception:
                pass
        if timeline_path and os.path.isfile(timeline_path):
            self._load_timeline(timeline_path)

    def _load_nodes(self, path):
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t|\t")
                if len(parts) < 3:
                    continue
                tx, pa, rk = parts[0].strip(), parts[1].strip(), parts[2].strip()
                if tx and pa:
                    self.parent_of[tx] = pa
                    self.rank_of[tx] = rk

    def _load_names(self, path):
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t|\t")
                if len(parts) < 4:
                    continue
                tx = parts[0].strip()
                nm = parts[1].strip()
                cls = parts[3].rstrip("\t|").strip()
                if tx and nm:
                    self.name_to_taxid.setdefault(nm, tx)
                    self.name_to_taxid.setdefault(nm.replace(" ", "_"), tx)
                    if cls == "scientific name":
                        self.name_of[tx] = nm
                        self.name_to_taxid[nm] = tx
                        self.name_to_taxid[nm.replace(" ", "_")] = tx

    def _load_timeline(self, path):
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) >= 4 and p[2].strip() and p[3].strip() not in ("", "NA"):
                    try:
                        self.time_of[p[2].strip()] = float(p[3].strip())
                    except ValueError:
                        pass

    def lineage(self, taxid):
        """Return [taxid, parent, ..., '1'] from tip to root."""
        tx = str(taxid).strip()
        if not tx:
            return []
        if tx in self._lineage_cache:
            return self._lineage_cache[tx]
        path, cur, seen = [], tx, set()
        while cur and cur not in seen:
            seen.add(cur)
            path.append(cur)
            if cur == "1":
                break
            cur = self.parent_of.get(cur)
        self._lineage_cache[tx] = path
        return path

    def find_rank(self, taxid, target_ranks):
        """Return first ancestor taxid whose rank is in target_ranks."""
        if isinstance(target_ranks, str):
            target_ranks = (target_ranks,)
        for tx in self.lineage(taxid):
            if self.rank_of.get(tx) in target_ranks:
                return tx
        return None

    def sci_name(self, taxid, fallback=""):
        tx = str(taxid).strip()
        return self.name_of.get(tx, fallback or tx)

    def lca(self, taxids):
        """Lowest common ancestor taxid for an iterable of taxids."""
        valid = [str(t).strip() for t in taxids if t and str(t).strip() in self.parent_of]
        if not valid:
            return "1"
        paths = [list(reversed(self.lineage(t))) for t in valid]
        min_len = min(len(p) for p in paths)
        lca_tx = "1"
        for i in range(min_len):
            cand = paths[0][i]
            if all(p[i] == cand for p in paths[1:]):
                lca_tx = cand
            else:
                break
        return lca_tx

    def resolve_focal_clade(self, taxid, clade_rank="auto"):
        """Assign a clean high-level clade name (e.g., Phylum/Class) without any hardcoded species list."""
        if clade_rank != "auto":
            anc = self.find_rank(taxid, (clade_rank,))
            if anc:
                return self.sci_name(anc)
        for rk in ("phylum", "class", "kingdom", "superkingdom", "domain"):
            anc = self.find_rank(taxid, (rk,))
            if anc:
                nm = self.sci_name(anc)
                if nm == "Glaucocystophyceae":
                    return "Glaucophyta"
                return nm
        return "Unclassified"

    def is_plastid_focal_group(self, species_taxids):
        """Detect automatically whether the focal dataset represents Archaeplastida / plastid algae."""
        hits = 0
        valid = 0
        for tx in species_taxids:
            lin = set(self.lineage(tx))
            if not lin:
                continue
            valid += 1
            if lin & PLASTID_EUK_TAXIDS:
                hits += 1
        return valid > 0 and (hits / valid) >= 0.5

    def should_split_egt(self, species_taxids, egt_mode="auto"):
        if egt_mode == "none":
            return False
        if egt_mode in ("plastid", "mitochondria"):
            return True
        return self.is_plastid_focal_group(species_taxids)

    def node_is_egt(self, node_str, mmsh_str="", egt_mode="plastid"):
        """Evaluate whether a donor/receptor node or MMSH string represents EGT under the active mode."""
        if not egt_mode or egt_mode == "none":
            return False
        s = f"{node_str or ''} {mmsh_str or ''}"
        if egt_mode == "mitochondria":
            return "Alphaproteobacteria" in s or "Rickettsiales" in s
        # plastid mode (primary Cyanobacteria + secondary CRASH/SAR/Haptophyta/Cryptophyceae)
        if "Cyanobact" in s:
            return True
        if any(k in s for k in CRASH_KEYWORDS):
            return True
        # Also check @@taxid if present
        if "@@" in (mmsh_str or ""):
            tx = mmsh_str.split(",")[0].split("@@")[-1].strip()
            lin = set(self.lineage(tx))
            if "1117" in lin or (lin & CRASH_ROOT_TAXIDS):  # 1117 = Cyanobacteriota
                return True
        return False

    def classify_high_taxon(self, node_str="", mmsh_str=""):
        """Classify an external node or sequence string into universal high-level taxonomic groups:
        Bacteria, Archaea, Fungi, Metazoa, Chromalveolata, Viridiplantae, Rhodophyta, Glaucophyta, Amoebozoa, Viruses, Other_Euk.
        """
        # 1) Try exact taxid resolution from @@taxid or taxid_NNN first
        tx = None
        if mmsh_str and "@@" in mmsh_str:
            cand = mmsh_str.split(",")[0].split("@@")[-1].strip()
            if cand in self.parent_of:
                tx = cand
        if not tx and node_str:
            last = node_str.split(".")[-1].strip()
            if last.startswith("taxid_"):
                cand = last[6:]
                if cand in self.parent_of:
                    tx = cand
            elif last in self.name_to_taxid:
                tx = self.name_to_taxid[last]

        if tx:
            lin = set(self.lineage(tx))
            if "2" in lin:
                return "Bacteria"
            if "2157" in lin:
                return "Archaea"
            if "10239" in lin:
                return "Viruses"
            if "4751" in lin:
                return "Fungi"
            if "33208" in lin:
                return "Metazoa"
            if "33090" in lin:
                return "Viridiplantae"
            if "2763" in lin:
                return "Rhodophyta"
            if "38254" in lin:
                return "Glaucophyta"
            if "27689" in lin:
                return "Archaeplastida"
            if "554915" in lin:
                return "Amoebozoa"
            if lin & CRASH_ROOT_TAXIDS:
                return "Chromalveolata"
            if "2759" in lin:
                return "Other_Euk"

        # 2) String fallback for dotted / double-dashed lineage labels
        comb = f"{node_str or ''}.{mmsh_str or ''}"
        if comb.startswith("Bacteria") or ".Bacteria" in comb or "Bacteria--" in comb:
            return "Bacteria"
        if comb.startswith("Archaea") or ".Archaea" in comb or "Archaea--" in comb:
            return "Archaea"
        if "Viruses" in comb or "Virus" in comb:
            return "Viruses"
        if "Fungi" in comb:
            return "Fungi"
        if "Metazoa" in comb:
            return "Metazoa"
        if any(k in comb for k in CRASH_KEYWORDS) or ".Sar." in comb or "--Sar--" in comb:
            return "Chromalveolata"
        if "Viridiplantae" in comb or "Streptophyta" in comb or "Chlorophyta" in comb:
            return "Viridiplantae"
        if "Rhodophyta" in comb:
            return "Rhodophyta"
        if "Glaucocystophyceae" in comb or "Glaucophyta" in comb:
            return "Glaucophyta"
        if "Archaeplastida" in comb:
            return "Archaeplastida"
        if "Amoebozoa" in comb:
            return "Amoebozoa"
        if "Eukaryota" in comb or "Opisthokonta" in comb:
            return "Other_Euk"
        return "Unknown"

    def resolve_phylum_of_partner(self, node_str="", mmsh_str=""):
        """Extract clean phylum (or class fallback) name and taxid for donor/receptor partner."""
        tx = None
        if mmsh_str and "@@" in mmsh_str:
            cand = mmsh_str.split(",")[0].split("@@")[-1].strip()
            if cand in self.parent_of:
                tx = cand
        if not tx and node_str:
            for seg in reversed(node_str.replace("--", ".").split(".")):
                seg = seg.strip()
                if seg.startswith("taxid_"):
                    cand = seg[6:]
                    if cand in self.parent_of:
                        tx = cand
                        break
                elif seg in self.name_to_taxid:
                    tx = self.name_to_taxid[seg]
                    break
        if tx:
            phy_tx = self.find_rank(tx, ("phylum",)) or self.find_rank(tx, ("class", "superphylum", "kingdom"))
            if phy_tx:
                return self.sci_name(phy_tx), phy_tx
        # String fallback
        if mmsh_str and "--" in mmsh_str:
            parts = mmsh_str.split(",")[0].split("--")
            if len(parts) >= 2 and parts[1].strip() not in ("NA", ""):
                nm = parts[1].strip()
                return nm, self.name_to_taxid.get(nm, "")
        return "", ""

    def build_species_tree(self, species_to_taxid, collapse_singletons=False):
        """Build a ladderized ete3 tree of the focal species, annotating each internal node with:
        node.taxid, node.rank, node.sci_name, node.age_mya.
        Handles multiple assemblies sharing one taxid by attaching species leaves under that taxid node.
        """
        nodes = {}
        taxid_to_species = defaultdict(list)
        for sp, tx in species_to_taxid.items():
            if tx and str(tx) in self.parent_of:
                taxid_to_species[str(tx)].append(sp)

        def get_tax_node(tx):
            if tx not in nodes:
                nm = self.sci_name(tx, tx)
                rk = self.rank_of.get(tx, "")
                label = f"{rk}|{nm}" if rk else nm
                n = ETree(name=label)
                n.add_features(taxid=tx, rank=rk, sci_name=nm, is_species_leaf=False)
                nodes[tx] = n
            return nodes[tx]

        all_ancestors_with_children = set()
        for tx in taxid_to_species:
            for anc in self.lineage(tx)[1:]:
                all_ancestors_with_children.add(anc)

        for tx, sp_list in taxid_to_species.items():
            anc_path = list(reversed(self.lineage(tx)))
            for i in range(len(anc_path) - 1):
                p_node = get_tax_node(anc_path[i])
                c_node = get_tax_node(anc_path[i + 1])
                if c_node.up is None:
                    p_node.add_child(c_node)
            tip_tax_node = get_tax_node(tx)
            if len(sp_list) == 1 and tx not in all_ancestors_with_children:
                sp = sp_list[0]
                tip_tax_node.name = sp
                tip_tax_node.add_features(
                    taxid=tx,
                    rank="species",
                    sci_name=self.sci_name(tx, sp),
                    is_species_leaf=True,
                )
            else:
                for sp in sorted(sp_list):
                    lf = ETree(name=sp)
                    lf.add_features(
                        taxid=tx,
                        rank="species",
                        sci_name=self.sci_name(tx, sp),
                        is_species_leaf=True,
                    )
                    tip_tax_node.add_child(lf)

        # Prune root down to the lowest common ancestor of all species leaves so root age matches the focal clade
        lca_tx = self.lca(list(taxid_to_species.keys()))
        root = nodes.get(lca_tx) or nodes.get("1")
        if root is None and nodes:
            # Find any top-most unparented node
            roots = [n for n in nodes.values() if n.up is None]
            if len(roots) == 1:
                root = roots[0]
            else:
                root = ETree(name="no rank|root")
                root.add_features(taxid="1", rank="no rank", sci_name="root", is_species_leaf=False)
                for r in roots:
                    root.add_child(r)

        if root:
            if collapse_singletons:
                for n in list(root.traverse("postorder")):
                    if not n.is_leaf() and len(n.children) == 1 and n.up is not None:
                        child = n.children[0]
                        n.up.add_child(child)
                        n.detach()
            self.calibrate_tree_ages(root)
            root.ladderize()
        return root

    def calibrate_tree_ages(self, root, default_root_age=1600.0):
        """Annotate node.age_mya on an ete3 tree using TimeLine.txt anchors + topological interpolation."""
        if root is None:
            return
        for n in root.traverse("postorder"):
            tx = getattr(n, "taxid", "")
            if n.is_leaf():
                n.add_features(desc_time=0.0, desc_dist=0)
            elif tx in self.time_of:
                n.add_features(desc_time=self.time_of[tx], desc_dist=0)
            else:
                best = min(n.children, key=lambda c: getattr(c, "desc_dist", 10**9))
                n.add_features(desc_time=getattr(best, "desc_time", 0.0), desc_dist=getattr(best, "desc_dist", 0) + 1)

        for n in root.traverse("preorder"):
            tx = getattr(n, "taxid", "")
            if n.is_root():
                at = self.time_of.get(tx, max(getattr(n, "desc_time", 0.0) * 1.1, default_root_age))
                n.add_features(anc_time=at, anc_dist=0)
            elif tx in self.time_of:
                n.add_features(anc_time=self.time_of[tx], anc_dist=0)
            else:
                n.add_features(anc_time=getattr(n.up, "anc_time", default_root_age),
                               anc_dist=getattr(n.up, "anc_dist", 0) + 1)

        for n in root.traverse():
            tx = getattr(n, "taxid", "")
            if n.is_leaf():
                n.add_feature("age_mya", 0.0)
            elif tx in self.time_of:
                n.add_feature("age_mya", float(self.time_of[tx]))
            else:
                ad = getattr(n, "anc_dist", 0)
                dd = getattr(n, "desc_dist", 0)
                at = getattr(n, "anc_time", 0.0)
                dt = getattr(n, "desc_time", 0.0)
                age = at + (dt - at) * ad / (ad + dd) if (ad + dd) > 0 else at
                n.add_feature("age_mya", float(age))
