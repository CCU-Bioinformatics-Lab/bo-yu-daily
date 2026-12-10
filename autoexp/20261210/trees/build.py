#!/usr/bin/env python3
"""Real-side tumour clone tree tables in one schema (autoexp 20261210).

Writes tumors.tsv, edges.tsv, clones.tsv into OUT. Definitions and caveats: README.md next to this file.
Inputs are read-only downloads under /big8_disk/boyu114/benchmark_data plus two R exports in OUT/work
(made by run.sh with tools/sc_panel_export.R) and two lab_report tables (MPN, CML).

Usage: python3 -I autoexp/20261210/trees/build.py <out_dir>
"""
import csv
import importlib.util
import io
import re
import statistics
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

B = Path("/big8_disk/boyu114/benchmark_data")
REPO = Path(__file__).resolve().parents[3]
TX = B / "TRACERx/Frankell2023_zenodo7822002"

_spec = importlib.util.spec_from_file_location("sc", REPO / "tools/sc_truncal_vs_clones.py")
sc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sc)

T_COLS = ["dataset", "tumor_id", "cancer_type", "modality", "N_raw", "N", "truncal_fraction", "truncal_def",
          "truncal_fraction_alt", "tree_score_raynaud", "tree_score_source", "r", "shape_class", "max_depth",
          "n_leaves", "has_polytomy", "max_children", "n_founders", "has_topology", "n_snv_total", "n_cells",
          "pass_filter", "filter_rule", "notes"]
E_COLS = ["dataset", "tumor_id", "parent", "child"]
C_COLS = ["dataset", "tumor_id", "clone_id", "ccf", "n_snv", "cell_fraction", "is_trunk"]


def fnum(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def star_max(n):
    return 1 - 1 / (n - 1)


def shape_class(r):
    return "linear" if r < 0.25 else ("star" if r > 0.75 else "mixed")


def shape(edges, root="root"):
    """edges: (parent, child) incl. root edges. Returns dict of topology stats on tumour clones (root excluded).
    Depth counted from the founder clone(s) (depth 0). Tree score only for a single founder."""
    kids = defaultdict(list)
    nodes = set()
    for p, c in edges:
        kids[p].append(c)
        if p != root:
            nodes.add(p)
        nodes.add(c)
    founders = kids[root]
    depth = {}
    stack = [(f, 0) for f in founders]
    while stack:
        v, d = stack.pop()
        assert v not in depth, "cycle / not a tree"
        depth[v] = d
        stack.extend((c, d + 1) for c in kids[v])
    assert set(depth) == nodes, "tree not connected"
    leaves = [v for v in nodes if not kids[v]]
    maxk = max((len(kids[v]) for v in nodes), default=0)
    n = len(nodes)
    out = dict(N=n, max_depth=max(depth.values()), n_leaves=len(leaves), max_children=maxk,
               has_polytomy=int(maxk >= 3), n_founders=len(founders), tree_score=None)
    if len(founders) == 1 and n >= 2:
        out["tree_score"] = 1 - statistics.fmean(depth[l] for l in leaves) / (n - 1)
    return out


def add_shape(row, ts, n):
    row["tree_score_raynaud"] = ts
    if ts is not None and n is not None and n >= 3:
        row["r"] = ts / star_max(n)
        row["shape_class"] = shape_class(row["r"])


def blank(dataset, tid, **kw):
    r = {c: "" for c in T_COLS}
    r.update(dataset=dataset, tumor_id=tid, **kw)
    return r


def tsv(path):
    return csv.DictReader(open(path), delimiter="\t")


# ---------------------------------------------------------------- TRACERx
def tracerx():
    der = TX / "derived_tsv"
    hist = {r["tumour_id"]: r["histology_3"] for r in tsv(der / "tumour_histology.tsv")}
    meta = {r["tumour_id"]: r for r in tsv(der / "tree_meta.tsv")}
    met = {r["tumour_id"]: r for r in tsv(TX / "extracted/figurecode/data/20221110_TRACERx421_evolutionary_metrics.tsv")}
    E = defaultdict(list)
    for r in tsv(der / "tree_edges.tsv"):
        E[r["tumour_id"]].append((r["parent"], r["child"]))
    snv = defaultdict(set)
    for r in tsv(der / "mutation_region_tree.tsv"):
        snv[(r["tumour_id"], r["cluster"])].add(r["mutation_id"])
    ccf = defaultdict(list)
    for r in tsv(der / "cluster_ccf_region.tsv"):
        v = fnum(r["ccf_pct"])
        if v is not None:
            ccf[(r["tumour_id"], r["cluster"])].append(v / 100)
    T, ED, CL = [], [], []
    for tid in sorted(E):
        trunk = meta[tid]["trunk"]
        edges = [(p, c) for p, c in E[tid] if p != c]  # single-clone tumours are a self-loop 1->1
        full = [("root", trunk)] + edges
        s = shape(full)
        nodes = sorted({trunk} | {x for e in edges for x in e}, key=int)
        ns = {v: len(snv[(tid, v)]) for v in nodes}
        tot = sum(ns.values())
        ps = fnum(met.get(tid, {}).get("perc_subclonal"))
        row = blank("TRACERx421", tid, cancer_type=hist.get(tid, "NA"), modality="multiregion", N_raw=s["N"],
                    N=s["N"], truncal_fraction=(1 - ps) if ps is not None else "",
                    truncal_def="1 - perc_subclonal (evolutionary_metrics.tsv)",
                    truncal_fraction_alt=ns[trunk] / tot if tot else "", tree_score_source="computed",
                    max_depth=s["max_depth"], n_leaves=s["n_leaves"], has_polytomy=s["has_polytomy"],
                    max_children=s["max_children"], n_founders=1, has_topology=1, n_snv_total=tot,
                    pass_filter=int(ps is not None), filter_rule="perc_subclonal available",
                    notes=f"n_alt_trees={meta[tid]['n_alt_trees']}")
        add_shape(row, s["tree_score"], s["N"])
        T.append(row)
        ED += [("TRACERx421", tid, p, c) for p, c in full]
        for v in nodes:
            cc = ccf.get((tid, v))
            CL.append(("TRACERx421", tid, v, statistics.fmean(cc) if cc else "", ns[v], "", int(v == trunk)))
    return T, ED, CL


# ---------------------------------------------------------------- TCGA (Raynaud 2018)
def tcga():
    T = []
    for r in tsv(B / "TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv"):
        k, ts, c, s = (fnum(r[x]) for x in ("number of clones", "Tree score", "number of clonal mutations",
                                             "number of subclonal mutations"))
        if k is None:
            continue
        n = round(k)
        ok = ts is not None and c is not None and s is not None and c + s >= 20 and abs(k - n) < 0.25
        row = blank("TCGA_Raynaud2018", r["sample_name"], cancer_type=r["tumor type"], modality="single_sample_bulk",
                    N_raw=k, N=n, truncal_fraction=c / (c + s) if c is not None and s is not None and c + s > 0 else "",
                    truncal_def="clonal/(clonal+subclonal) mutations, PhyloWGS top-50 weighted",
                    tree_score_source="published (weighted mean over top 50 PhyloWGS trees)", has_topology=0,
                    n_snv_total=(c + s) if c is not None and s is not None else "", pass_filter=int(ok),
                    filter_rule="|N_raw-round|<0.25 & clonal+subclonal>=20 & tree score present")
        add_shape(row, ts, n)
        T.append(row)
    return T


# ---------------------------------------------------------------- PCAWG consensus + CliPP
def pcawg():
    ann = B / "PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt"
    T, CL = [], []
    info = {}
    for r in tsv(ann):
        ns, c, s, nr = (fnum(r[x]) for x in ("num_subclones", "num_clonal_snvs", "num_subclonal_snvs", "nrpcc"))
        pref = r["is_preferred"] == "TRUE"
        ok = pref and nr is not None and nr >= 10
        info[r["tumour_aliquot_id"]] = (r["histology_abbreviation"], fnum(r["purity"]), ok)
        if ns is None:
            continue
        T.append(blank("PCAWG_consensus", r["tumour_aliquot_id"], cancer_type=r["histology_abbreviation"],
                       modality="single_sample_bulk", N_raw=ns + 1, N=int(ns) + 1,
                       truncal_fraction=c / (c + s) if c is not None and s is not None and c + s > 0 else "",
                       truncal_def="num_clonal_snvs/(clonal+subclonal), PCAWG-11 consensus (expected counts)",
                       has_topology=0, n_snv_total=(c + s) if c is not None and s is not None else "",
                       pass_filter=int(ok), filter_rule="is_preferred & nrpcc>=10",
                       notes=f"nrpcc={r['nrpcc']};is_preferred={r['is_preferred']}"))
    # CliPP: pick the lambda file whose cluster count and clonal SNV count match result/<CODE>.csv
    res = {}
    for f in sorted((B / "PCAWG/CliPP_mdacc/result").glob("*.csv")):
        for r in csv.DictReader(open(f)):
            res[r["samplename"]] = r
    for z in sorted((B / "PCAWG/CliPP_mdacc/raw").glob("*.zip")):
        zf = zipfile.ZipFile(z)
        files = defaultdict(list)
        for nm in zf.namelist():
            m = re.match(r"^[^/]+/([^/]+)/subclonal_structure_lam([0-9.]+)\.txt$", nm)
            if m and not nm.startswith("__MACOSX"):
                files[m.group(1)].append(nm)
        for sid, nms in sorted(files.items()):
            rr = res.get(sid)
            pick = None
            for nm in nms:
                rows = list(csv.DictReader(io.TextIOWrapper(zf.open(nm)), delimiter="\t"))
                if rr is None or len(nms) == 1 or (len(rows) == int(rr["num_Clusters"])
                                                  and any(x["num_SNV"] == rr["num_clonal_snv"] for x in rows)):
                    pick = (nm, rows)
                    break
            if pick is None:
                continue
            nm, rows = pick
            hist, pur, ok = info.get(sid, ("NA", None, False))
            cps = [fnum(x["cellular_prevalence"]) for x in rows]
            top = max(range(len(rows)), key=lambda i: cps[i])
            tot = sum(int(x["num_SNV"]) for x in rows)
            ncl = int(rr["num_clonal_snv"]) if rr else int(rows[top]["num_SNV"])
            T.append(blank("PCAWG_CliPP", sid, cancer_type=hist, modality="single_sample_bulk", N_raw=len(rows),
                           N=len(rows), truncal_fraction=ncl / tot if tot else "",
                           truncal_def="CliPP num_clonal_snv/num_total (result csv)",
                           truncal_fraction_alt=int(rows[top]["num_SNV"]) / tot if tot else "",
                           has_topology=0, n_snv_total=tot, pass_filter=int(ok),
                           filter_rule="is_preferred & nrpcc>=10 (joined from PCAWG annotation by aliquot id)",
                           notes=f"project={z.stem};file={nm.rsplit('/', 1)[1]};purity={pur}"))
            for i, x in enumerate(rows):
                c = cps[i] / pur if pur and cps[i] is not None else ""
                CL.append(("PCAWG_CliPP", sid, x["cluster_index"], c, int(x["num_SNV"]), "", int(i == top)))
    return T, CL


# ---------------------------------------------------------------- Morita 2020 (SCITE via TreeMHN)
def morita(work):
    nodes = defaultdict(dict)
    for r in tsv(work / "morita_trees.tsv"):
        nodes[r["label"]][r["Node_ID"]] = (r["gene"], r["Parent_ID"])
    tab = sc.read_xlsx(B / "Morita2020_AML_scDNA/raw/Morita2020_SupplementaryData1.xlsx")
    hdr = [h.split("\n")[0].strip() for h in tab[0]]
    iS, iG, iM, iB = hdr.index("sample ID"), hdr.index("gene"), hdr.index("mutated %"), hdr.index("bulk VAF")
    mut, bulk = defaultdict(dict), defaultdict(dict)
    for row in tab[1:]:
        if len(row) <= iM or not row[iS]:
            continue
        s, g = row[iS].strip(), row[iG].strip()
        v = fnum(row[iM])
        if v is not None:
            mut[s][g] = max(v, mut[s].get(g, -1))
        b = fnum(row[iB]) if len(row) > iB else None
        if b is not None:
            bulk[s][g] = max(b, bulk[s].get(g, -1))
    T, ED, CL = [], [], []
    for lab in sorted(nodes):
        nd = nodes[lab]
        sid = lab.split("_", 1)[1]
        key = re.search(r"AML-\d+-\d+", sid).group(0)  # "_c" labels (e.g. AML-05_c_AML-05-001_c) -> AML-05-001
        root = [i for i, (g, p) in nd.items() if g == "root"][0]
        cnt = defaultdict(int)
        for i, (g, p) in nd.items():
            cnt[g] += 1
        nm = {i: (g if cnt[g] == 1 else f"{g}#{i}") for i, (g, p) in nd.items()}
        gene_of = {nm[i]: g for i, (g, p) in nd.items()}
        edges = [("root" if p == root else nm[p], nm[i]) for i, (g, p) in nd.items() if i != root]
        s = shape(edges)
        genes = [nm[i] for i in nd if i != root]
        founders = [c for p, c in edges if p == "root"]
        bv = {g: bulk[key][gene_of[g]] for g in genes if gene_of[g] in bulk.get(key, {})}
        bt = ""
        if genes and all(g in bv for g in genes) and max(bv[g] for g in genes) > 0:
            mx = max(bv[g] for g in genes)
            bt = sum(bv[g] >= 0.5 * mx for g in genes) / len(genes)
        mv = {g: mut[key][gene_of[g]] for g in genes if gene_of[g] in mut.get(key, {})}
        denom = sum(mv.get(f, 0) for f in founders)
        kids = defaultdict(list)
        for p, c in edges:
            kids[p].append(c)
        ok = len(founders) == 1 and s["N"] >= 3 and bt != ""
        row = blank("Morita2020_AML", sid, cancer_type="AML", modality="single_cell", N_raw=s["N"], N=s["N"],
                    truncal_fraction=bt,
                    truncal_def="bulk VAF >= 0.5*max VAF among tree genes (all tree genes need bulk VAF)",
                    truncal_fraction_alt=1 / s["N"] if len(founders) == 1 else "",
                    tree_score_source="computed" if s["tree_score"] is not None else "",
                    max_depth=s["max_depth"], n_leaves=s["n_leaves"], has_polytomy=s["has_polytomy"],
                    max_children=s["max_children"], n_founders=s["n_founders"], has_topology=1,
                    n_snv_total=len(genes), pass_filter=int(ok),
                    filter_rule="single founder & N>=3 & bulk VAF for every tree gene (2026-11-30 rule)",
                    notes="clone = gene-level SCITE mutation node; n_snv_total = driver genes in tree")
        add_shape(row, s["tree_score"], s["N"])
        T.append(row)
        ED += [("Morita2020_AML", sid, p, c) for p, c in edges]
        for g in genes:
            cc = min(mv[g] / denom, 1.0) if g in mv and denom > 0 else ""
            own = ""
            if cc != "" and all(k in mv for k in kids[g]):
                own = max(cc - sum(min(mv[k] / denom, 1.0) for k in kids[g]), 0.0)
            CL.append(("Morita2020_AML", sid, g, cc, 1, own, int(len(founders) == 1 and g == founders[0])))
    return T, ED, CL


# ---------------------------------------------------------------- Miles 2020 (Tapestri clone tables)
def miles(work):
    ph = {}
    for r in csv.DictReader(open(B / "Miles2020_scDNA_myeloid/raw/pheno_updated.csv")):
        ph[r["Sample ID for dbGAP"]] = (r["Subject ID for dbGAP"], r["Dx"])
    by = defaultdict(list)
    meta = {}
    for r in tsv(work / "miles_clones.tsv"):
        by[r["sample"]].append(([int(g) for g in r["clone"].split("_")], int(r["count"])))
        meta[r["sample"]] = r["mutations"].split(";")
    T, ED, CL = [], [], []
    for sid in sorted(by):
        muts = meta[sid]
        pres = defaultdict(int)
        k_author = 0
        for gt, cnt in by[sid]:
            if any(gt):
                k_author += 1
                pres[frozenset(muts[j] for j, g in enumerate(gt) if g > 0)] += cnt
        if not pres:
            continue
        sets = list(pres)
        ntum = sum(pres.values())
        # perfect-phylogeny check on mutation columns: clone sets containing each mutation must be nested or disjoint
        col = {m: frozenset(i for i, s in enumerate(sets) if m in s) for m in set().union(*sets)}
        cs = list(col.values())
        lam = all(a <= b or b <= a or not (a & b) for a in cs for b in cs)
        name = {s: "+".join(sorted(s)) for s in sets}
        subj, dx = ph.get(sid, ("NA", "NA"))
        row = blank("Miles2020_myeloid", sid, cancer_type=dx, modality="single_cell", N_raw=len(sets),
                    N=len(sets), has_topology=int(lam), n_snv_total=len(muts), n_cells=ntum,
                    truncal_fraction=sum(all(m in s for s in sets) for m in muts) / len(muts),
                    truncal_def="panel mutations present in every mutant clone / panel mutations (2026-11-28 rule)",
                    pass_filter=int(lam), filter_rule="clone presence patterns form a perfect phylogeny",
                    notes=f"subject={subj};K_author(zygosity-aware)={k_author};N=presence patterns")
        cells = {s: pres[s] for s in sets}
        trunk = None
        own = {x: len(x) for x in sets}
        if lam:
            common = frozenset.intersection(*sets)
            minimal = [s for s in sets if not any(o < s for o in sets)]
            edges = []
            if common and common not in pres and len(minimal) > 1:
                # all mutant clones share mutations but the shared genotype was not observed: add inferred trunk
                cells[common] = 0
                name[common] = "+".join(sorted(common)) + "(inferred)"
                sets.append(common)
                row["notes"] += ";trunk_inferred(0 cells)"
                row["N"] = len(sets)
            for s in sets:
                sub = [o for o in sets if o < s]
                par = max(sub, key=len) if sub else None
                own[s] = len(s) - (len(par) if par else 0)
                edges.append(("root" if par is None else name[par], name[s]))
            sh = shape(edges)
            row.update(max_depth=sh["max_depth"], n_leaves=sh["n_leaves"], has_polytomy=sh["has_polytomy"],
                       max_children=sh["max_children"], n_founders=sh["n_founders"],
                       tree_score_source="computed" if sh["tree_score"] is not None else "")
            add_shape(row, sh["tree_score"], sh["N"])
            if sh["n_founders"] == 1:
                trunk = [c for p, c in edges if p == "root"][0]
            ED += [("Miles2020_myeloid", sid, p, c) for p, c in edges]
        for s in sets:
            clade = sum(cells[o] for o in sets if s <= o) if lam else ""
            CL.append(("Miles2020_myeloid", sid, name[s], clade / ntum if lam else "", own[s],
                       cells[s] / ntum, int(name[s] == trunk)))
        T.append(row)
    return T, ED, CL


# ---------------------------------------------------------------- Williams 2022 MPN, Kamizela 2025 CML (descriptive)
def colonies():
    lr = REPO / "lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml"
    T = []
    lines = [l for l in open(lr / "mpn_trunk.tsv") if not l.startswith("ape:")]  # stray R message line
    for r in csv.DictReader(lines, delimiter="\t"):
        T.append(blank("Williams2022_MPN", r["patient"], cancer_type="MPN", modality="single_cell",
                       truncal_fraction=r["time_trunk_frac"],
                       truncal_def="MRCA age / sampling age of driver clade (time-based, not SNV count)",
                       has_topology=0, n_cells=r["n_col"], n_snv_total="", pass_filter=0,
                       filter_rule="descriptive only (colony phylogeny, no clone tree)",
                       notes=f"mut_monophyletic={r['mut_monophyletic']};n_genotypes_in_clade={r['n_genotypes_in_clade']};"
                             f"frac_coal_within5y={r['frac_coal_within5y']}"))
    for r in tsv(lr / "cml_trunk.tsv"):
        T.append(blank("Kamizela2025_CML", r["donor"], cancer_type="CML", modality="single_cell",
                       truncal_fraction=r["trunk_frac"],
                       truncal_def="trunk end mutation count / mean BCR-ABL colony burden",
                       has_topology=0, n_cells=r["n_in_clade"], pass_filter=0,
                       filter_rule="descriptive only (colony phylogeny, no clone tree)",
                       notes=f"latency_y={r['latency_y']};S_ltt_median={r['S_ltt_median']}"))
    return T


def fmt(x):
    if isinstance(x, float):
        return f"{x:.6g}"
    return x


def write(path, cols, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r[c]) for c in cols] if isinstance(r, dict) else [fmt(x) for x in r])


def main():
    out = Path(sys.argv[1])
    work = out / "work"
    T, ED, CL = [], [], []
    t, e, c = tracerx(); T += t; ED += e; CL += c
    T += tcga()
    t, c = pcawg(); T += t; CL += c
    t, e, c = morita(work); T += t; ED += e; CL += c
    t, e, c = miles(work); T += t; ED += e; CL += c
    T += colonies()
    write(out / "tumors.tsv", T_COLS, T)
    write(out / "edges.tsv", E_COLS, ED)
    write(out / "clones.tsv", C_COLS, CL)


if __name__ == "__main__":
    main()
