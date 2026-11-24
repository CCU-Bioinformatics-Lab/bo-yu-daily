"""c08 (3 clones, 60x, purity 0.9, 1,000 SNVs; 10 trees x 2 seeds, A1): why reconstruction fails (README §2).

No simulation or haploclone rerun. Reads the existing traces and scores given trees with
haploclone/rust/examples/score_tree (same target as the sampler, no pair term).
Usage: python3 analyze_c08.py   -> per_run.tsv, per_tree.tsv, path_tree7.tsv, summary.txt (needs numpy)
"""
import collections as co, csv, math, subprocess, sys, tempfile
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
W = Path("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c08_clone3/work")
SCORE = "/bip8_disk/boyu114/haploclone/target/release/examples/score_tree"
TMP = Path(tempfile.mkdtemp())
(TMP / "pairs.tsv").write_text("mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n")          # no pairs: counts only
(TMP / "segments.tsv").write_text("segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\ns1\tS1\t1\t1\t1\t1\t0\n")


def read(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def hp_input(s):   # score_tree wants a segment_id column; the c08 inputs have none (and CRLF line ends)
    out = TMP / f"in{s}.tsv"
    if not out.exists():
        lines = (W / f"in{s}" / "data_hp.tsv").read_text().replace("\r", "").splitlines()
        out.write_text("\n".join(l + ("\tsegment_id" if i == 0 else "\ts1") for i, l in enumerate(lines)) + "\n")
    return out


def parse_newick(text):   # same as ../2026-11-16_haploclone_truth_score/score_truth.py
    text = text.strip().rstrip(";")
    parent, i, kids = {}, 0, [[]]
    while i < len(text):
        ch = text[i]
        if ch == "(":
            kids.append([]); i += 1
        elif ch in ",)":
            i += 1
            if ch == ")":
                j = i
                while j < len(text) and text[j] not in ",()":
                    j += 1
                name = text[i:j]; i = j
                for k in kids.pop():
                    parent[k] = name
                kids[-1].append(name)
        else:
            j = i
            while j < len(text) and text[j] not in ",()":
                j += 1
            kids[-1].append(text[i:j]); i = j
    return parent


def score(s, assign, parent, alpha):
    fa, ft = TMP / "a.tsv", TMP / "t.tsv"
    fa.write_text("mutation_id\tnode\n" + "".join(f"{m}\t{c}\n" for m, c in assign.items()))
    ft.write_text("node\tparent\n" + "".join(f"{c}\t{p}\n" for c, p in parent.items()))
    out = subprocess.run([SCORE, hp_input(s), TMP / "segments.tsv", TMP / "pairs.tsv", fa, ft, repr(alpha), "pool"],
                         check=True, capture_output=True, text=True).stdout.splitlines()
    return dict(zip(out[0].split("\t"), map(float, out[1].split("\t"))))


def lse(a):
    m = a.max(axis=1, keepdims=True)
    return (m + np.log(np.exp(a - m).sum(axis=1, keepdims=True)))[:, 0]


def em(L, K, rng):   # finite mixture on the CCF grid, soft assignment; best of 30 starts
    N, G = L.shape
    best = None
    for _ in range(30):
        phi, pi = rng.choice(G, K, replace=False), np.full(K, 1 / K)
        for it in range(300):
            lp = L[:, phi] + np.log(pi)
            r = np.exp(lp - lse(lp)[:, None])
            pi = np.maximum(r.sum(0) / N, 1e-9)
            new = (r.T @ L).argmax(1)
            if (new == phi).all() and it > 5:
                break
            phi = new
        tot = lse(L[:, phi] + np.log(pi)).sum()
        if best is None or tot > best[0]:
            best = (tot, phi.copy(), pi.copy())
    return best


def load(s, h):
    run = W / f"run_s{s}_a1_h{h}"
    mrows = read(f"{run}_map.tsv")
    mp = {r["mutation_id"]: r["clone_id"] for r in mrows}
    mccf = {r["clone_id"]: float(r["ccf"]) for r in mrows}
    mpar = {c: p for c, p in parse_newick(open(f"{run}_map.nwk").read()).items() if c in set(mp.values())}
    its = read(run / "iterations.tsv")
    best = max(its, key=lambda r: float(r["log_p"]))
    return run, mp, mccf, mpar, its, float(best["alpha"]), float(best["log_p"])


rng = np.random.default_rng(0)
runs, trees, check = [], [], 0.0
for s in range(1, 11):
    inp = W / f"in{s}"
    truth = {r["mutation_id"]: r["clone"] for r in read(inp / "truth.tsv")}
    tt = read(inp / "truth_tree.tsv")
    tpar = {r["clone"]: r["parent"] for r in tt}
    ntrue = co.Counter(truth.values())
    tdesc = " ".join(f"{float(r['true_ccf']):.2f}({ntrue[r['clone']]})" for r in tt)
    for h in (1, 2):
        run, mp, mccf, mpar, its, alpha, mapv = load(s, h)
        nrec = co.Counter(mp.values())
        pair = co.Counter((truth[m], mp[m]) for m in truth)
        found = 0
        for c in ntrue:
            b = max((x for x in pair if x[0] == c), key=lambda x: pair[x])
            found += pair[b] / ntrue[c] >= .8 and pair[b] / nrec[b[1]] >= .8
        t, m = score(s, truth, tpar, alpha), score(s, mp, mpar, alpha)
        check = max(check, abs(m["log_p_one"] - mapv))
        chmax = co.defaultdict(lambda: -1e99)
        nd = co.Counter()
        for r in its:
            chmax[r["chain"]] = max(chmax[r["chain"]], float(r["log_p"]))
            nd[r["num_nodes"]] += 1
        runs.append(dict(tree=s, seed=h, truth=tdesc, map=" ".join(f"{mccf[c]:.2f}({nrec[c]})" for c in sorted(nrec, key=lambda c: -mccf[c])),
                         found=found, d_total=t["log_p_one"] - m["log_p_one"], d_prior=t["prior"] - m["prior"], d_data=t["data"] - m["data"],
                         chain_gap=max(chmax.values()) - min(chmax.values()),
                         nodes_share=" ".join(f"{n}:{v / len(its):.2f}" for n, v in sorted(nd.items()))))
    # soft mixture on seed 1's per-SNV grid likelihoods (the likelihoods do not depend on the seed)
    run, mp, mccf, mpar, its, alpha, mapv = load(s, 1)
    dp = read(run / "datapoints.tsv")
    names = [r["mutation"] for r in dp]
    L = np.array([[float(r[f"g{g}"]) for g in range(101)] for r in dp])
    res = {K: em(L, K, rng) for K in (1, 2, 3, 4)}
    bic = {K: -2 * res[K][0] + (2 * K - 1) * math.log(len(names)) for K in res}
    _, phi, pi = res[3]
    order = np.argsort(-phi)
    phi, pi = phi[order], pi[order]
    hard = (L[:, phi] + np.log(pi)).argmax(1)
    assign = {n: f"c{k}" for n, k in zip(names, hard)}
    em3 = {}
    if len(set(hard)) == 3:
        for lab, par in (("chain", {"c0": "root", "c1": "c0", "c2": "c1"}), ("branch", {"c0": "root", "c1": "c0", "c2": "c0"})):
            em3[lab] = score(s, assign, par, alpha)["log_p_one"] - mapv
    cnt = co.Counter(hard)
    trees.append(dict(tree=s, truth=tdesc, dL2=res[2][0] - res[1][0], dL3=res[3][0] - res[2][0], dL4=res[4][0] - res[3][0], bic_k=min(bic, key=bic.get),
                      em3=" ".join(f"{p / 100:.2f}({cnt[k]})" for k, p in enumerate(phi)),
                      em3_chain=em3.get("chain", float("nan")), em3_branch=em3.get("branch", float("nan"))))
    if s == 7:   # path from the MAP (2 nodes) to the 3-node tree: move the k lowest-VAF SNVs of the merged node into a new child
        merged = min(mccf, key=mccf.get)
        vaf = {}
        for r in read(hp_input(s)):
            a, n = (int(r["alt_hp1"]), int(r["ref_hp1"]) + int(r["alt_hp1"])) if r["snv_hp"] == "HP1" else (int(r["alt_hp2"]), int(r["ref_hp2"]) + int(r["alt_hp2"]))
            vaf[r["mutation_id"]] = a / max(n, 1)
        members = sorted((m for m in mp if mp[m] == merged), key=lambda m: vaf[m])
        with open(HERE / "path_tree7.tsv", "w") as fh:
            fh.write("n_moved\tscore_minus_map\tprior\tdata\n")
            base = score(s, mp, mpar, alpha)
            for k in (0, 1, 2, 5, 10, 20, 40, 80, 120, 160, 200, 240, 256, 280, 320, 400, 499):
                a2 = dict(mp)
                for m in members[:k]:
                    a2[m] = "new"
                p2 = dict(mpar)
                if k:
                    p2["new"] = merged
                e = score(s, a2, p2, alpha)
                fh.write(f"{k}\t{e['log_p_one'] - mapv:.2f}\t{e['prior'] - base['prior']:.2f}\t{e['data'] - base['data']:.2f}\n")

for name, rows in (("per_run.tsv", runs), ("per_tree.tsv", trees)):
    with open(HERE / name, "w") as fh:
        fh.write("\t".join(rows[0]) + "\n")
        for r in rows:
            fh.write("\t".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in r.values()) + "\n")
with open(HERE / "summary.txt", "w") as fh:
    fh.write(f"check: max |rescored MAP - trace MAP| = {check:.1e}\n")
    fh.write(f"truth scores above MAP: {sum(r['d_total'] > 0 for r in runs)}/{len(runs)} runs\n")
    fh.write(f"BIC picks 3 clusters: {sum(t['bic_k'] == 3 for t in trees)}/10 trees\n")
    fh.write(f"a 3-cluster tree scores above MAP by > 5: trees {[t['tree'] for t in trees if max(t['em3_chain'], t['em3_branch']) > 5]}\n")
print(open(HERE / "summary.txt").read())
