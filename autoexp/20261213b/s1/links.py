"""S1 step 3: oracle count of informative linking reads between true clone pairs.
Per tree, per clone pair (a, b) (non-normal clones; a ancestor of b = 'nested', else 'sibling'):
  - SNV-SNV: rows of x_pairs.tsv with one SNV born on a, the other on b (truth/snv_edges.tsv CHILD).
  - SV-SNV : rows of x_sv_pairs.tsv with the SV born on a and the SNV on b, or vice versa.
Informative row: sibling -> N10 > 0 and N01 > 0 (both 'one without the other' reads, no 11 expected);
                 nested  -> N11 > 0 (co-occurring read: rules out 'disjoint').
Also checks the pair model: sibling rows must have N11 = 0; nested rows must have 0 reads 'descendant alt without ancestor alt'.
Output TSV, one row per (config, seed, pair)."""
import csv, sys, os, glob, collections
D = "/bip8_disk/boyu114/autoexp_20261213b_data/s1/sim"
def tsv(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))
out = csv.writer(sys.stdout, delimiter="\t")
out.writerow(["config", "seed", "a", "b", "rel", "ccf_a", "ccf_b", "n_snv_a", "n_snv_b", "n_sv_a", "n_sv_b",
              "snv_rows", "snv_inf", "sv_rows", "sv_inf", "viol_snv", "viol_sv"])
for cdir in sorted(glob.glob(D + "/*_*")):
    cfg = os.path.basename(cdir)
    for sdir in sorted(glob.glob(cdir + "/s*")):
        seed = int(sdir.rsplit("/s", 1)[1])
        edges = [(int(r["Parent"]), int(r["Child"])) for r in tsv(sdir + "/x_treeedges.tsv")]
        props = {int(r["Clone"]): float(r["Proportion"]) for r in tsv(sdir + "/x_cloneprops.tsv") if r["Is_Normal"] == "No"}
        kids = collections.defaultdict(list)
        for p, c in edges: kids[p].append(c)
        def sub(n):
            s = {n}
            for c in kids[n]: s |= sub(c)
            return s
        clones = sorted(props)
        subt = {c: sub(c) for c in clones}
        ccf = {c: sum(props[x] for x in subt[c]) for c in clones}
        snv_cl = {int(r["VAR_POS"]): int(r["CHILD"]) for r in tsv(sdir + "/truth/snv_edges.tsv")}
        sv_cl = {int(r["SV_ID"]): int(r["CHILD"]) for r in tsv(sdir + "/truth/sv.tsv")} if os.path.exists(sdir + "/truth/sv.tsv") else {}
        nsnv = collections.Counter(snv_cl.values()); nsv = collections.Counter(sv_cl.values())
        stat = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
        def rel(a, b):
            if b in subt[a]: return "nested", a, b
            if a in subt[b]: return "nested", b, a
            return "sibling", min(a, b), max(a, b)
        def add(ca, cb, r, k, first_is):  # first_is: clone of the marker whose alt is N1x
            if ca == cb: return
            kind, x, y = rel(ca, cb)
            n11, n10, n01 = int(r["N11"]), int(r["N10"]), int(r["N01"])
            st = stat[(x, y)]
            st[k] += 1
            if kind == "sibling":
                inf = n10 > 0 and n01 > 0
                bad = n11 > 0
            else:
                inf = n11 > 0
                # descendant alt without ancestor alt is impossible (error-free)
                bad = (n01 > 0) if ca == x else (n10 > 0)
            st[k + 1] += inf
            st[4 + k // 2] += bad
        for r in tsv(sdir + "/x_pairs.tsv"):
            add(snv_cl[int(r["VAR_POS_I"])], snv_cl[int(r["VAR_POS_J"])], r, 0, None)
        if os.path.exists(sdir + "/x_sv_pairs.tsv"):
            for r in tsv(sdir + "/x_sv_pairs.tsv"):
                add(sv_cl[int(r["SV_ID"])], snv_cl[int(r["VAR_POS"])], r, 2, None)
        for i, a in enumerate(clones):
            for b in clones[i + 1:]:
                kind, x, y = rel(a, b)
                st = stat[(x, y)]
                out.writerow([cfg, seed, x, y, kind, round(ccf[x], 3), round(ccf[y], 3), nsnv[x], nsnv[y], nsv[x], nsv[y]] + st)
