"""Classify one-to-one failures per tree: merged true clones (CCF gap, min SNVs), extra clusters (split) and impure clusters.
usage: failtype.py '<cell glob>' FEAT"""
import csv, glob, sys, collections
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
out = collections.Counter(); gaps = []
for W in sorted(glob.glob(sys.argv[1])):
    for f in sorted(glob.glob(f'{W}/{sys.argv[2]}/clusters/clusters_s*[0-9].tsv')):
        s = f.split('_s')[-1][:-4]; I = f'{W}/in/in{s}'
        tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
        ccf = {r['clone']: float(r['true_ccf']) for r in tsv(f'{I}/truth_tree.tsv')}
        cl = {r['mutation_id']: r['cluster_id'] for r in tsv(f)}
        bt = collections.defaultdict(collections.Counter); bc = collections.defaultdict(collections.Counter)
        for m, c in cl.items():
            if m in tc: bt[tc[m]][c] += 1; bc[c][tc[m]] += 1
        tmaj = {t: x.most_common(1)[0][0] for t, x in bt.items()}
        inv = collections.defaultdict(list)
        for t, c in tmaj.items(): inv[c].append(t)
        merged = [v for v in inv.values() if len(v) > 1]
        nsnv = {t: sum(x.values()) for t, x in bt.items()}
        kind = 'ok'
        if merged:
            kind = 'merge'
            for v in merged:
                cc = sorted(ccf[t] for t in v); gaps.append((min(b - a for a, b in zip(cc, cc[1:])), min(nsnv[t] for t in v)))
        elif len(bc) > len(bt): kind = 'split'
        elif len(set(x.most_common(1)[0][0] for x in bc.values())) < len(bc): kind = 'impure'
        out[kind] += 1
print(dict(out))
if gaps:
    import statistics
    g = [x for x, _ in gaps]; n = [y for _, y in gaps]
    print('merged pairs', len(gaps), 'CCF gap median %.3f' % statistics.median(g), 'gap>=0.15:', sum(x >= 0.15 for x in g), 'min SNV median', statistics.median(n), 'minSNV<30:', sum(y < 30 for y in n))
