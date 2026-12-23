"""usage: python3 comps.py <set>   largest group of SNVs linked by read pairs (the time of a run grows as labels^size)"""
import collections, csv, glob, sys
t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def biggest(I):
    D = {x['mutation_id']: x for x in t(I + '/data_hp.tsv')}; g = collections.defaultdict(set); best = 0; seen = set()
    for p in t(I + '/pairs.tsv'):
        i, j = p['mutation_i'], p['mutation_j']; h = 'cnm_hp' + p['hap'][-1]
        if D[i]['snv_hp'] == D[j]['snv_hp'] == p['hap'] and sum(int(p[k]) for k in ('n11', 'n10', 'n01', 'n00')) and all(abs(float(D[x].get(h, 1)) - 1) <= .05 for x in (i, j)): g[i].add(j); g[j].add(i)
    for k in g:
        if k in seen: continue
        s, c = [k], set()
        while s:
            x = s.pop()
            if x not in c: c.add(x); s += g[x]
        seen |= c; best = max(best, len(c))
    return best
if __name__ == '__main__':
    r = collections.defaultdict(list)
    for I in glob.glob(f'/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222/{sys.argv[1]}/hg8r/*/s*/r*/in'): r[I.split('/')[-4]].append((biggest(I), I.split('/')[-3]))
    for k, v in sorted(r.items()): print(k, sorted(v, reverse=True)[:12])
