"""M4 prep: per config, fraction of subclone SNVs (non-trunk) that have >=1 same-HP read pair with another subclone SNV (any reads),
and with >=1 informative read (n11+n10+n01 >= 1, i.e. some read carrying an alt). Small clone = subclone with fewest SNVs.
usage: python3 m4/paircov.py cfg ..."""
import sys, csv, collections
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261212b')
from score_arm import L, B
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
N = '/bip8_disk/boyu114/autoexp_20261212b_data/g1'
for cfg in sys.argv[1:]:
    tot = collections.Counter()
    for s in L + B:
        I = f'{N}/{cfg}/s{s}/in'; tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
        par = {r['clone']: r['parent'] for r in tsv(f'{I}/truth_tree.tsv')}
        trunk = [c for c in par if par[c] == 'root'][0]
        n = collections.Counter(tc.values()); subs = [c for c in n if c != trunk]; small = min(subs, key=lambda c: n[c])
        has = set(); inf = set()
        for r in tsv(f'{I}/pairs.tsv'):
            a, b = r['mutation_i'], r['mutation_j']
            if tc[a] == trunk or tc[b] == trunk: continue
            has |= {a, b}
            if int(r['n11']) + int(r['n10']) + int(r['n01']) >= 1: inf |= {a, b}
        sub_snvs = [m for m, c in tc.items() if c != trunk]; sm = [m for m, c in tc.items() if c == small]
        tot['sub'] += len(sub_snvs); tot['sub_has'] += sum(m in has for m in sub_snvs); tot['sub_inf'] += sum(m in inf for m in sub_snvs)
        tot['small'] += len(sm); tot['small_has'] += sum(m in has for m in sm); tot['small_inf'] += sum(m in inf for m in sm)
    print(cfg, f"subclone SNVs with subclone partner {tot['sub_has']/tot['sub']:.2f} informative {tot['sub_inf']/tot['sub']:.2f} | smallest clone {tot['small_has']/tot['small']:.2f} / {tot['small_inf']/tot['small']:.2f}")
