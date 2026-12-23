"""usage: python3 score.py > result.txt   per run: clusters (CCF, SNVs, trunk / A SNVs in it), and whether trunk and A are separated (README)"""
import collections, csv, glob, os
D = '/bip8_disk/boyu114/autoexp_runs/data/hg008_loss_run_20261222'; t = lambda p: list(csv.DictReader(open(p), delimiter='\t')); tot = collections.defaultdict(list)
for s in ('PacBio', 'PacBio40', 'ONT'):
    for lst in ('call', 'known'):
        for a in 'ol':
            for d in range(3):
                O = f'{D}/{s}/d{d}/{lst}/{a}'
                if not os.path.exists(O + '/tree.nwk'): print(s, lst, a, f'd{d}', 'no result'); continue
                lab = {x['mutation_id']: x for x in t(f'{D}/{s}/d{d}/{lst}/in/label.tsv')}; m = {x['mutation_id']: x['clone_id'] for x in t(O + '/map.tsv')}; tr = t(O + '/run.joint_tree.tsv'); n = collections.Counter((m.get(i, 'fake'), x['kind']) for i, x in lab.items()); g = collections.Counter(x['kind'] for x in lab.values()); ok = False; o = []
                for c in sorted(tr, key=lambda c: -float(c['ccf'])):
                    i, f = c['cluster_id'], float(c['ccf']); nt, na = n[i, 'all8'], n[i, 'A7']; hit = c['parent_id'] != 'root' and .92 <= f <= .98 and na >= .5 * g['A7'] and nt <= .1 * g['all8']; ok |= hit
                    o.append(f"{'*' if hit else ''}{i}<{c['parent_id']} CCF {f:.3f} n {c['n_snvs']} (trunk {nt}, A {na}, chr7 lost-HP {n[i, '3E4_only']})")
                tot[s, lst, a].append(ok); print(s, lst, a, f'd{d}', 'SEPARATED' if ok else 'not separated', f"| A SNVs {g['A7']}, trunk {g['all8']}, called fake {sum(v for (c, _), v in n.items() if c == 'fake')} |", '; '.join(o))
print('\nseparated / draws'); [print(' ', *k, f'{sum(v)}/{len(v)}') for k, v in tot.items()]
