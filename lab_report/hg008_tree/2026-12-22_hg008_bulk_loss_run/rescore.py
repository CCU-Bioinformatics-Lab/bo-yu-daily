"""usage: python3 rescore.py > rescore.txt   After the label error (check_labels.py): the same rule with 'A' SNVs counted only where 3E4 lost nothing (on chr7 the loss itself is A's), trunk = all8 only"""
import collections, csv, glob, os
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): import check_labels as c
D, t = c.D, c.t
for s in ('PacBio', 'PacBio40', 'ONT'):
    for lst in ('call', 'known'):
        for a in 'ol':
            for d in range(3):
                O = f'{D}/{s}/d{d}/{lst}/{a}'; lab = {x['mutation_id']: x for x in t(f'{D}/{s}/d{d}/{lst}/in/label.tsv')}; m = {x['mutation_id']: x['clone_id'] for x in t(O + '/map.tsv')}
                A = [i for i, x in lab.items() if x['kind'] == 'A7' and not c.lost(x['chrom'], x['pos'])]; T = [i for i, x in lab.items() if x['kind'] == 'all8']; tr = [r for r in t(O + '/run.joint_tree.tsv') if r['parent_id'] != 'root']; b = max(tr, key=lambda r: float(r['ccf'])); i, f = b['cluster_id'], float(b['ccf']); na, nt = sum(m.get(k) == i for k in A), sum(m.get(k) == i for k in T)
                print(s, lst, a, f'd{d}', 'SEPARATED' if .92 <= f <= .98 and na >= .5 * len(A) and nt <= .1 * len(T) else 'not separated', f'| highest non-trunk cluster: CCF {f:.3f}, {b["n_snvs"]} SNVs, holds {na}/{len(A)} A and {nt}/{len(T)} trunk')
