"""Score one haploclone map against diplosim truth when artefact SNVs (truth clone "0") may be present.
Outlier-labelled SNVs (clone_id < 0 or missing from map) are left out. Inferred clones whose majority truth label is "0" are
spurious. k: #inferred clones == #true clones (artefact-majority clones count as inferred); o2o: no spurious clone and each inferred
clone's majority true clone distinct and vice versa over true SNVs; exact: o2o and every true clone's parent maps right.
Also: n_art_in (artefacts placed in clones), n_true_out (true SNVs called outlier)."""
import csv, collections, sys
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def score(I, mapf, nwk):
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{I}/truth.tsv')}
    tp = {r['clone']: r['parent'] for r in tsv(f'{I}/truth_tree.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(mapf) if int(r['clone_id']) >= 0}
    ip = newick_parents(open(nwk).read())
    bi = collections.defaultdict(collections.Counter); bt = collections.defaultdict(collections.Counter)
    for m, c in ic.items():
        bi[c][tc[m]] += 1
        if tc[m] != '0': bt[tc[m]][c] += 1
    im = {c: x.most_common(1)[0][0] for c, x in bi.items()}
    spur = [c for c, t in im.items() if t == '0']
    real_true = [t for t in tp]
    kt, ki = len(real_true), len(bi)
    real_i = {c: t for c, t in im.items() if t != '0'}
    tm = {t: bt[t].most_common(1)[0][0] for t in bt}
    o2o = not spur and ki == kt and len(set(real_i.values())) == ki and len(bt) == kt and len(set(tm.values())) == kt and all(tm[t] in real_i for t in tm)
    exact = False
    if o2o:
        inv = {t: c for c, t in real_i.items()}; mapped = set(inv.values())
        def ok(t):
            par = ip.get(inv[t])
            if tp[t] == 'root': return par is None or par not in mapped
            return par == inv.get(tp[t])
        exact = all(ok(t) for t in bt)
    n_art = sum(1 for t in tc.values() if t == '0')
    return dict(k=int(ki == kt), o2o=int(o2o), exact=int(exact), ki=ki, kt=kt, spur=len(spur),
                n_art=n_art, n_art_in=sum(1 for m in ic if tc[m] == '0'), n_true_out=sum(1 for m, t in tc.items() if t != '0' and m not in ic))
if __name__ == '__main__':
    print(score(*sys.argv[1:4]))
