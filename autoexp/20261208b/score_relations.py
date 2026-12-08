"""Attempt 41: relation accuracy of cluster pairs (MAP tree vs truth), all trees.
Usage: python3 score_relations.py IN_DIR CLUSTER_DIR RUN_DIR FROM TO -> per-tree (correct, total)."""
import csv, sys, os, collections
sys.path.insert(0, 'tools')
from eval_diplosim_haploclone import newick_parents

def anc_map(parent):
    def ancestors(n):
        out = []
        while n in parent: n = parent[n]; out.append(n)
        return out
    return {n: set(ancestors(n)) for n in parent}

def relation(a, b, anc):
    if a in anc.get(b, ()): return 'anc'
    if b in anc.get(a, ()): return 'desc'
    return 'sib'

def tree_score(IN, CD, RD, s):
    nwk = f'{RD}/r_s{s}_map.nwk'
    if not os.path.exists(nwk): return None
    cl = {r['mutation_id']: r['cluster_id'] for r in csv.DictReader(open(f'{CD}/clusters_s{s}.tsv'), delimiter='\t')}
    tc = {r['mutation_id']: r['clone'] for r in csv.DictReader(open(f'{IN}/in{s}/truth.tsv'), delimiter='\t')}
    tpar = {r['clone']: r['parent'] for r in csv.DictReader(open(f'{IN}/in{s}/truth_tree.tsv'), delimiter='\t')}
    tanc = anc_map({c: p for c, p in tpar.items()})
    maj = {}
    for c in set(cl.values()):
        cnt = collections.Counter(tc[m] for m in cl if cl[m] == c); maj[c] = cnt.most_common(1)[0][0]
    # MAP: cluster -> node (map.tsv has cluster_id? use clone_id per mutation)
    node = {}
    for r in csv.DictReader(open(f'{RD}/r_s{s}_map.tsv'), delimiter='\t'):
        node.setdefault(cl.get(r['mutation_id']), r['clone_id'])
    ipar = newick_parents(open(nwk).read())
    ianc = anc_map(ipar)
    cs = sorted(maj); ok = tot = 0
    for i in range(len(cs)):
        for j in range(i + 1, len(cs)):
            a, b = cs[i], cs[j]
            if maj[a] == maj[b]: continue
            tot += 1
            ni, nj = node.get(a), node.get(b)
            ir = 'same' if ni == nj else relation(ni, nj, ianc)
            ok += ir == relation(maj[a], maj[b], tanc)
    return ok, tot

if __name__ == '__main__':
    IN, CD, RD, a, b = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    for s in range(a, b + 1): print(s, tree_score(IN, CD, RD, s))
