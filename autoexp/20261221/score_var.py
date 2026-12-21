"""[sets_cl copy] Score arms on the 10-tree sets (PROTOCOL). A tree-draw is right when clone count AND rooted shape equal the truth.
Truth = clones with >= 5 seen SNVs (smaller ones contracted into their parent) or with >= 1 seen SNV; either is accepted (as 2026-12-19 score_tree.py).
Seen = SNVs in the arm's input table a1.tsv; artefact SNVs (truth clone 0) are not clones. Also reports whether the closest true pair landed in
two different answer clusters ('pair split').
usage: python3 score.py <arm> "<sets>" "<draws>" [--rows]"""
import csv, collections, sys, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/tools')
from eval_diplosim_haploclone import newick_parents
VT = os.environ['VTAG']; DATA = '/bip8_disk/boyu114/autoexp_20261221_data'; HERE = os.path.dirname(os.path.abspath(__file__))
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))

def shape(par):
    kids = collections.defaultdict(list)
    for c, p in par.items(): kids[p if p in par else 'ROOT'].append(c)
    f = lambda c: '(' + ''.join(sorted(f(k) for k in kids[c])) + ')'
    return f('ROOT')

def truth(I, seen, m):
    tp = {r['clone']: r['parent'] for r in tsv(I + '/truth_tree.tsv')}
    for c in [c for c in tp if seen[c] < m]:
        for x in tp:
            if tp[x] == c: tp[x] = tp[c]
        del tp[c]
    return tp

def answer(O):
    used = {r['clone_id'] for r in tsv(O + '/map.tsv')}; ip = newick_parents(open(O + '/tree.nwk').read())
    def up(p):
        while p in ip and p not in used: p = ip[p]
        return p
    return {c: up(p) for c, p in ip.items() if c in used}

def score(arm, S, s, r, pair):
    I = f'{DATA}/sets_var/{VT}/{S}/s{s}/r{r}/in'; O = f'{DATA}/runs/{arm}/{S}/s{s}/r{r}'
    if not (os.path.exists(O + '/tree.nwk') and os.path.exists(O + '/map.tsv')): return None
    tc = {x['mutation_id']: x['clone'] for x in tsv(I + '/truth.tsv')}
    seen = collections.Counter(tc[x['mutation_id']] for x in tsv(O + '/a1.tsv') if tc.get(x['mutation_id'], '0') != '0')
    T = [truth(I, seen, 5), truth(I, seen, 1)]; a = answer(O)
    kok = len(a) in {len(t) for t in T}; tok = shape(a) in {shape(t) for t in T}
    split = None
    if pair and '/' in pair:
        x, y = pair.split('/'); lab = {q['mutation_id']: q['clone_id'] for q in tsv(O + '/map.tsv')}
        cx = collections.Counter(lab[m] for m, c in tc.items() if c == x and m in lab); cy = collections.Counter(lab[m] for m, c in tc.items() if c == y and m in lab)
        if cx and cy: split = cx.most_common(1)[0][0] != cy.most_common(1)[0][0]
    return dict(k_true=len(T[0]), k_ans=len(a), k_ok=kok, tree_ok=tok, pair_split=split)

def main():
    arm, sets, draws = sys.argv[1], sys.argv[2].split(), [int(x) for x in sys.argv[3].split()]; rows = '--rows' in sys.argv
    tot = collections.Counter()
    for S in sets:
        per = collections.Counter()
        for row in tsv(f'{HERE}/sets/{S}.tsv'):
            for r in draws:
                v = score(arm, S, row['seed'], r, row['pair'])
                if v is None: per['missing'] += 1; continue
                per['n'] += 1; per['tree'] += v['tree_ok']; per['k'] += v['k_ok']; per['over'] += v['k_ans'] > v['k_true']; per['under'] += v['k_ans'] < v['k_true']
                per['split'] += bool(v['pair_split'])
                if rows: print('ROW', arm, S, row['seed'], r, row['kind'], v['k_true'], v['k_ans'], int(v['k_ok']), int(v['tree_ok']), v['pair_split'], sep='\t')
        print(f"{arm}\t{S}\ttree {per['tree']}/{per['n']}\tK {per['k']}\tover {per['over']}\tunder {per['under']}\tpair_split {per['split']}\tmissing {per['missing']}")
        tot += per
    print(f"{arm}\tALL\ttree {tot['tree']}/{tot['n']}\tK {tot['k']}\tover {tot['over']}\tunder {tot['under']}\tpair_split {tot['split']}\tmissing {tot['missing']}")

if __name__ == '__main__': main()
