"""Independent scorer for verify_a7. exact = same K (truth_tree clones vs inferred clones with >=1 SNV),
one-to-one majority mapping in both directions, and every true clone's parent maps to the inferred parent (root->root).
usage: python3 myscore.py <set_dir> <arm> [arm...]  -> per-seed tsv on stdout: seed K arm exact ki over/under"""
import sys, csv, collections, re

def tsv(p): return list(csv.DictReader(open(p), delimiter='\t'))

def parse_nwk(s):
    """'((1,(2)3)0)root;' -> {child: parent}, parent None for top."""
    s = s.strip().rstrip(';'); par = {}; stack = []; i = 0; last = None; pending = []
    # tokenise
    toks = re.findall(r'\(|\)|,|[^(),]+', s)
    kids_stack = [[]]
    for t in toks:
        if t == '(':
            kids_stack.append([])
        elif t == ',':
            pass
        elif t == ')':
            pending = kids_stack.pop()
        else:
            name = t
            for k in pending: par[k] = name
            pending = []
            kids_stack[-1].append(name)
    return {k: (None if v == 'root' else v) for k, v in par.items() if k != 'root'}

def score(W, arm):
    tp = {r['clone']: r['parent'] for r in tsv(f'{W}/in/truth_tree.tsv')}
    tc = {r['mutation_id']: r['clone'] for r in tsv(f'{W}/in/truth.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in tsv(f'{W}/{arm}_map.tsv')}
    ip = parse_nwk(open(f'{W}/{arm}_map.nwk').read())
    assert set(ic) == set(tc)
    I = collections.defaultdict(collections.Counter); T = collections.defaultdict(collections.Counter)
    for m in tc: I[ic[m]][tc[m]] += 1; T[tc[m]][ic[m]] += 1
    kt = len(tp); ki = len(I)
    empty_true = [c for c in tp if c not in T]
    exact = 0
    if ki == kt and not empty_true:
        i2t = {i: c.most_common(1)[0][0] for i, c in I.items()}
        t2i = {t: c.most_common(1)[0][0] for t, c in T.items()}
        if len(set(i2t.values())) == ki and all(i2t[t2i[t]] == t for t in T):
            ok = True
            for t, p in tp.items():
                want = None if p == 'root' else t2i[p]
                if ip.get(t2i[t]) != want: ok = False
            exact = int(ok)
    return kt, ki, exact, len(empty_true)

if __name__ == '__main__':
    D = sys.argv[1]; arms = sys.argv[2:]
    print('seed\tK\tarm\texact\tki\tempty_true')
    for s in range(9001, 9121):
        W = f'{D}/s{s}'
        for a in arms:
            kt, ki, ex, et = score(W, a)
            print(f'{s}\t{kt}\t{a}\t{ex}\t{ki}\t{et}')
