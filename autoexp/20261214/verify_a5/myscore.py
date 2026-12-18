"""Independent exact-tree scorer. usage: python3 myscore.py <setting> <arm> [arm...]  -> per-tree tsv on stdout tail + totals"""
import sys, re, collections
D = '/bip8_disk/boyu114/autoexp_20261214_data/tune'

def rd(p):
    L = [l.rstrip('\n').split('\t') for l in open(p) if l.strip()]
    h = L[0]; return [dict(zip(h, r)) for r in L[1:]]

def parents(nwk):
    # own parser: walk chars; a label right after ')' names the node closing that paren
    s = nwk.strip().rstrip(';'); s = re.sub(r':[^(),;]*', '', s)
    par = {}; stack = []; i = 0
    while i < len(s):
        c = s[i]
        if c == '(':
            stack.append([]); i += 1
        elif c == ',':
            i += 1
        elif c == ')':
            j = i + 1
            while j < len(s) and s[j] not in '(),': j += 1
            name = s[i + 1:j]; kids = stack.pop()
            for k in kids: par[k] = name
            if stack: stack[-1].append(name)
            i = j
        else:
            j = i
            while j < len(s) and s[j] not in '(),': j += 1
            if stack: stack[-1].append(s[i:j])
            i = j
    return par  # node -> parent label (top internal gets 'root')

def exact(W, arm):
    tc = {r['mutation_id']: r['clone'] for r in rd(f'{W}/in/truth.tsv')}
    tpar = {r['clone']: r['parent'] for r in rd(f'{W}/in/truth_tree.tsv')}
    ic = {r['mutation_id']: r['clone_id'] for r in rd(f'{W}/{arm}_map.tsv')}
    ipar = parents(open(f'{W}/{arm}_map.nwk').read())
    assert set(ic) == set(tc), W
    ct = collections.Counter((ic[m], tc[m]) for m in tc)
    I = sorted(set(ic.values())); T = sorted(set(tc.values()))
    ki, kt = len(I), len(T)
    # ties: pick deterministic max (count, then label) -- report ties separately
    ties = 0
    def best(keys, f):
        nonlocal ties
        v = sorted(keys, key=lambda x: -f(x));
        if len(v) > 1 and f(v[0]) == f(v[1]): ties += 1
        return v[0]
    i2t = {i: best(T, lambda t: ct[(i, t)]) for i in I}
    t2i = {t: best(I, lambda i: ct[(i, t)]) for t in T}
    o2o = ki == kt and len(set(i2t.values())) == ki and all(i2t[t2i[t]] == t for t in T)
    ex = False
    if o2o:
        ok = True
        for t in T:
            p_inf = ipar.get(t2i[t], 'root')
            p_inf = 'root' if p_inf not in t2i.values() else p_inf
            p_true = tpar[t]
            want = 'root' if p_true == 'root' else t2i[p_true]
            ok &= (p_inf == want)
        # also: inferred tree nodes not carrying any SNV?
        ex = ok
    nodes_nwk = set(ipar) - {'root'}
    return dict(ki=ki, kt=kt, k=int(ki == kt), o2o=int(o2o), exact=int(ex), ties=ties,
                emptynodes=len(nodes_nwk - set(I)), unplaced=len(set(I) - nodes_nwk))

if __name__ == '__main__':
    S = sys.argv[1]; arms = sys.argv[2:]
    tot = collections.Counter(); rows = []
    for s in range(3001, 3121):
        W = f'{D}/{S}/s{s}'
        r = {a: exact(W, a) for a in arms}
        rows.append((s, r))
        for a in arms:
            for m in ('k', 'o2o', 'exact', 'ties', 'emptynodes', 'unplaced'): tot[(a, m)] += r[a][m]
    print(S, ' '.join(f"{a}: exact {tot[(a,'exact')]} K {tot[(a,'k')]} o2o {tot[(a,'o2o')]} ties {tot[(a,'ties')]} empty {tot[(a,'emptynodes')]} unpl {tot[(a,'unplaced')]}" for a in arms))
    with open(f'/bip8_disk/boyu114/autoexp_20261214_data/verify_a5/my_{S}.tsv', 'w') as f:
        f.write('seed\tkt\t' + '\t'.join(f'{a}_ki\t{a}_exact' for a in arms) + '\n')
        for s, r in rows: f.write(f"{s}\t{r[arms[0]]['kt']}\t" + '\t'.join(f"{r[a]['ki']}\t{r[a]['exact']}" for a in arms) + '\n')
