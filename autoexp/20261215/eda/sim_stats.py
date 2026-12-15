"""EDA 20261215: same per-read statistics as read_stats.py, on diplosim --read-patterns output.
usage: python3 sim_stats.py <sim_dir> [<sim_dir> ...]   (pooled over dirs)
covered SNVs = SNVS + OTHER_HP_SNVS of a read; alt = state 1. truncal = TRUE_CCF == 1."""
import sys, collections, itertools


def b3(n): return str(n) if n < 3 else '>=3'


ncov = collections.Counter(); nalt = collections.Counter(); ncs = collections.Counter(); nas_ = collections.Counter()
pc = collections.Counter(); pa = collections.Counter(); pd = collections.Counter()
nsnv = nsub = part = part_s = parta = parta_s = 0
for d in sys.argv[1:]:
    cls = {}
    for l in open(f'{d}/diplosim.tsv'):
        f = l.split('\t')
        if f[0] == 'VAR_POS': continue
        cls[f[0]] = 'trunc' if float(f[10]) >= 0.999 else 'sub'
    seen_c, seen_a, seen_d = set(), set(), set(); P, PA = set(), set()
    for l in open(f'{d}/diplosim_read_patterns.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'READ_ID': continue
        st = []
        for fld in (f[5], f[7]):
            if fld != '.': st += [tuple(x.split(':')) for x in fld.split(',')]
        if not st: continue
        ncov[b3(len(st))] += 1; na = sum(s == '1' for _, s in st); nalt[b3(na)] += 1
        sub = [(i, s) for i, s in st if cls.get(i) == 'sub']
        if sub:
            ncs[b3(len(sub))] += 1; nas_[b3(sum(s == '1' for _, s in sub))] += 1
        same = [tuple(x.split(':')) for x in f[5].split(',')] if f[5] != '.' else []
        for (i1, s1), (i2, s2) in itertools.combinations(sorted(st), 2):
            k = (i1, i2); cp = '-'.join(sorted((cls[i1], cls[i2])))
            if k not in seen_c: seen_c.add(k); pc[cp] += 1; P.update(k)
            if s1 == '1' and s2 == '1' and k not in seen_a: seen_a.add(k); pa[cp] += 1; PA.update(k)
        for (i1, s1), (i2, s2) in itertools.combinations(sorted(same), 2):
            k = (i1, i2)
            if s1 != s2 and k not in seen_d: seen_d.add(k); pd['-'.join(sorted((cls[i1], cls[i2])))] += 1
    nsnv += len(cls); nsub += sum(v == 'sub' for v in cls.values())
    part += len(P); part_s += sum(cls[x] == 'sub' for x in P); parta += len(PA); parta_s += sum(cls[x] == 'sub' for x in PA)
tot = sum(ncov.values()); tots = sum(ncs.values())
print(f'## diplosim ({len(sys.argv) - 1} trees pooled)')
print(f'reads covering >=1 SNV: {tot}')
print('  covered SNVs per read: ' + ' '.join(f'{k}:{ncov[k]} ({ncov[k]/tot:.3f})' for k in ('1', '2', '>=3')))
print('  alt SNVs per read:     ' + ' '.join(f'{k}:{nalt[k]} ({nalt[k]/tot:.3f})' for k in ('0', '1', '2', '>=3')))
print(f'reads covering >=1 subclonal SNV: {tots}')
print('  covered sub SNVs:      ' + ' '.join(f'{k}:{ncs[k]} ({ncs[k]/tots:.3f})' for k in ('1', '2', '>=3')))
print('  alt sub SNVs:          ' + ' '.join(f'{k}:{nas_[k]} ({nas_[k]/tots:.3f})' for k in ('0', '1', '2', '>=3')))
print(f'distinct SNV pairs covered: {sum(pc.values())} {dict(pc)}')
print(f'distinct pairs alt-alt:     {sum(pa.values())} {dict(pa)}')
print(f'distinct pairs discordant (same HP): {sum(pd.values())} {dict(pd)}')
print(f'SNVs with >=1 covered partner: {part}/{nsnv} ({part/nsnv:.3f}); subclonal {part_s}/{nsub} ({part_s/max(nsub,1):.3f})')
print(f'SNVs with >=1 alt-alt partner: {parta}/{nsnv} ({parta/nsnv:.3f}); subclonal {parta_s}/{nsub} ({parta_s/max(nsub,1):.3f})')
