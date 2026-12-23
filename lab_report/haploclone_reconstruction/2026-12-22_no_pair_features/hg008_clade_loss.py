"""HG008: losses private to a nested group of clones, from PURPLE segments of the 8 clones (1 Mb bins). A bin is lost in a clone when its minor copy number rounds to 0; a clade event = every clone of the clade lost, every clone outside keeps both haplotypes (minor >= 1)."""
import csv, glob, collections, itertools
F = {f.split('HG008T-')[-1].split('.')[0]: f for f in glob.glob('/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/*/*/*/analysis/GRCh38/*/*/copy_number/*.purple.segment.tsv')}
print(sorted(F)); B = collections.defaultdict(dict)
for c, f in F.items():
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['chromosome'] in ('chrX', 'chrY') or int(r['bafCount']) < 20: continue
        m, t = float(r['minorAlleleCopyNumber']), float(r['tumorCopyNumber'])
        for b in range(int(r['start']) // 10**6, int(r['end']) // 10**6 + 1):
            lo, hi = max(int(r['start']), b * 10**6), min(int(r['end']), (b + 1) * 10**6)
            if hi - lo > 5e5: B[r['chromosome'], b][c] = (m, t)
CL = {'7 (all but 3E4)': {'2D6', '2E6', 'SC14', 'SC24', 'SC28', 'SC9', 'SC6'}, '6': {'2D6', '2E6', 'SC14', 'SC24', 'SC28', 'SC9'}, '4 (SC14 SC24 SC28 SC9)': {'SC14', 'SC24', 'SC28', 'SC9'}, '2D6+2E6': {'2D6', '2E6'}, 'SC14+SC28': {'SC14', 'SC28'}, 'SC24+SC9': {'SC24', 'SC9'}}
CL.update({x + ' only': {x} for x in F}); full = {k: v for k, v in B.items() if len(v) == len(F)}; print('bins with all clones', len(full)); T = collections.defaultdict(list); pat = collections.Counter()
for k, v in full.items():
    lost = {c for c, (m, t) in v.items() if m < .5}; pat[tuple(sorted(lost))] += 1
    for n, s in CL.items():
        if lost == s: T[n].append(k)
for n in CL:
    g = collections.Counter(c for c, _ in T[n]); print(f'{n}: {len(T[n])} Mb', dict(g.most_common(6)))
print('lost in no clone', pat[()], 'in all', pat[tuple(sorted(F))]); print('other patterns', [(len(k), k, n) for k, n in pat.most_common(25) if 0 < len(k) < 8 and set(k) not in CL.values()][:8])
