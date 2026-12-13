"""R4 PacBio copy of real/compare.py (input path only). Cross-tab clusters x reference layer for map tsvs (mutation_id, clone_id, ccf ...) + newick.
usage: python3 compare.py MAP.tsv [MAP.tsv ...]   (newick = same path with .nwk)"""
import sys, csv, collections as co, statistics as st
I = '/bip8_disk/boyu114/hg008_haploclone_pacbio/input/'
lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(I + 'labels.tsv'), delimiter='\t')}
d = {r['mutation_id']: r for r in csv.DictReader(open(I + 'data_hp.tsv'), delimiter='\t')}
L = ['truncal', 'L111', 'L48', 'L16', 'other_clade', 'none']
def vaf(m):
    r = d[m]; h = r['snv_hp'][-1]
    if h not in '12': return None
    a = int(r['alt_hp' + h]); n = a + int(r['ref_hp' + h]); return a / n if n else None
for path in sys.argv[1:]:
    rows = list(csv.DictReader(open(path), delimiter='\t'))
    nwk = open(path[:-4] + '.nwk').read().strip()
    cc = co.defaultdict(co.Counter); ccf = {}
    for r in rows: cc[r['clone_id']][lab[r['mutation_id']]] += 1; ccf[r['clone_id']] = float(r['ccf'])
    print(f'\n== {path}\n   tree {nwk}   N {len(rows)}')
    print('   clone  ccf    ' + ' '.join(f'{x:>8}' for x in L) + '   medVAF(HP)')
    for k in sorted(cc, key=lambda k: -ccf[k]):
        v = [x for x in (vaf(r['mutation_id']) for r in rows if r['clone_id'] == k) if x is not None]
        print(f'   {k:>5} {ccf[k]:.3f}  ' + ' '.join(f'{cc[k][x]:>8}' for x in L) + f'   {st.median(v):.3f}' if v else '')
