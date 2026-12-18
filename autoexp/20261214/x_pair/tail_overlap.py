"""x_pair: are high-ref truncal SNVs (own-HP ref >= 20%) the same in HG008 ONT and PacBio? usage: python3 tail_overlap.py"""
import csv
rd = lambda p: {r['mutation_id']: r for r in csv.DictReader(open(p), delimiter='\t')}
O = rd('/bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv'); P = rd('/bip8_disk/boyu114/hg008_haploclone_pacbio/input/data_hp.tsv')
lab = {m: r['layer'] for m, r in rd('/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv').items()}
def own(r):
    h = r['snv_hp']
    if h not in ('HP1', 'HP2'): return None
    o = 'hp1' if h == 'HP1' else 'hp2'; return int(r['ref_' + o]), int(r['alt_' + o]), h
def hi(D):
    out = {}
    for m, r in D.items():
        o = own(r)
        if o and lab.get(m) == 'truncal' and o[0] + o[1] >= 8: out[m] = (o[0] / (o[0] + o[1]), o[2])
    return out
ho, hp = hi(O), hi(P); both = ho.keys() & hp.keys()
for t in (0.2, 0.3):
    a = {m for m in both if ho[m][0] >= t}; b = {m for m in both if hp[m][0] >= t}
    print(f'ref>={t}: ONT {len(a)}, PacBio {len(b)}, both {len(a & b)} (of {len(both)} truncal SNVs with HP in both)')
    for m in sorted(a & b)[:8]: print('  ', m, f'ONT {ho[m][0]:.2f} {ho[m][1]}', f'PB {hp[m][0]:.2f} {hp[m][1]}')
print('HP call disagreement ONT vs PB (truncal):', sum(ho[m][1] != hp[m][1] for m in both), '/', len(both))
