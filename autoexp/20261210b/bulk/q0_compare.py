"""Probe 4: HG008 chr19-22, trunk 1 - hVAF on the same SNVs: new pipeline (-Q 10) vs -Q 0 vs old table.
Trunk-like = carrying-HP hVAF > 0.8 in the -Q 10 table, carrying depth >= 8, >= 3 phased alt."""
import csv, gzip
W = '/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/work'
OLD = '/bip8_disk/boyu114/main_work/lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv'
def load(path, old=False):
    out = {}
    op = gzip.open if path.endswith('.gz') else open
    rd = csv.DictReader(op(path, 'rt'), delimiter='\t') if old else (dict(zip(['chrom', 'pos', 'ref', 'alt', 'depth', 'ref_count', 'alt_count', 'hp1_ref', 'hp1_alt', 'hp2_ref', 'hp2_alt'], l.split('\t'))) for l in open(path))  # per-chrom work files have no header
    for r in rd:
        k = (r['chrom'], int(r['pos']))
        if old: h = [int(r['ref_hp1']), int(r['alt_hp1']), int(r['ref_hp2']), int(r['alt_hp2'])]
        else: h = [int(r['hp1_ref']), int(r['hp1_alt']), int(r['hp2_ref']), int(r['hp2_alt'])]
        out[k] = h
    return out
def hv(h):
    r1, a1, r2, a2 = h
    if a1 + a2 < 3: return None
    a, d = (a1, a1 + r1) if a1 >= a2 else (a2, a2 + r2)
    return (a / d, d) if d >= 8 else None
q10, q0 = {}, {}
for c in ('chr19', 'chr20', 'chr21', 'chr22'):
    q10.update(load(f'{W}/HG008/{c}.snv.tsv')); q0.update(load(f'{W}/HG008_q0/HG008/{c}.snv.tsv'))
old = load(OLD, old=True)
keys = [k for k in q10 if hv(q10[k]) and hv(q10[k])[0] > 0.8 and k in q0 and hv(q0[k])]
ko = [k for k in keys if k in old and hv(old[k])]
f = lambda T, K: sum(1 - hv(T[k])[0] for k in K) / len(K)
dep = lambda T, K: sorted(hv(T[k])[1] for k in K)[len(K) // 2]
print(f'n={len(keys)}  1-hVAF: Q10 {f(q10, keys):.4f}  Q0 {f(q0, keys):.4f}   median carrying depth Q10 {dep(q10, keys)} Q0 {dep(q0, keys)}')
print(f'shared with old n={len(ko)}: Q10 {f(q10, ko):.4f}  Q0 {f(q0, ko):.4f}  old {f(old, ko):.4f}  median depth old {dep(old, ko)}')
