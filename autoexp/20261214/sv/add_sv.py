"""Second line (autoexp 20261214): append diplosim SVs as extra markers and SV-SNV same-read links as extra pairs.
usage: python3 add_sv.py <W>   reads W/in/* and W/work/sim/diplosim_sv*.tsv, writes W/sv/in/* (copy + SV rows).
SV row: mutation_id sv<ID>, counts per HP from _sv.tsv (support = alt), snv_hp = HP with more support (as SNVs), truth clone = CLUSTER.
Pair row: mutation_i sv<ID>, mutation_j m<VAR_POS> (SV first, as in _sv_pairs.tsv)."""
import csv, sys, os, shutil
W = sys.argv[1]; src = f'{W}/work/sim'; out = f'{W}/sv/in'; os.makedirs(out, exist_ok=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
for f in os.listdir(f'{W}/in'): shutil.copy(f'{W}/in/{f}', out)
hp = tsv(f'{W}/in/data_hp.tsv'); cols = list(hp[0].keys()); ids = {r['mutation_id'] for r in hp}
sv = tsv(f'{src}/diplosim_sv.tsv'); add = []; tr = []
for r in sv:
    i = lambda c: int(float(r[c])); a1, a2 = i('HP1_ALT'), i('HP2_ALT')
    if a1 + a2 == 0: continue
    rec = {c: hp[0][c] for c in cols}
    rec.update({'mutation_id': f"sv{r['SV_ID']}", 'ref_counts': i('REF_COUNT'), 'alt_counts': i('VAR_COUNT'),
                'snv_hp': 'HP1' if a1 > a2 else 'HP2' if a2 > a1 else 'NA', 'ref_hp1': i('HP1_REF'), 'alt_hp1': a1,
                'ref_hp2': i('HP2_REF'), 'alt_hp2': a2, 'ref_unphased': 0, 'alt_unphased': 0})
    add.append(rec); tr.append({'mutation_id': rec['mutation_id'], 'clone': r['CLUSTER'], 'allele': r['ALLELE'], 'true_ccf': r['TRUE_CCF']})
with open(f'{out}/data_hp.tsv', 'a') as f:
    for rec in add: f.write('\t'.join(str(rec[c]) for c in cols) + '\n')
with open(f'{out}/truth.tsv', 'a') as f:
    for t in tr: f.write(f"{t['mutation_id']}\t{t['clone']}\t{t['allele']}\t{t['true_ccf']}\n")
have = {r['mutation_id'] for r in add}; n = 0
with open(f'{out}/pairs.tsv', 'a') as f:
    for q in tsv(f'{src}/diplosim_sv_pairs.tsv'):
        a, b = f"sv{q['SV_ID']}", f"m{q['VAR_POS']}"
        if a in have and b in ids: f.write(f"{a}\t{b}\t{q['HAP']}\t{q['N11']}\t{q['N10']}\t{q['N01']}\t{q['N00']}\n"); n += 1
print(W, 'svs', len(add), 'sv_pairs', n)
