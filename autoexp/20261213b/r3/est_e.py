"""R3 rule (written before running): VAF-term per-read error E = pooled ref fraction on the SNV's own HP among SNVs whose own-HP
VAF >= 0.8 (proxy for CCF ~ 1, no truth labels), floored at 1e-3. usage: python3 est_e.py <W>  -> prints E"""
import csv, sys
r = [x for x in csv.DictReader(open(f'{sys.argv[1]}/in/data_hp.tsv'), delimiter='\t') if x['snv_hp'] in ('HP1', 'HP2')]
A = R = 0
for x in r:
    h = x['snv_hp'][-1]; a, f = int(x[f'alt_hp{h}']), int(x[f'ref_hp{h}'])
    if a + f > 0 and a / (a + f) >= 0.8: A += a; R += f
print(max(1e-3, R / max(1, A + R)))
