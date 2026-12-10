"""HG008 1+1 trunk cluster (rho 0.02 run): total VAF vs own-HP hVAF; leak/purity predicts total = hVAF/2 (~0.487), pure misphasing predicts 0.5."""
import csv
cl = {x['mutation_id']: x['cluster_id'] for x in csv.DictReader(open('/bip8_disk/boyu114/main_work/autoexp/20261209/run_hg008_rho/r0.02.precluster.tsv'), delimiter='\t')}
A = D = a1 = d1 = ao = do = 0
for x in csv.DictReader(open('/bip8_disk/boyu114/autoexp_20261208b_data/hg008_real/data_hp.tsv'), delimiter='\t'):
    if x['snv_hp'] not in ('HP1', 'HP2') or cl.get(x['mutation_id']) != '0': continue
    h = x['snv_hp'][-1]; o = '1' if h == '2' else '2'
    if x['cn_hp'+h] != '1' or x['cn_hp'+o] != '1': continue
    A += int(x['alt_counts']); D += int(x['alt_counts']) + int(x['ref_counts'])
    a1 += int(x['alt_hp'+h]); d1 += int(x['alt_hp'+h]) + int(x['ref_hp'+h]); ao += int(x['alt_hp'+o]); do += int(x['alt_hp'+o]) + int(x['ref_hp'+o])
print(f'total VAF {A/D:.4f}  own-HP hVAF {a1/d1:.4f}  other-HP alt frac {ao/do:.4f}  own/(own+other) depth {d1/(d1+do):.4f}')
