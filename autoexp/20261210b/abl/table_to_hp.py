"""Real per-SNV table (or a diplosim diplosim.tsv, 20261210b twin check) -> haploclone data_hp.tsv (balanced-proxy sites only, every site 1+1, SNV HP = HP with more alt
reads, sites with < 3 phased alt reads dropped). Random subsample of N sites (seed). usage: real_to_hp.py TABLE OUT_DIR N SEED"""
import sys, random, os
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261210/bulk_eval'); import stats
tab, out, n, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rows = [r for r in (stats.read_sim(tab) if tab.endswith('diplosim.tsv') else stats.read_real(tab)) if r['balanced'] and r['hp1_alt'] + r['hp2_alt'] >= 3 and r['hp1_alt'] != r['hp2_alt']]
random.Random(seed).shuffle(rows); rows = rows[:n]
os.makedirs(out, exist_ok=True)
cols = ['mutation_id', 'sample_id', 'ref_counts', 'alt_counts', 'major_cn', 'minor_cn', 'normal_cn', 'tumour_content', 'snv_hp',
        'cn_hp1', 'cn_hp2', 'ref_hp1', 'alt_hp1', 'ref_hp2', 'alt_hp2', 'ref_unphased', 'alt_unphased', 'segment_id']
with open(f'{out}/data_hp.tsv', 'w') as f:
    f.write('\t'.join(cols) + '\n')
    for i, r in enumerate(rows):
        hp = 'HP1' if r['hp1_alt'] > r['hp2_alt'] else 'HP2'
        v = [f'm{i}', 'S1', r['hp1_ref'] + r['hp2_ref'], r['hp1_alt'] + r['hp2_alt'], 1, 1, 2, 1.0, hp, 1, 1,
             r['hp1_ref'], r['hp1_alt'], r['hp2_ref'], r['hp2_alt'], 0, 0, 1]
        f.write('\t'.join(map(str, v)) + '\n')
print(len(rows), 'sites')
