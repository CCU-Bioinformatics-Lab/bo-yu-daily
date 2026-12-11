"""Input-level rescue of unphased reads (autoexp 20261211, new mechanism probe): after phase_drop.py, put unphased reads
back on HPs without new information: unphased alt reads can only come from the SNV's own HP (the one with phased alt);
variant 3 (verify_2 bias fix): own-HP unphased reads total = Binomial(alt_u + ref_u, share); own-HP ref = that minus alt_u (floored at 0); unphased reads are split by the expected depth share of the own HP, (t c_own + 1 - t) / (t (c1 + c2) + 2 (1 - t)).
SNVs with no phased alt stay as they are. usage: phase_rescue.py F IN OUT  (F = unphased fraction passed to phase_drop)"""
import csv, sys, subprocess, os
f, src, out = sys.argv[1], sys.argv[2], sys.argv[3]
tmp = out + '.drop'
subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'phase_drop.py'), f, src, tmp], check=True)
R = list(csv.DictReader(open(tmp), delimiter='\t'))
for r in R:
    if r['snv_hp'] not in ('HP1', 'HP2'): continue
    h = r['snv_hp'][-1]; o = '2' if h == '1' else '1'
    t = float(r['tumour_content']); c1, c2 = int(r['cn_hp1']), int(r['cn_hp2']); co = c1 if h == '1' else c2
    share = (t * co + 1 - t) / (t * (c1 + c2) + 2 * (1 - t))
    au, ru = int(r['alt_unphased']), int(r['ref_unphased'])
    import random, zlib
    ro = sum(random.Random(zlib.crc32(r["mutation_id"].encode()) + 7).random() < share for _ in range(ru)) if False else 0
    rng = random.Random(zlib.crc32(r["mutation_id"].encode()) + 7)
    ro = max(0, sum(rng.random() < share for _ in range(au + ru)) - au)
    ro = min(ro, ru)
    r[f'alt_hp{h}'] = int(r[f'alt_hp{h}']) + au
    r[f'ref_hp{h}'] = int(r[f'ref_hp{h}']) + ro
    r[f'ref_hp{o}'] = int(r[f'ref_hp{o}']) + ru - ro
    r['alt_unphased'] = 0; r['ref_unphased'] = 0
w = csv.DictWriter(open(out, 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
os.remove(tmp)
