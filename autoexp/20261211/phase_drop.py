"""Imperfect phasing probe (autoexp 20261211): each HP-tagged read becomes unphased with probability f (binomial per SNV
and HP, seed fixed by mutation id). snv_hp = HP with more phased alt reads (NA if none). usage: phase_drop.py F IN OUT"""
import csv, sys, random, zlib
f = float(sys.argv[1]); R = list(csv.DictReader(open(sys.argv[2]), delimiter='\t'))
for r in R:
    rng = random.Random(zlib.crc32(r['mutation_id'].encode()))
    for k in ('ref', 'alt'):
        moved = 0
        for h in ('1', '2'):
            n = int(r[f'{k}_hp{h}']); d = sum(rng.random() < f for _ in range(n)); r[f'{k}_hp{h}'] = n - d; moved += d
        r[f'{k}_unphased'] = int(r[f'{k}_unphased']) + moved
    a1, a2 = int(r['alt_hp1']), int(r['alt_hp2'])
    r['snv_hp'] = 'HP1' if a1 > a2 else 'HP2' if a2 > a1 else 'NA'
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), list(R[0].keys()), delimiter='\t'); w.writeheader(); w.writerows(R)
