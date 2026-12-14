"""Synthetic sanity check of K selection (my own generator, not diplosim): trunk 500 SNVs + 2 subclones, hap depth
resampled from a real input's empirical depth, zero-alt dropped, no pairs. Writes D/t<k>/in/{data_hp,pairs}.tsv + key."""
import numpy as np, csv, os, sys
D='/bip8_disk/boyu114/autoexp_20261213b_data/scratch/syn'
rows=list(csv.DictReader(open('/bip8_disk/boyu114/autoexp_20261213b_data/r1/L36/s1/in/data_hp.tsv'),delimiter='\t'))
dep=np.array([int(r['ref_hp1'])+int(r['alt_hp1']) for r in rows])
rng=np.random.default_rng(7)
for t in range(40):
    chain=rng.random()<0.5
    if chain: c1=rng.uniform(0.05,1); c2=rng.uniform(0.02,c1)
    else: c1=rng.uniform(0.05,0.95); c2=rng.uniform(0.02,1-c1)
    s=rng.dirichlet([1,1])*500; sizes=[500,int(s[0]),500-int(s[0])]; ccf=[1,c1,c2]
    W=f'{D}/t{t}/in'; os.makedirs(W,exist_ok=True)
    with open(W+'/data_hp.tsv','w') as f:
        f.write('mutation_id\tsnv_hp\tref_hp1\talt_hp1\tref_hp2\talt_hp2\tclone\n'); m=0
        for k in range(3):
            for _ in range(sizes[k]):
                n=rng.choice(dep); x=rng.binomial(n,ccf[k])
                if x==0: continue
                f.write(f'm{m}\tHP1\t{n-x}\t{x}\t0\t0\t{k}\n'); m+=1
    open(W+'/pairs.tsv','w').write('mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\n')
    open(f'{D}/t{t}/key','w').write(f'{chain} {c1:.3f} {c2:.3f} {sizes}\n')
