"""Can a copy loss that only the child clone has prove 'two clones' without any read pair? Tree 28 type, no read errors.
The child loses HP1 over S Mb (5 SNV positions per Mb). If parent and child were one clone, no remaining HP1 copy could carry a subclonal SNV older than the loss,
so every alt read of a parent SNV on the lost HP inside the lost region is proof. Expected VAF there = (cp - cc) / (1 - cc). usage: python3 loss.py > loss.txt"""
import csv, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
D = '/bip8_disk/boyu114/autoexp_runs/data/no_pair_features_20261222/losstest'; X = '/bip8_disk/boyu114/autoexp_20261218_data/bin/diplosim_rs'
def one(x):
    S, cov, s = x; W = f'{D}/S{S}_c{cov}/s{s}'; os.makedirs(W, exist_ok=True); open(W + '/d.tsv', 'w').write(f'clone T root 1.0 500\nclone A T 0.573 484\nclone B A 0.4926 16\nevent B loss_A {5 * S}\n')
    if not os.path.exists(W + '/sim/diplosim.tsv'):
        r = subprocess.run([X, '--design', W + '/d.tsv', '--seed', str(s), '--coverage', str(cov), '--min-tumour-purity', '1.0', '--max-tumour-purity', '1.0', '--read-length', '20000', '--snvs-per-mb', '5', '--constant-multiplicity', 'false', '--out', W + '/sim'], capture_output=True, text=True)
        if r.returncode: return x, None, r.stderr[-200:]
    R = [r for r in csv.DictReader(open(W + '/sim/diplosim.tsv'), delimiter='\t') if r['CLUSTER'] == '2' and r['ALLELE'] == 'A' and float(r['CN_A']) < 1]
    return x, [(int(r['HP1_ALT']), int(r['HP1_ALT']) + int(r['HP1_REF'])) for r in R], None
jobs = [(S, 40, s) for S in (2, 5, 10, 20) for s in range(702001, 702051)]
with ThreadPoolExecutor(12) as ex: res = list(ex.map(one, jobs))
print('errors', [(x, e) for x, v, e in res if v is None][:3]); print('expected VAF on the lost HP', round((.573 - .4926) / (1 - .4926), 3), '| elsewhere 0.573')
for S in (2, 5, 10, 20):
    V = [v for x, v, e in res if x[0] == S and v is not None]; a = sum(p for v in V for p, _ in v); n = sum(q for v in V for _, q in v)
    print(f'loss of {S} Mb: draws {len(V)} | parent SNVs on the lost HP, mean {sum(map(len, V)) / len(V):.1f} | alt reads mean {a / len(V):.1f}, VAF {a / n:.3f}, HP depth {n / sum(map(len, V)):.1f} | draws with >= 2 proof reads {sum(sum(p for p, _ in v) >= 2 for v in V)} | with >= 1 SNV that has >= 3 alt reads {sum(any(p >= 3 for p, _ in v) for v in V)} | mean number of such SNVs {sum(sum(p >= 3 for p, _ in v) for v in V) / len(V):.1f}')
