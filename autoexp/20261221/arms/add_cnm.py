"""Add the bulk-mean tumour copy number per HP (cnm_hp1, cnm_hp2) to data_hp.tsv: what a perfect copy-number caller would report
(state x cell fraction averaged over tumour cells). Taken from the simulator's CN_A / CN_B columns only (no clone, CCF or truth columns).
The converter floors these to integers (1.36 -> 1), which is the input bug of SURPRISES S5. usage: add_cnm.py data_hp.tsv diplosim.tsv out.tsv"""
import csv, sys, os, random
cn = {f"m{r['VAR_POS']}": (r['CN_A'], r['CN_B']) for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
# optional CN caller error (env CNSD): one Gaussian draw per distinct CN value per HP column (segment-level error), seeded by the data path
sd = float(os.environ.get('CNSD', '0'))
if sd > 0:
    g = random.Random(sys.argv[1]); err = {}
    def noisy(v, h):
        if os.environ.get('CNKEEPINT') and float(v) == round(float(v)): return v
        if (v, h) not in err: err[v, h] = g.gauss(0, sd)
        return str(max(0.0, round(float(v) + err[v, h], 4)))
    cn = {m: (noisy(a, 1), noisy(b, 2)) for m, (a, b) in cn.items()}
with open(sys.argv[3], 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]) + ['cnm_hp1', 'cnm_hp2'], delimiter='\t', lineterminator='\n'); w.writeheader()
    for r in rows: r['cnm_hp1'], r['cnm_hp2'] = cn[r['mutation_id']]; w.writerow(r)
