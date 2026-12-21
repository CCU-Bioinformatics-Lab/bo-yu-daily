"""Add the bulk-mean tumour copy number per HP (cnm_hp1, cnm_hp2) to data_hp.tsv: what a perfect copy-number caller would report
(state x cell fraction averaged over tumour cells). Taken from the simulator's CN_A / CN_B columns only (no clone, CCF or truth columns).
The converter floors these to integers (1.36 -> 1), which is the input bug of SURPRISES S5. usage: add_cnm.py data_hp.tsv diplosim.tsv out.tsv"""
import csv, sys
cn = {f"m{r['VAR_POS']}": (r['CN_A'], r['CN_B']) for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
with open(sys.argv[3], 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]) + ['cnm_hp1', 'cnm_hp2'], delimiter='\t', lineterminator='\n'); w.writeheader()
    for r in rows: r['cnm_hp1'], r['cnm_hp2'] = cn[r['mutation_id']]; w.writerow(r)
