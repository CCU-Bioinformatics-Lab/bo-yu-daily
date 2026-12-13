"""B3 step 2: do simulated truncal SNVs show HG008-like per-read errors? usage: python3 validate.py <diplosim_out_dir>...
Truncal = TRUE_CCF 1 (purity 1). Prints pooled own-HP ref fraction and other-HP alt fraction (G1 HG008 ONT: 2.57% / 0.78%,
truncal somatic 2.91% / 0.52%; PacBio 0.38% / 0.16%, truncal 0.53% / 0.03%)."""
import csv, sys
O = R = X = A = n = 0
for d in sys.argv[1:]:
    for r in csv.DictReader(open(f'{d}/diplosim.tsv'), delimiter='\t'):
        if r['ALLELE'] not in ('A', 'B') or float(r['TRUE_CCF']) < 0.999: continue
        o, x = ('1', '2') if r['ALLELE'] == 'A' else ('2', '1')
        oa, orf, xa, xr = (int(r[f'HP{o}_ALT']), int(r[f'HP{o}_REF']), int(r[f'HP{x}_ALT']), int(r[f'HP{x}_REF']))
        O += oa + orf; R += orf; X += xa + xr; A += xa; n += 1
print(f'trees {len(sys.argv) - 1}  truncal SNVs {n}  own-HP ref {R}/{O} = {100 * R / O:.2f}%  other-HP alt {A}/{X} = {100 * A / X:.2f}%')
