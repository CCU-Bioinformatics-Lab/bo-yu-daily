"""Review R3: share of tree-draws where the closest true pair is split into two answer clusters, by CCF gap bin (sets_cl, D1-D3).
usage: python3 analysis/gap_bins.py <arm> ..."""
import csv, subprocess, sys, collections
gap = {}
for S in ['D1', 'D2', 'D3']:
    for r in csv.DictReader(open(f'sets/{S}.tsv'), delimiter='\t'):
        a, b = [float(x) for x in r['ccf'].split('/')]; gap[r['seed']] = abs(a - b)
bin_ = lambda g: '0-0.03' if g < 0.03 else '0.03-0.06' if g < 0.06 else '0.06-0.10'
for arm in sys.argv[1:]:
    out = subprocess.run(['python3', 'score_cl.py', arm, 'D1 D2 D3', '0 1 2', '--rows'], capture_output=True, text=True).stdout
    c = collections.Counter()
    for l in out.splitlines():
        if l.startswith('ROW'):
            x = l.split('\t'); b = bin_(gap[x[3]]); c[b, 'n'] += 1; c[b, 'split'] += x[10] == 'True'; c[b, 'tree'] += int(x[9])
    print(arm, ' | '.join(f"{b}: split {c[b,'split']}/{c[b,'n']}, tree {c[b,'tree']}" for b in ('0-0.03', '0.03-0.06', '0.06-0.10')))
