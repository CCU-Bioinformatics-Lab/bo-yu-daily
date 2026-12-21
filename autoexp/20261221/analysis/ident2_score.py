"""Observation metric (PROTOCOL addendum 17:20): whole-tree / K right among identifiable vs non-identifiable tree-draws (ident/ident2_trees.tsv).
usage: python3 analysis/ident_score.py <arm> [sets]"""
import csv, subprocess, sys, collections
arm = sys.argv[1]; sets = sys.argv[2] if len(sys.argv) > 2 else 'D1 D2 D3'
idt = {(r['set'], r['seed'].lstrip('s'), r['draw'].lstrip('r')): r['identifiable2'] for r in csv.DictReader(open('ident/ident2_trees.tsv'), delimiter='\t')}
out = subprocess.run(['python3', 'score.py', arm, sets, '0 1 2', '--rows'], capture_output=True, text=True).stdout
c = collections.Counter()
for l in out.splitlines():
    if not l.startswith('ROW'): continue
    x = l.split('\t'); i = idt[(x[2], x[3], x[4])]
    c[i, 'n'] += 1; c[i, 'K'] += int(x[8]); c[i, 'tree'] += int(x[9]); c[i, 'under'] += int(x[7]) < int(x[6]); c[i, 'over'] += int(x[7]) > int(x[6])
for i in ('yes', 'no'):
    print(f"{arm}\tidentifiable={i}\tn {c[i,'n']}\tK right {c[i,'K']}\ttree right {c[i,'tree']}\tunder {c[i,'under']}\tover {c[i,'over']}")
