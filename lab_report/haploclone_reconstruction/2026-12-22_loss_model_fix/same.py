"""usage: python3 same.py <set> <arm> <arm>   are the clusterings and trees of two arms byte-identical?"""
import glob, sys, os
D = f'/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222/{sys.argv[1]}/hg8r'; n = bad = 0
for p in sorted(glob.glob(f'{D}/*/s*/r*/{sys.argv[3]}/tree.nwk')):
    a = os.path.dirname(p); b = a.replace(sys.argv[3], sys.argv[2])
    for f in ('tree.nwk', 'run.precluster_joint.tsv'):
        x, y = (open(f'{q}/{f}', 'rb').read() if os.path.exists(f'{q}/{f}') else None for q in (a, b)); n += 1
        if x is None or x != y: bad += 1; print('DIFFERENT', a, f, x is None, y is None)
print(n, 'files compared,', bad, 'different')
