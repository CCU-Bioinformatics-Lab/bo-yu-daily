"""Plan C: run diplosim seeds 1..N with the HG008 1+1 parameters, keep trees that look like the HG008 main line.
Rule 1: linear chain of 4 clones, subclone SNV counts strictly decreasing top to bottom.
Rule 2: rule 1 + CCF of clones 2, 3, 4 each within 0.10 of HG008 (0.93, 0.40, 0.13).
Usage: python3 select_trees.py OUT_DIR N  -> OUT_DIR/select/{all_trees.tsv, seed*/ (matches only)}"""
import csv
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

DIPLOSIM = str(Path('diplosim/target/release/diplosim').resolve())
PARAMS = ['--n-clones', '4', '--n-snv', '4000', '--prop-truncal-snvs', '0.98', '--coverage', '56',
          '--min-tumour-purity', '1.0', '--max-tumour-purity', '1.0', '--prop-snv-on-b', '0.5']
HG_CCF, TOL = (0.93, 0.40, 0.13), 0.10


def tree(d):
    kids, snv, root = {}, {}, None
    for e in csv.DictReader(open(d / 'diplosim_treeedges.tsv'), delimiter='\t'):
        snv[e['Child']] = int(e['SNVs'])
        if e['Truncal'] == 'Yes':
            root = e['Child']
        else:
            kids.setdefault(e['Parent'], []).append(e['Child'])
    prop = {r['Clone']: float(r['Proportion']) for r in csv.DictReader(open(d / 'diplosim_cloneprops.tsv'), delimiter='\t')}

    def ccf(n):
        return prop[n] + sum(ccf(k) for k in kids.get(n, []))
    chain, n = [root], root
    while len(kids.get(n, [])) == 1:
        n = kids[n][0]
        chain.append(n)
    linear = len(chain) == 4
    return linear, chain, [snv[c] for c in chain], [ccf(c) for c in chain]


def one(args):
    seed, keep_dir = args
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp) / 'run'
        r = subprocess.run([DIPLOSIM, *PARAMS, '--seed', str(seed), '--out', str(d)],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if r.returncode:
            return seed, 'failed', '', '', 0, 0
        linear, chain, snv, ccf = tree(d)
        r1 = linear and snv[1] > snv[2] > snv[3]
        r2 = r1 and all(abs(c - h) <= TOL for c, h in zip(ccf[1:], HG_CCF))
        if r1:
            shutil.copytree(d, Path(keep_dir) / f'seed{seed}')
        return (seed, 'linear' if linear else 'branched', '/'.join(map(str, snv)) if linear else '',
                '/'.join(f'{c:.3f}' for c in ccf) if linear else '', int(r1), int(r2))


def main():
    out, n = Path(sys.argv[1]) / 'select', int(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(48) as ex:
        res = list(ex.map(one, [(s, str(out)) for s in range(1, n + 1)], chunksize=50))
    with open(out / 'all_trees.tsv', 'w') as fh:
        fh.write('seed\tshape\tsnv_chain\tccf_chain\trule1\trule2\n')
        fh.writelines('\t'.join(map(str, r)) + '\n' for r in res)
    ok = [r for r in res if r[1] != 'failed']
    print('runs', len(ok), 'failed', len(res) - len(ok), 'linear', sum(r[1] == 'linear' for r in ok),
          'rule1', sum(r[4] for r in ok), 'rule2', sum(r[5] for r in ok))
    for r in ok:
        if r[5]:
            print(r)


if __name__ == '__main__':
    main()
