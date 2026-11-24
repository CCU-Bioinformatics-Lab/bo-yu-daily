"""haploclone on diplosim seed 5825 (the most HG008-like tree from plan C). Same settings as
tools/run_diplosim_haploclone_batch.py: -d binomial -b 1000 -n 3000 --num-chains 4; modes base and a1; hc seeds 1, 2.
Usage (repo root): python3 run_haploclone_5825.py OUT_DIR  -> OUT_DIR/hc5825/{results.tsv, run_* , in/}"""
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path.cwd()
sys.path.insert(0, str(REPO / 'tools'))
from eval_diplosim_haploclone import evaluate  # noqa: E402

HC = '/bip8_disk/boyu114/haploclone/target/release/haploclone'
out = Path(sys.argv[1])
sim, w = out / 'select' / 'seed5825', out / 'hc5825'
inp = w / 'in'
w.mkdir(exist_ok=True)
subprocess.run([sys.executable, '-I', REPO / 'tools/diplosim_to_haploclone.py', sim, inp], check=True)


def job(t):
    mode, h = t
    run = w / f'run_{mode}_h{h}'
    data = inp / ('data.tsv' if mode == 'base' else 'data_hp.tsv')
    with open(f'{run}.log', 'w') as fh:
        subprocess.run([HC, '--hp-mode', mode, 'run', '-i', data, '-o', run, '-d', 'binomial', '-b', '1000', '-n', '3000',
                        '--num-chains', '4', '--seed', str(h)], check=True, stdout=fh, stderr=subprocess.STDOUT)
        subprocess.run([HC, '--hp-mode', mode, 'map', '-i', run, '-o', f'{run}_map.tsv', '-t', f'{run}_map.nwk'],
                       check=True, stdout=fh, stderr=subprocess.STDOUT)
    return {'mode': mode, 'hc_seed': h, **evaluate(inp, f'{run}_map.tsv', f'{run}_map.nwk')}


with ThreadPoolExecutor(4) as ex:
    rows = list(ex.map(job, [(m, h) for m in ('base', 'a1') for h in (1, 2)]))
with open(w / 'results.tsv', 'w', newline='') as fh:
    wr = csv.DictWriter(fh, rows[0].keys(), delimiter='\t')
    wr.writeheader()
    wr.writerows(rows)
for r in rows:
    print(r)
