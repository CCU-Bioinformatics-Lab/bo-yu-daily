#!/usr/bin/env python3
"""Paired diplosim trees: one simulated tree per real tumour (input = its N and truncal fraction).

usage: sim_trees.py <tumors.tsv> <out_dir> --bin <diplosim> --seed <s> [--extra "<diplosim args>"] [--jobs 16]
Writes <out_dir>/sim_edges.tsv (dataset,tumor_id,parent,child) and sim_clones.tsv
(dataset,tumor_id,clone_id,ccf,cell_fraction,n_snv,is_trunk). Only the tree, not reads, matters here.
"""
import argparse, csv, os, shlex, shutil, subprocess, sys, tempfile, zlib
from concurrent.futures import ThreadPoolExecutor

def run_one(row, binary, seed, extra, tmproot):
    ds, tid = row['dataset'], row['tumor_id']
    try:
        n = int(round(float(row['N'])))
    except ValueError:
        return None
    if n < 2:
        return None
    tf = row.get('truncal_fraction', '')
    try:
        tf = min(0.95, max(0.05, float(tf)))
    except ValueError:
        tf = 0.5
    nsnv = 1000
    try:
        v = float(row.get('n_snv_total') or 'nan')
        if v == v and v >= 50:
            nsnv = int(min(max(v, 200), 5000))
    except ValueError:
        pass
    s = (zlib.crc32(f'{ds}|{tid}'.encode()) % 1000000) * 10 + seed
    d = tempfile.mkdtemp(dir=tmproot)
    cmd = [binary, '--n-clones', str(n), '--n-snv', str(nsnv), '--prop-truncal-snvs', f'{tf:.4f}',
           '--coverage', '40', '--min-tumour-purity', '1', '--max-tumour-purity', '1',
           '--seed', str(s), '--out', d] + shlex.split(extra)
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        return ('fail', ds, tid, r.stderr.strip()[-200:])
    edges, clones = [], {}
    with open(os.path.join(d, 'diplosim_treeedges.tsv')) as f:
        rd = csv.DictReader(f, delimiter='\t')
        for e in rd:
            p, c = e['Parent'], e['Child']
            if e['Truncal'] == 'Yes':
                p = 'root'; trunk = c
            edges.append((p, c))
            clones[c] = {'n_snv': int(e['SNVs'])}
    props = {}
    with open(os.path.join(d, 'diplosim_cloneprops.tsv')) as f:
        for e in csv.DictReader(f, delimiter='\t'):
            if e['Is_Normal'] == 'No':
                props[e['Clone']] = float(e['Proportion'])
    kids = {}
    for p, c in edges:
        kids.setdefault(p, []).append(c)
    def sub(c):
        return props.get(c, 0.0) + sum(sub(k) for k in kids.get(c, []))
    tot = sum(props.values()) or 1.0
    out_c = []
    for c in clones:
        out_c.append((c, sub(c) / tot, props.get(c, 0.0) / tot, clones[c]['n_snv'], int(c == trunk)))
    shutil.rmtree(d)
    return ('ok', ds, tid, edges, out_c)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('tumors'); ap.add_argument('out')
    ap.add_argument('--bin', required=True); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--extra', default=''); ap.add_argument('--jobs', type=int, default=16)
    ap.add_argument('--offsets', default='0,1,2,3,5'); ap.add_argument('--datasets', default='')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tmproot = os.path.join(a.out, 'work'); os.makedirs(tmproot, exist_ok=True)
    rows0 = list(csv.DictReader(open(a.tumors), delimiter='\t'))
    if a.datasets:
        keep = set(a.datasets.split(','))
        rows0 = [r for r in rows0 if r['dataset'] in keep and r.get('pass_filter', '1') == '1']
    rows = []
    for r in rows0:
        try:
            n = int(round(float(r['N'])))
        except ValueError:
            continue
        for off in [int(x) for x in a.offsets.split(',')]:
            rr = dict(r); rr['N'] = str(n + off); rr['tumor_id'] = f"{r['tumor_id']}|+{off}"
            rows.append(rr)
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda r: run_one(r, a.bin, a.seed, a.extra, tmproot), rows))
    nf = 0
    with open(os.path.join(a.out, 'sim_edges.tsv'), 'w') as fe, open(os.path.join(a.out, 'sim_clones.tsv'), 'w') as fc:
        fe.write('dataset\ttumor_id\tparent\tchild\n')
        fc.write('dataset\ttumor_id\tclone_id\tccf\tcell_fraction\tn_snv\tis_trunk\n')
        for r in res:
            if r is None:
                continue
            if r[0] == 'fail':
                nf += 1; print('FAIL', *r[1:], file=sys.stderr); continue
            _, ds, tid, edges, cl = r
            for p, c in edges:
                fe.write(f'{ds}\t{tid}\t{p}\t{c}\n')
            for c, ccf, cf, ns, it in cl:
                fc.write(f'{ds}\t{tid}\t{c}\t{ccf:.5f}\t{cf:.5f}\t{ns}\t{it}\n')
    shutil.rmtree(tmproot, ignore_errors=True)
    print(f'done rows={len(rows)} fail={nf}', file=sys.stderr)

if __name__ == '__main__':
    main()
