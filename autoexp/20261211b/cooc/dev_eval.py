#!/usr/bin/env python3
"""Dev-only quick scorer (tuning seeds only): run a clusterer command on every in/in<s> of cfg dirs, score k_pre vs k_detect,
trunk split, and 'pure found' subclones on the cluster labels themselves (no haploclone tree).
usage: dev_eval.py <tag> <cmd template with {in} {out}> <cfg dir> [<cfg dir> ...]   (cluster files go to <cfg>/dev_<tag>/)"""
import sys, os, csv, collections, subprocess, glob
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '/bip8_disk/boyu114/main_work/autoexp/20261208b')
from score_clusters import score
tag, cmd, cfgs = sys.argv[1], sys.argv[2], sys.argv[3:]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
jobs = []
for W in cfgs:
    os.makedirs(f'{W}/dev_{tag}', exist_ok=True)
    for I in sorted(glob.glob(f'{W}/in/in*')):
        s = int(I.split('in')[-1]); out = f'{W}/dev_{tag}/clusters_s{s}.tsv'
        if not os.path.exists(out): jobs.append(cmd.format(**{'in': I, 'out': out}))
with ThreadPoolExecutor(int(os.environ.get('PAR', 10))) as ex:
    list(ex.map(lambda c: subprocess.run(c, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL), jobs))
print('cfg\tn3\tdetect3\tover3\tunder3\tsplit3\tpure3/n3\tn5\tdetect5\tover5\tunder5\tsplit5\tpure5/n5')
for W in cfgs:
    T = {3: collections.Counter(), 5: collections.Counter()}
    for f in sorted(glob.glob(f'{W}/dev_{tag}/clusters_s*.tsv')):
        s = int(f.split('_s')[-1][:-4]); n = 3 if (s % 100) <= 10 else 5
        r = score(f'{W}/in', f'{W}/dev_{tag}', s)
        tt = tsv(f'{W}/in/in{s}/truth_tree.tsv'); trunk = [x['clone'] for x in tt if x['parent'] == 'root'][0]
        tc = {x['mutation_id']: x['clone'] for x in tsv(f'{W}/in/in{s}/truth.tsv')}
        cl = {x['mutation_id']: x['cluster_id'] for x in tsv(f)}
        cnt = sorted(collections.Counter(cl[m] for m in cl if tc.get(m) == trunk).values(), reverse=True)
        by = collections.defaultdict(collections.Counter)
        for m, c in tc.items():
            if m in cl: by[c][cl[m]] += 1
        size = collections.Counter(cl.values()); maj = {c: v.most_common(1)[0][0] for c, v in by.items()}; own = collections.Counter(maj.values())
        pure = sum(1 for c, v in by.items() if c != trunk and v[maj[c]] / sum(v.values()) >= 0.5 and own[maj[c]] == 1 and v[maj[c]] / size[maj[c]] >= 0.7)
        C = T[n]; C['n'] += 1; C['detect'] += r['detect_ok']; C['over'] += r['k_pre'] > r['k_detect']; C['under'] += r['k_pre'] < r['k_detect']
        C['split'] += int(len(cnt) >= 2 and cnt[1] >= 20); C['pure'] += pure; C['nsub'] += len(by) - 1
    print('\t'.join([os.path.basename(W)] + [str(x) for n in (3, 5) for x in (T[n]['n'], T[n]['detect'], T[n]['over'], T[n]['under'], T[n]['split'], f"{T[n]['pure']}/{T[n]['nsub']}")]))
