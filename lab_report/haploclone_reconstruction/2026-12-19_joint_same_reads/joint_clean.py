"""HP + read-pair joint clustering (autoexp/20261218/real11/m6c.py, unchanged) for data WITHOUT read errors: every error rate 1e-4 instead of the
HG008-calibrated ones. NOPAIR=1 drops the pair table (same model, HP counts only). usage: [NOPAIR=1] python3 joint_clean.py <W>
-> W/kpath_joint.tsv or W/kpath_joint_nopair.tsv. Fixed before running: level 1%, rates 1e-4, no tuning."""
import os, sys, re
R = '/bip8_disk/boyu114/main_work/autoexp/20261218/real11/m6c.py'
os.environ['M6_PAR'] = '0.0001 0.01 0.000001 0.4'
s = open(R).read(); n = s.count('0.003')
s = s.replace('A.E = 0.003', 'A.E = 0.0001').replace('ER = 0.003', 'ER = 0.0001'); tag = 'kpath_joint_nopair.tsv' if os.environ.get('NOPAIR') else 'kpath_joint.tsv'
a = "ids, a, n, pairs = A.load(W)"; assert s.count(a) == 1 and s.count('/kpath6c.tsv') >= 1
if os.environ.get('NOPAIR'): s = s.replace(a, a + "; pairs = [(0, 1, 0, 0, 0, 0)]")
else: s = s.replace(a, a + "; pairs = [p for p in pairs if sum(p[2:]) > 0]")
s = s.replace("W + '/kpath6c.tsv'", f"W + '/{tag}'")
exec(compile(s, 'm6c_clean', 'exec'))
