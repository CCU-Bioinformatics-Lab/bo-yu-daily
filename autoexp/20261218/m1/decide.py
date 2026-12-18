"""K from kpath.tsv at a fixed level: usage python3 decide.py <alpha> <arm> <set...>  -> W/k_<arm>.txt"""
import sys, glob
al = float(sys.argv[1])
for s in sys.argv[3:]:
    for W in glob.glob(f'/bip8_disk/boyu114/autoexp_20261218_data/sets/{s}/s*'):
        try: P = [l.split('\t') for l in open(W + '/kpath.tsv')]
        except FileNotFoundError: continue
        k = 1
        for p in P:
            if float(p[3]) > al: break
            k = int(p[0]) + 1
        open(f'{W}/k_{sys.argv[2]}.txt', 'w').write(f'{k}\n')
