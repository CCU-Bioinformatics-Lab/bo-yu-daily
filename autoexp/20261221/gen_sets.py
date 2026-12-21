"""Make the 10-tree evaluation sets (PROTOCOL 資料). Each tree's parameters come from its own seed; reads are drawn 3 times (r0-r2).
usage: python3 gen_sets.py <set> [<set> ...]    sets: D1 D2 D3 H1 H2 H3 G
writes <DATA>/sets/<set>/s<seed>/r<r>/in (haploclone input + truth) and appends rows to autoexp/20261221/sets/<set>.tsv"""
import csv, os, random, subprocess, sys, collections, shutil
DATA = '/bip8_disk/boyu114/autoexp_20261221_data'
SIM = f'{DATA}/bin/diplosim_rs'
CONV = '/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py'
OUT = os.path.dirname(os.path.abspath(__file__)) + '/sets'
BASE = {'D1': 210000, 'D2': 220000, 'D3': 230000, 'H1': 240000, 'H2': 250000, 'H3': 260000, 'G': 270000}
GAP, MINSNV = 0.10, 20

def params(seed):
    g = random.Random(seed)
    p = dict(n_clones=g.randint(3, 6), topology=g.choice(['conipher', 'recursive']), clone_alpha=round(g.uniform(0.5, 2), 3),
             n_snv=g.randint(500, 2000), snvs_per_mb=round(g.uniform(5, 10), 3), purity=round(g.uniform(0.3, 1.0), 3),
             coverage=g.randint(30, 60), read_length=g.randint(10, 30) * 1000, gained=round(g.uniform(0, 0.5), 3), lost=round(g.uniform(0, 0.3), 3),
             gained_truncal=round(g.uniform(0.3, 1), 3), lost_truncal=round(g.uniform(0.3, 1), 3), wgd=g.random() < 0.2, platform=g.choice(['ont', 'hifi']))
    return p

def cmd(seed, r, p, out):
    c = [SIM, '--n-clones', p['n_clones'], '--n-snv', p['n_snv'], '--seed', seed, '--read-seed', seed * 10 + r, '--topology', p['topology'],
         '--clone-alpha', p['clone_alpha'], '--snvs-per-mb', p['snvs_per_mb'], '--min-tumour-purity', p['purity'], '--max-tumour-purity', p['purity'],
         '--coverage', p['coverage'], '--read-length', p['read_length'], '--prop-pos-gained', p['gained'], '--prop-pos-lost', p['lost'],
         '--prop-gained-truncal', p['gained_truncal'], '--prop-lost-truncal', p['lost_truncal'], '--clonal-wgd', str(p['wgd']).lower(), '--read-patterns']
    if p['platform'] == 'ont':  # realistic ONT noise of autoexp 20261218 (M2b), with the ont artefact SNVs left on
        c += ['--noise-profile', 'ont', '--read-alt-to-ref', 0.014, '--read-ref-to-alt', 0.003, '--bad-read-frac', 0.07, '--bad-read-alt-to-ref', 0.20,
              '--bad-read-ref-to-alt', 0.05, '--drop-bad-reads', '--site-error-disp', 2, '--site-error-outlier-frac', 0.013, '--depth-disp', 0.2]
    else:  # PacBio HiFi: HG008 base errors, no artefact SNVs
        c += ['--read-alt-to-ref', 0.004, '--read-ref-to-alt', 0.0016, '--bad-read-frac', 0.000001, '--bad-read-alt-to-ref', 0, '--bad-read-ref-to-alt', 0,
              '--depth-disp', 0.1]
    return [str(x) for x in c] + ['--out', out]

def simulate(seed, r, p, W):
    os.makedirs(W + '/work', exist_ok=True)
    with open(W + '/work/sim.log', 'w') as f:
        if subprocess.run(cmd(seed, r, p, W + '/work/sim'), stdout=f, stderr=f).returncode: return False
        if subprocess.run(['python3', '-I', CONV, W + '/work/sim', W + '/in'], stdout=f, stderr=f).returncode: return False
    return True

def close_pairs(W):
    t = list(csv.DictReader(open(W + '/in/truth_tree.tsv'), delimiter='\t'))
    par = {x['clone']: x['parent'] for x in t}; ccf = {x['clone']: float(x['true_ccf']) for x in t}
    seen = collections.Counter(x['clone'] for x in csv.DictReader(open(W + '/in/truth.tsv'), delimiter='\t'))
    def anc(a, b):
        while b in par:
            b = par[b]
            if b == a: return True
        return False
    cl = [c for c in par if par[c] != 'root' and seen[c] >= MINSNV]
    out = []
    for i, a in enumerate(cl):
        for b in cl[i + 1:]:
            if abs(ccf[a] - ccf[b]) < GAP: out.append(('line' if anc(a, b) or anc(b, a) else 'sib', a, b, ccf[a], ccf[b], seen[a], seen[b]))
    return out

def main(sets):
    os.makedirs(OUT, exist_ok=True)
    for S in sets:
        need = {'line': 7, 'sib': 3} if S != 'G' else {'none': 10}
        rows, seed = [], BASE[S]
        while any(v > 0 for v in need.values()):
            seed += 1; p = params(seed); W = f'{DATA}/sets/{S}/s{seed}/r0'
            if not simulate(seed, 0, p, W): shutil.rmtree(f'{DATA}/sets/{S}/s{seed}', ignore_errors=True); continue
            cp = close_pairs(W)
            kind = 'none' if not cp else ('line' if any(c[0] == 'line' for c in cp) else 'sib')
            if S == 'G':  # guard set: no pair of clones (trunk included) closer than GAP
                tt = [float(x['true_ccf']) for x in csv.DictReader(open(W + '/in/truth_tree.tsv'), delimiter='\t')]
                if any(abs(a - b) < GAP for i, a in enumerate(tt) for b in tt[i + 1:]): kind = 'skip'
            if need.get(kind, 0) <= 0: shutil.rmtree(f'{DATA}/sets/{S}/s{seed}', ignore_errors=True); continue
            need[kind] -= 1
            for r in (1, 2): simulate(seed, r, p, f'{DATA}/sets/{S}/s{seed}/r{r}')
            best = min(cp, key=lambda c: abs(c[3] - c[4])) if cp else ('', '', '', '', '', '', '')
            rows.append(dict(set=S, seed=seed, kind=kind, pair=f'{best[1]}/{best[2]}', ccf=f'{best[3]}/{best[4]}', nsnv=f'{best[5]}/{best[6]}', **p))
        with open(f'{OUT}/{S}.tsv', 'w') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
        print(S, 'last seed', seed, 'kept', len(rows))

if __name__ == '__main__': main(sys.argv[1:])
