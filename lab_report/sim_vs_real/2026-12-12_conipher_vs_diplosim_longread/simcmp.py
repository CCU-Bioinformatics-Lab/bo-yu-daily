"""simcmp 2026-12-12: O (CONIPHER + naive post-hoc long-read layer) vs N0 (diplosim default) vs N1 (diplosim + opt-in
realism flags) vs real ONT lines.  Plan and fixed definitions: README.md in this folder ("執行細節").

Usage:
  python3 simcmp.py run LINE SEED      # runs O, N0, N1 for one seed -> DATA/sims/LINE/{O,N0,N1}/s<SEED>/, then per-seed stats
  python3 simcmp.py real               # real statistics -> real_stats.tsv (this folder)
  python3 simcmp.py o2 LINE SEED       # exploratory O2 post-hoc layer on the existing O run (README 追加)
  python3 simcmp.py summary            # 90% intervals, in/out, coverage counts -> results.tsv, coverage.tsv (this folder)
"""
import glob, os, subprocess, sys, types
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = Path('/bip8_disk/boyu114/simcmp_20261212_data')
DIPLOSIM = '/bip8_disk/boyu114/pairs_cov_20261212_data/bin/diplosim_main'
CONIPHER_SRC = '/bip8_disk/boyu114/main_work/research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/src'
REAL_PAIRS = '/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/pairs/{}.pairs.tsv.gz'
REAL_SNV = str(DATA / 'real/snv_{}_{}.tsv.gz')   # annotate_real.py output
N_SNV, N_CLONES, TRUNCAL, WIN, MINN, MIN_ALT, AGREE = 20000, 4, 0.8, 30000, 8, 3, 0.9
N1_FLAGS = ['--pair-copy-reads', '--pair-copy-tree', '--pair-read-error', '0.008', '--hp-rho', '0.01']
G9 = ['gain_A', 'gain_B'] * 9 + ['gain_both']
LINES = {
    'H2009': dict(sol='2.39_0.97_0.86', cov=95, den=47, pur=0.97, L=28000, wgd=False, gained=0.387, lost=0.297,
                  gain=G9, loss=['loss_B'] + ['cnloh_B'] * 5),
    'H1437': dict(sol='2.87_1.0_0.83', cov=75, den=26, pur=1.0, L=33000, wgd=False, gained=0.495, lost=0.216,
                  gain=['gain_A', 'gain_B'] * 5 + ['gain_both'] * 2, loss=['cnloh_B']),
    'HCC1954': dict(sol='4.59_0.99_0.91', cov=72, den=7, pur=0.99, L=30000, wgd=True, gained=0.66, lost=0.17,
                    gain=['gain_A', 'gain_B'], loss=['loss_B', 'cnloh_B']),
}
CONIPHER_GENOME = 2867188341  # sum of CONIPHER chr_lengths (conversion.py)


# ---------------------------------------------------------------- simulation
def diplosim(line, seed, arm):
    p = LINES[line]
    d = DATA / 'sims' / line / arm / f's{seed}'
    if (d / 'diplosim.tsv').exists():
        return True
    d.parent.mkdir(parents=True, exist_ok=True)
    cmd = [DIPLOSIM, '--n-clones', str(N_CLONES), '--n-snv', str(N_SNV), '--prop-truncal-snvs', str(TRUNCAL),
           '--coverage', str(p['cov']), '--min-tumour-purity', str(p['pur']), '--max-tumour-purity', str(p['pur']),
           '--prop-pos-gained', str(p['gained']), '--prop-pos-lost', str(p['lost']),
           '--gain-events', ','.join(p['gain']), '--loss-events', ','.join(p['loss']),
           '--cn-contiguous', '--read-length', str(p['L']), '--snvs-per-mb', str(p['den']), '--seed', str(seed), '--out', str(d)]
    if p['wgd']:
        cmd += ['--clonal-wgd', 'true']
    if arm == 'N1':
        cmd += N1_FLAGS
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode:
        (d.parent / f's{seed}.err').write_text(r.stderr)
    return r.returncode == 0


def conipher(line, seed):
    p = LINES[line]
    d = DATA / 'sims' / line / 'O'
    if (d / f's{seed}' / f's{seed}.tsv').exists():
        return True
    sys.path.insert(0, CONIPHER_SRC)
    ip = types.ModuleType('IPython'); ip.display = types.ModuleType('IPython.display'); ip.display.display = lambda *a, **k: None
    sys.modules.setdefault('IPython', ip); sys.modules.setdefault('IPython.display', ip.display)

    class _NoOp:
        def __init__(self, *a, **k): pass
        def __getattr__(self, n): return lambda *a, **k: _NoOp()
    gv = types.ModuleType('graphviz'); gv.Digraph = _NoOp; sys.modules.setdefault('graphviz', gv)
    from simulate import tx_simulation
    d.mkdir(parents=True, exist_ok=True)
    try:
        tx_simulation(f's{seed}', N_CLONES, N_SNV, 1, N_CLONES, N_CLONES, prop_truncal_snvs=TRUNCAL,
                      prop_pos_gained=p['gained'], prop_pos_lost=p['lost'], gain_events=p['gain'], loss_events=p['loss'],
                      clonal_wgd=p['wgd'], coverage=p['cov'], min_tumour_purity=p['pur'] - 1e-4, max_tumour_purity=p['pur'],
                      rs=seed, output_directory=str(d), save_output=True)
    except Exception as e:  # CONIPHER asserts on some draws
        (d / f's{seed}.err').write_text(repr(e))
        return False
    return True


def naive_layer(line, seed, arm='O'):
    """O / O2: per-SNV HP split + pair table from CONIPHER output (the O run), written in diplosim's column names.
    O: ref split by copy ratio c_X/(c_X+c_O), alt all on X (plan).  O2 (README 追加, exploratory): depth on X ~
    Binomial(depth, (t*c_X + 1 - t) / (t*(c_X + c_O) + 2(1 - t))), at least alt; ref_X = depth_X - alt.  Pairs: same for both."""
    p = LINES[line]
    src = DATA / 'sims' / line / 'O' / f's{seed}'
    d = DATA / 'sims' / line / arm / f's{seed}'
    if (d / 'diplosim_pairs.tsv').exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(src / f's{seed}.tsv', sep='\t', index_col=0)
    rng = np.random.default_rng([seed, 20261212])
    n = len(t)
    f = (N_SNV / p['den'] * 1e6) / CONIPHER_GENOME   # shrink the genome to n_snv / density Mb, as --snvs-per-mb does
    t['POS'] = np.maximum(1, np.round(t.POS.values * f)).astype(int)
    hp1 = rng.random(n) < 0.5
    t['ALLELE'] = np.where(hp1, 'A', 'B')
    cx = np.where(hp1, t.CN_A, t.CN_B).astype(float); co = np.where(hp1, t.CN_B, t.CN_A).astype(float)
    alt = t.VAR_COUNT.values.astype(int)
    if arm == 'O':
        pr = np.where(cx + co > 0, cx / np.where(cx + co > 0, cx + co, 1), 0.5)
        refx = rng.binomial(t.REF_COUNT.values.astype(int), pr)
    else:
        tp = p['pur']
        px = (tp * cx + 1 - tp) / (tp * (cx + co) + 2 * (1 - tp))
        px = np.where(np.isfinite(px), px, 0.5)
        depx = np.maximum(rng.binomial(t.DEPTH.values.astype(int), np.clip(px, 0, 1)), alt)
        refx = depx - alt
    refo = t.REF_COUNT.values.astype(int) - refx
    t['HP1_REF'] = np.where(hp1, refx, refo); t['HP2_REF'] = np.where(hp1, refo, refx)
    t['HP1_ALT'] = np.where(hp1, alt, 0); t['HP2_ALT'] = np.where(hp1, 0, alt)
    t.to_csv(d / 'diplosim.tsv', sep='\t', index=False)
    h = alt / np.where(alt + refx > 0, alt + refx, 1)
    w1 = p['pur'] * cx + (1 - p['pur'])
    L = p['L']
    o = t[['CHR', 'POS']].copy(); o['i'] = np.arange(n); o = o.sort_values(['CHR', 'POS'])
    ci, pi, ii = o.CHR.values, o.POS.values, o.i.values
    rows = []
    for a in range(n):
        for b in range(a + 1, n):
            if ci[b] != ci[a] or pi[b] - pi[a] >= L:
                break
            i, j = ii[a], ii[b]
            if hp1[i] != hp1[j]:
                continue
            dist = int(pi[b] - pi[a])
            mean = p['cov'] / 2 * (L - dist) / L * (w1[i] + w1[j]) / 2
            k = rng.poisson(mean)
            ai = rng.random(k) < h[i]; aj = rng.random(k) < h[j]
            rows.append((t.VAR_POS.values[i], t.VAR_POS.values[j], ci[a], pi[a], pi[b], dist, 'HP1' if hp1[i] else 'HP2',
                         int(np.sum(ai & aj)), int(np.sum(ai & ~aj)), int(np.sum(~ai & aj)), int(np.sum(~ai & ~aj))))
    pd.DataFrame(rows, columns=['VAR_POS_I', 'VAR_POS_J', 'CHR', 'POS_I', 'POS_J', 'DIST', 'HAP', 'N11', 'N10', 'N01', 'N00']
                 ).to_csv(d / 'diplosim_pairs.tsv', sep='\t', index=False)


# ---------------------------------------------------------------- statistics
def classify(n11, n10, n01):
    a, b, c = n11 >= 2, n10 >= 2, n01 >= 2
    cl = np.full(len(n11), 'other', dtype=object)
    cl[a & ~b & ~c] = 'cis'; cl[a & (b ^ c)] = 'nested'; cl[~a & b & c] = 'split'; cl[a & b & c] = 'fourg'
    cl[~a & (b ^ c)] = 'one'
    return cl


def snv_stats(ax, rx, ao, ro, au, ru):
    """S1-S3 from per-SNV counts; X = HP with more tagged alt (A1 stats.py filter)."""
    ta = ax + ao
    keep = (ax >= MIN_ALT) & (ax >= AGREE * np.maximum(ta, 1))
    ax, rx, ao, ro, au, ru = (v[keep].astype(float) for v in (ax, rx, ao, ro, au, ru))
    dx, do = ax + rx, ao + ro
    vaf = (ta[keep] + au) / (dx + do + au + ru)
    hv = ax / dx
    sh = dx / (dx + do)
    q = lambda v, x: float(np.quantile(v, x))
    return dict(n_snv=int(keep.sum()), S1_vaf_med=q(vaf, .5), S1_vaf_iqr=q(vaf, .75) - q(vaf, .25),
                S2_hvaf_gt08=float(np.mean(hv > 0.8)), S2_hvaf_med=q(hv, .5),
                S3_share_med=q(sh, .5), S3_share_iqr=q(sh, .75) - q(sh, .25))


def pair_stats(pr, cg_snv):
    """S4/S5 from an annotated pair table with columns N11 N10 N01 N00 c1 c2 state1 state2 dist; cg_snv = per-SNV c groups."""
    pr = pr[(pr.state1 == pr.state2) & (pr.c1 == pr.c2) & (pr.dist <= WIN)].copy()
    pr['N'] = pr.N11 + pr.N10 + pr.N01 + pr.N00
    pr = pr[pr.N >= MINN]
    cg = lambda c: np.where(c >= 3, '3', c.astype(int).astype(str))
    pr['cg'] = cg(pr.c1.values)
    ns = pd.Series(cg(np.asarray(cg_snv))).value_counts()
    out = {}
    for g, lab in (('1', 'c1'), ('2', 'c2'), ('3', 'c3p')):
        x = pr[pr.cg == g]
        out[f'npairs_{lab}'] = len(x)
        ok = len(x) >= 30 and ns.get(g, 0) >= 150
        cl = pd.Series(classify(x.N11.values, x.N10.values, x.N01.values)).value_counts(normalize=True) if ok else None
        out[f'S4_fourg_{lab}'] = float(cl.get('fourg', 0)) if ok else np.nan
        if g == '1':
            for k in ('cis', 'nested', 'split'):
                out[f'S5_{k}_c1'] = float(cl.get(k, 0)) if ok else np.nan
    return out


def sim_stats(line, seed, arm):
    d = DATA / 'sims' / line / arm / f's{seed}'
    t = pd.read_csv(d / 'diplosim.tsv', sep='\t')
    a = t.ALLELE.values == 'A'
    # X = SNV's HP by tagged alt (same rule as real); sims have no untagged reads
    ax_ = np.where(t.HP1_ALT >= t.HP2_ALT, t.HP1_ALT, t.HP2_ALT); rx_ = np.where(t.HP1_ALT >= t.HP2_ALT, t.HP1_REF, t.HP2_REF)
    ao_ = np.where(t.HP1_ALT >= t.HP2_ALT, t.HP2_ALT, t.HP1_ALT); ro_ = np.where(t.HP1_ALT >= t.HP2_ALT, t.HP2_REF, t.HP1_REF)
    z = np.zeros(len(t), dtype=int)
    r = snv_stats(ax_.astype(int), rx_.astype(int), ao_.astype(int), ro_.astype(int), z, z)
    cA, cB = np.round(t.CN_A).astype(int), np.round(t.CN_B).astype(int)
    t['c'] = np.where(a, cA, cB)
    t['state'] = np.maximum(cA, cB).astype(str) + '+' + np.minimum(cA, cB).astype(str)
    t = t[(t.HP1_ALT + t.HP2_ALT) >= 2]
    q = pd.read_csv(d / 'diplosim_pairs.tsv', sep='\t')
    ti = t.set_index('VAR_POS')
    q = q[q.VAR_POS_I.isin(ti.index) & q.VAR_POS_J.isin(ti.index)]
    q['c1'] = ti.c.reindex(q.VAR_POS_I).values; q['c2'] = ti.c.reindex(q.VAR_POS_J).values
    q['state1'] = ti.state.reindex(q.VAR_POS_I).values; q['state2'] = ti.state.reindex(q.VAR_POS_J).values
    q['dist'] = q.DIST
    r.update(pair_stats(q, t.c.values))
    r.update(line=line, arm=arm, seed=seed)
    return r


def real_stats(line):
    p = LINES[line]
    s = pd.read_csv(REAL_SNV.format(line, p['sol']), sep='\t')
    # S1-S3 on all truth SNVs of the 20261210 table that have Wakhan CN (same as annotate output)
    a1, a2 = s.hp1_alt.values, s.hp2_alt.values
    x1 = a1 >= a2
    r = snv_stats(np.where(x1, a1, a2), np.where(x1, s.hp1_ref, s.hp2_ref), np.where(x1, a2, a1), np.where(x1, s.hp2_ref, s.hp1_ref),
                  s.unphased_alt.values, s.unphased_ref.values)
    # S4/S5: explore_1 analyze.py real() rule
    s = s[s.phased_alt >= 2]
    pr = pd.read_csv(REAL_PAIRS.format(line), sep='\t')
    key = s.set_index(['chrom', 'pos'])
    cols = ['state', 'own', 'c_own', 'mnr']
    for k, pc in (('1', 'pos1'), ('2', 'pos2')):
        pr = pr.join(key[cols].rename(columns={c: c + k for c in cols}), on=['chrom', pc], how='inner')
    pr = pr[(pr.state1 == pr.state2) & (pr.own1 == pr.own2)]
    ph = pr[pr.hp == pr.own1]
    un = pr[(pr.hp == 0) & (pr.mnr1 == 0)][['chrom', 'pos1', 'pos2', 'N11', 'N10', 'N01', 'N00']]
    ph = ph.merge(un, on=['chrom', 'pos1', 'pos2'], how='left', suffixes=('', '_u')).fillna(0)
    for c in ('N11', 'N10', 'N01', 'N00'):
        ph[c] = np.where(ph.mnr1 == 0, ph[c] + ph[c + '_u'], ph[c]).astype(int)
    ph['dist'] = ph.pos2 - ph.pos1
    ph['c1'], ph['c2'] = ph.c_own1, ph.c_own2
    s0 = s[s.c_own >= 1]   # c=0 SNVs (Wakhan says own HP absent) excluded from c groups, as they are in sims
    r.update(pair_stats(ph[(ph.c1 >= 1)], s0.c_own.values))
    r.update(line=line, arm='real', seed=0)
    return r


STATS = ['S1_vaf_med', 'S1_vaf_iqr', 'S2_hvaf_gt08', 'S2_hvaf_med', 'S3_share_med', 'S3_share_iqr',
         'S4_fourg_c1', 'S4_fourg_c2', 'S4_fourg_c3p', 'S5_cis_c1', 'S5_nested_c1', 'S5_split_c1']


def summary():
    real = pd.read_csv(HERE / 'real_stats.tsv', sep='\t')
    sim = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(str(DATA / 'stats/*.tsv'))])
    ok = sim[sim.arm.isin(['O', 'N0', 'N1'])].groupby(['line', 'seed']).arm.nunique()
    rows = []
    for line in LINES:
        seeds = sorted(ok[line][ok[line] == 3].index)[:20]
        for arm in ('O', 'O2', 'N0', 'N1'):
            g = sim[(sim.line == line) & (sim.arm == arm) & sim.seed.isin(seeds)]
            for st in STATS:
                v = g[st].dropna().values
                rv = float(real.loc[real.line == line, st].iloc[0])
                if len(v) >= 10:
                    lo, hi = np.quantile(v, .05), np.quantile(v, .95)
                    inn = bool(lo <= rv <= hi)
                else:
                    lo = hi = np.nan; inn = False
                rows.append(dict(line=line, stat=st, arm=arm, real=round(rv, 4), lo=round(lo, 4), hi=round(hi, 4),
                                 sim_med=round(float(np.median(v)), 4) if len(v) else np.nan, n_seeds=len(v), n_used=len(seeds), inside=inn))
    r = pd.DataFrame(rows)
    r.to_csv(HERE / 'results.tsv', sep='\t', index=False)
    cov = r.groupby('arm').inside.agg(['sum', 'count']).reindex(['O', 'O2', 'N0', 'N1'])
    s1 = r[r.stat.str.startswith('S1')].groupby('arm').inside.sum().reindex(['O', 'O2', 'N0', 'N1'])
    cov['S1_inside'] = s1
    cov.to_csv(HERE / 'coverage.tsv', sep='\t')
    pd.set_option('display.width', 200); pd.set_option('display.max_rows', 200)
    print(r.to_string()); print(cov)


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    cmd = sys.argv[1]
    if cmd == 'run':
        line, seed = sys.argv[2], int(sys.argv[3])
        okd = diplosim(line, seed, 'N0') and diplosim(line, seed, 'N1')
        oko = conipher(line, seed)
        if oko:
            naive_layer(line, seed)
        (DATA / 'stats').mkdir(exist_ok=True)
        rows = [sim_stats(line, seed, a) for a, ok in (('O', oko), ('N0', okd), ('N1', okd)) if ok]
        if rows:
            pd.DataFrame(rows).to_csv(DATA / 'stats' / f'{line}_s{seed}.tsv', sep='\t', index=False)
        print(line, seed, 'O' if oko else '-', 'N' if okd else '-')
    elif cmd == 'o2':   # exploratory O2 arm on the existing O runs
        line, seed = sys.argv[2], int(sys.argv[3])
        if (DATA / 'sims' / line / 'O' / f's{seed}' / f's{seed}.tsv').exists():
            naive_layer(line, seed, 'O2')
            pd.DataFrame([sim_stats(line, seed, 'O2')]).to_csv(DATA / 'stats' / f'{line}_s{seed}_O2.tsv', sep='\t', index=False)
            print(line, seed, 'O2')
    elif cmd == 'real':
        pd.DataFrame([real_stats(l) for l in LINES]).to_csv(HERE / 'real_stats.tsv', sep='\t', index=False)
        print(pd.read_csv(HERE / 'real_stats.tsv', sep='\t').T)
    elif cmd == 'summary':
        summary()
