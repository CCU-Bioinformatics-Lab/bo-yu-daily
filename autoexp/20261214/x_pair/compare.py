"""x_pair (autoexp 20261214): real HG008 (ONT, PacBio) vs diplosim ontbad -- per-SNV own-HP counts (data_hp.tsv) and
same-read pair tables (pairs.tsv). Read-only on inputs. Prints tables (markdown) to stdout.
Real ONT: SNVs = hg008_haploclone/c4/data_hp.tsv (= 11-13 input + segment), pairs = c4/pairs.tsv (HP-restricted reads),
          truth layer = hg008_haploclone/input/labels.tsv (single-cell layers; 'truncal' = trunk).
Real PB : input/data_hp.tsv + x_pair/pb_pairs_hp.tsv (recount_pairs_pb.py rerun, same HP rule).
Sim     : tune/ontbad/s3001..s3120/in/{data_hp,pairs,truth}.tsv; truncal = truth clone whose true_ccf == 1.0.
usage: python3 compare.py [--pb PB_PAIRS.tsv]"""
import csv, sys, glob, math, statistics as st, collections as co, argparse

ap = argparse.ArgumentParser(); ap.add_argument('--pb', default='/bip8_disk/boyu114/autoexp_20261214_data/x_pair/pb_pairs_hp.tsv')
ap.add_argument('--simroot', default='/bip8_disk/boyu114/autoexp_20261214_data/tune/ontbad')
A = ap.parse_args()


def rd(p): return list(csv.DictReader(open(p), delimiter='\t'))


def own(r):
    h = r['snv_hp']
    if h == 'HP1': return int(r['ref_hp1']), int(r['alt_hp1']), int(r['ref_hp2']), int(r['alt_hp2'])
    if h == 'HP2': return int(r['ref_hp2']), int(r['alt_hp2']), int(r['ref_hp1']), int(r['alt_hp1'])
    return None


def load_real(dhp, pairs, labels):
    D = {r['mutation_id']: r for r in rd(dhp)}
    lab = {r['mutation_id']: r['layer'] for r in rd(labels)} if labels else {}
    P = rd(pairs)
    return [dict(D=D, P=P, trunc={m for m in D if lab.get(m) == 'truncal'}, lab=lab, name='real')]


def load_sim(root):
    out = []
    for d in sorted(glob.glob(f'{root}/s3*/in')):
        D = {r['mutation_id']: r for r in rd(f'{d}/data_hp.tsv')}
        T = {r['mutation_id']: r for r in rd(f'{d}/truth.tsv')}
        trunc = {m for m, r in T.items() if float(r['true_ccf']) >= 0.999}
        out.append(dict(D=D, P=rd(f'{d}/pairs.tsv'), trunc=trunc, lab={}, name=d))
    return out


def q(v, ps=(0.1, 0.25, 0.5, 0.75, 0.9)):
    v = sorted(v)
    return '/'.join(f'{v[min(len(v) - 1, int(p * len(v)))]:g}' for p in ps) if v else '-'


def dist(m1, m2):
    try:
        c1, p1 = m1.rsplit('_', 3)[:2]; c2, p2 = m2.rsplit('_', 3)[:2]
        return abs(int(p1) - int(p2)) if c1 == c2 else None
    except Exception:
        return None


def summarize(sets, truncal_rule):
    """truncal_rule: 'truth' or 'vaf' (own-HP VAF > 0.9 and own depth >= 10)."""
    S = co.Counter(); ntot = []; dists = []; vafs = []; disp_num = 0.0; n_trunc_snv = 0; owndep = []
    tt = co.Counter(); tt_pairs = 0; tt_any_err = 0; snv_ref = {}; exp00 = 0.0; consist = []; over = 0; pairs_chk = 0
    snv_inpair = 0; nsnv = 0; wrong_hp_alt = 0; wrong_hp_tot = 0; unph = co.Counter(); tt_ntot = []; persnv_err = []
    for s in sets:
        D = s['D']
        okhp = {m: own(r) for m, r in D.items() if own(r)}
        nsnv += len(okhp)
        if truncal_rule == 'truth': T = {m for m in s['trunc'] if m in okhp}
        else: T = {m for m, o in okhp.items() if o[0] + o[1] >= 10 and o[1] / (o[0] + o[1]) > 0.9}
        for m, (rf, al, rfo, alo) in okhp.items():
            owndep.append(rf + al); wrong_hp_alt += alo; wrong_hp_tot += rfo + alo
            unph['ref'] += int(D[m]['ref_unphased']); unph['alt'] += int(D[m]['alt_unphased']); unph['ph'] += rf + al + rfo + alo
        for m in T:
            rf, al, _, _ = okhp[m]
            if rf + al == 0: continue
            vafs.append((al, rf + al)); snv_ref[m] = rf / (rf + al)
        sumspan = co.Counter(); inpair = set()
        for p in s['P']:
            i, j = p['mutation_i'], p['mutation_j']
            n = [int(p[k]) for k in ('n11', 'n10', 'n01', 'n00')]; t = sum(n)
            if t == 0: continue
            S['pairs'] += 1; ntot.append(t); inpair |= {i, j}
            S['both_disc'] += n[1] > 0 and n[2] > 0; S['n11_0'] += n[0] == 0; S['any00'] += n[3] > 0
            S['pure11'] += n[0] == t; S['some10or01'] += (n[1] + n[2]) > 0
            dd = dist(i, j)
            if dd is not None: dists.append(dd)
            sumspan[i] += t; sumspan[j] += t
            for m in (i, j):
                if m in okhp:
                    pairs_chk += 1; dep = okhp[m][0] + okhp[m][1]; over += t > dep
            if i in T and j in T:
                tt_pairs += 1; tt_ntot.append(t)
                for k, v in zip(('11', '10', '01', '00'), n): tt[k] += v
                tt_any_err += t > n[0]
                if i in snv_ref and j in snv_ref:
                    ri, rj = snv_ref[i], snv_ref[j]
                    exp00 += t * ri * rj
                    tt['exp10'] += t * (1 - ri) * rj; tt['exp01'] += t * ri * (1 - rj)
        snv_inpair += len(inpair & set(okhp))
        for m in inpair & set(okhp):
            dep = okhp[m][0] + okhp[m][1]
            if dep: consist.append(sumspan[m] / dep)
    # overdispersion: pooled p, dispersion stat = sum (x - n p)^2 / (n p (1-p)) / (N-1)
    A_ = sum(a for a, n in vafs); N_ = sum(n for a, n in vafs); p = A_ / N_ if N_ else float('nan')
    disp = sum((a - n * p) ** 2 / (n * p * (1 - p)) for a, n in vafs) / (len(vafs) - 1) if vafs and 0 < p < 1 else float('nan')
    vv = [a / n for a, n in vafs]
    tt_reads = tt['11'] + tt['10'] + tt['01'] + tt['00']
    return dict(nsets=len(sets), nsnv=nsnv, pairs=S['pairs'], pairs_per_snv=S['pairs'] / nsnv if nsnv else 0,
                frac_snv_inpair=snv_inpair / nsnv if nsnv else 0, ntot_q=q(ntot), dist_q=q(dists) if dists else '-',
                frac_both_disc=S['both_disc'] / S['pairs'], frac_n11_0=S['n11_0'] / S['pairs'], frac_any00=S['any00'] / S['pairs'],
                frac_pure11=S['pure11'] / S['pairs'],
                owndep_mean=st.mean(owndep), owndep_var_over_mean=st.pvariance(owndep) / st.mean(owndep), owndep_q=q(owndep),
                wrong_hp_alt_frac=wrong_hp_alt / wrong_hp_tot if wrong_hp_tot else 0,
                unphased_frac=(unph['ref'] + unph['alt']) / (unph['ref'] + unph['alt'] + unph['ph']),
                n_trunc=len(vafs), trunc_refrate=1 - p, trunc_vaf_mean=st.mean(vv) if vv else float('nan'),
                trunc_vaf_sd=st.pstdev(vv) if vv else float('nan'), trunc_disp=disp,
                trunc_frac_ge1ref=sum(a < n for a, n in vafs) / len(vafs) if vafs else float('nan'),
                trunc_frac_ref_ge10pct=sum((n - a) / n >= 0.1 for a, n in vafs) / len(vafs) if vafs else float('nan'),
                tt_pairs=tt_pairs, tt_reads=tt_reads, tt_ntot_q=q(tt_ntot),
                tt_err_per_read=(tt_reads - tt['11']) / tt_reads if tt_reads else float('nan'),
                tt_10=tt['10'] / tt_reads if tt_reads else 0, tt_01=tt['01'] / tt_reads if tt_reads else 0,
                tt_00=tt['00'] / tt_reads if tt_reads else 0, tt_exp00=exp00 / tt_reads if tt_reads else 0,
                tt_exp_disc=(tt['exp10'] + tt['exp01']) / tt_reads if tt_reads else 0,
                tt_frac_pairs_with_err=tt_any_err / tt_pairs if tt_pairs else 0,
                consist_q=q([round(c, 2) for c in consist]), frac_pair_ntot_gt_dep=over / pairs_chk if pairs_chk else 0)


def main():
    B = '/bip8_disk/boyu114/hg008_haploclone'
    groups = [('real ONT', load_real(f'{B}/c4/data_hp.tsv', f'{B}/c4/pairs.tsv', f'{B}/input/labels.tsv'))]
    try:
        groups.append(('real PacBio', load_real('/bip8_disk/boyu114/hg008_haploclone_pacbio/input/data_hp.tsv', A.pb,
                                                f'{B}_pacbio/input/labels.tsv')))
    except FileNotFoundError as e:
        print('# PacBio skipped:', e)
    sim = load_sim(A.simroot)
    groups.append(('sim ontbad (120)', sim))
    for rule in ('truth', 'vaf'):
        rows = [(n, summarize(g, rule)) for n, g in groups]
        keys = list(rows[0][1])
        print(f'\n## truncal rule = {rule}\n')
        print('| metric | ' + ' | '.join(n for n, _ in rows) + ' |'); print('|---' * (len(rows) + 1) + '|')
        for k in keys:
            print(f'| {k} | ' + ' | '.join(f'{r[k]:.4g}' if isinstance(r[k], float) else str(r[k]) for _, r in rows) + ' |')


if __name__ == '__main__':
    main()
