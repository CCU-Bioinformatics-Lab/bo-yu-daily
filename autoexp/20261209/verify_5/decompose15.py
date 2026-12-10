# 每棵樹：auto vs gated 的 detect_ok/compat_ok，依閘門開/關分開；並模擬門檻 0.9
import sys, re, os, csv
B = 'autoexp/20261209'
def sc(path):
    return {r['seed']: r for r in csv.DictReader(open(path), delimiter='\t')}
def high(log, thr):
    m = re.search(r'haplotype VAF \[([^\]]*)\]', open(log).read()); return sum(float(x) > thr for x in m.group(1).split(','))
pairs = [(f'run_try15c_auto_{g}', f'run_try15c_gated_{g}') for g in ['leak_r0.006_c3','leak_r0.006_c5','leak_r0.012_c3','leak_r0.012_c5','clean2_c3','clean2_c5']]
pairs += [(a, f'run_try15_{b}') for a, b in [('run_guard_cn_HG008_c3','cnHG'),('run_guard_cn_HCC1395_c3','cnHCC'),('run_guard_hold3','hold3'),('run_guard_work5_hold','w5'),('run_base_ceil_c3','subc3'),('run_base_ceil_c5','subc5'),('run_try12_r0.006_auto_c3','l06c3'),('run_try12_r0.006_auto_c5','l06c5'),('run_try12_r0.012_auto_c3','l12c3'),('run_try12_r0.012_auto_c5','l12c5'),('run_try11_r0.006_auto_c3','h06c3'),('run_try11_r0.006_auto_c5','h06c5')]]
print('group\tdet_auto\tdet_gated\td_det_gateON\td_det_gateOFF\td_comp_ON\td_comp_OFF\tstage1_vs_auto_identical_in_gateOFF')
for a, g in pairs:
    A, G = sc(f'{B}/{a}/score.tsv'), sc(f'{B}/{g}/score.tsv')
    on = {s: high(f'{B}/{g}/stage1/r_s{s}.log', 0.85) >= 2 for s in G}
    dd = {True: [0, 0], False: [0, 0]}; ident = 0; noff = 0
    for s in G:
        dd[on[s]][0] += int(G[s]['detect_ok']) - int(A[s]['detect_ok'])
        dd[on[s]][1] += int(G[s]['compat_ok']) - int(A[s]['compat_ok'])
        if not on[s]:
            noff += 1
            ident += open(f'{B}/{g}/stage1/r_s{s}.precluster.tsv').read() == open(f'{B}/{a}/clusters_s{s}.tsv').read()
    print(f"{g}\t{sum(int(r['detect_ok']) for r in A.values())}\t{sum(int(r['detect_ok']) for r in G.values())}\t{dd[True][0]}\t{dd[False][0]}\t{dd[True][1]}\t{dd[False][1]}\t{ident}/{noff}")
