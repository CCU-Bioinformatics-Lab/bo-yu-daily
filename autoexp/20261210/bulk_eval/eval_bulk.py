#!/usr/bin/env python3
"""Score simulated bulk vs one real line (PROTOCOL (B)).

usage: eval_bulk.py <line> <real_table> <sim_dir_seed1> [<sim_dir_seed2> ...]
Each sim dir holds diplosim.tsv. Prints one TSV row per seed and the mean:
line, seed, B1_ks (trunk hVAF, balanced, hVAF>0.6), B2_ks (all hVAF balanced), leak_real, leak_sim,
eq1_real, eq1_sim, purity_real, purity_sim, hpdepth_real, hpdepth_sim.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats


def main():
    line, real = sys.argv[1], sys.argv[2]
    tmin = float(os.environ.get('TRUNK_MIN', '0.6'))
    R = stats.summarize(stats.read_real(real), tmin)
    vals = []
    for d in sys.argv[3:]:
        S = stats.summarize(stats.read_sim(os.path.join(d, 'diplosim.tsv')), tmin)
        v = (stats.ks(R['trunk_hvaf'], S['trunk_hvaf']), stats.ks(R['all_hvaf'], S['all_hvaf']),
             R['leak'], S['leak'], R['frac_eq1'], S['frac_eq1'], R['alt_purity'], S['alt_purity'],
             R['hp_depth_med'], S['hp_depth_med'])
        vals.append(v)
        print(line, os.path.basename(d.rstrip('/')), *[f'{x:.4f}' if isinstance(x, float) else x for x in v], sep='\t')
    m = [sum(v[i] for v in vals) / len(vals) for i in range(len(vals[0]))]
    print(line, 'mean', *[f'{x:.4f}' for x in m], sep='\t')


if __name__ == '__main__':
    main()
