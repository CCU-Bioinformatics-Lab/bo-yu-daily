"""A1 (2026-12-07): run diplosim and CONIPHER tx_simulation with one shared CN parameter set.

Shared CN set = mean of the three cell lines' genome fractions (see README "CN 參數"):
  prop_pos_lost 0.458, prop_pos_gained 0.315, loss_events loss_B:cnloh_B = 2:3, gain_events default,
  truncal CNA only, no WGD, no second CNA (CONIPHER has no prop_pos_second_cna).
Fixed simulation settings (memory fixed-sim-params): 3 clones, 1000 SNVs, purity 1.0, depth 40.
Usage (repo root): python3 -I lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/run_sims.py OUT_DIR [N_SEEDS]
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
DIPLOSIM = ROOT / 'diplosim/target/release/diplosim'
CONIPHER_SRC = ROOT / 'research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/src'

CN = dict(prop_pos_gained=0.315, prop_pos_lost=0.458,
          gain_events=['gain_A', 'gain_B', 'gain_both'],
          loss_events=['loss_B', 'loss_B', 'cnloh_B', 'cnloh_B', 'cnloh_B'])
N_CLONES, N_SNV, COV = 3, 1000, 40


def run_diplosim(out, seed):
    d = out / 'diplosim' / f's{seed}'
    if (d / 'diplosim.tsv').exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    cmd = [str(DIPLOSIM), '--n-clones', str(N_CLONES), '--n-snv', str(N_SNV), '--coverage', str(COV),
           '--min-tumour-purity', '1', '--max-tumour-purity', '1',
           '--prop-pos-gained', str(CN['prop_pos_gained']), '--prop-pos-lost', str(CN['prop_pos_lost']),
           '--gain-events', ','.join(CN['gain_events']), '--loss-events', ','.join(CN['loss_events']),
           '--seed', str(seed), '--out', str(d)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def run_conipher(out, seed):
    sys.path.insert(0, str(CONIPHER_SRC))
    import types
    if 'IPython' not in sys.modules:  # simulate.py imports IPython.display only for notebook display
        ip = types.ModuleType('IPython')
        ip.display = types.ModuleType('IPython.display')
        ip.display.display = lambda *a, **k: None
        sys.modules['IPython'], sys.modules['IPython.display'] = ip, ip.display
    if 'graphviz' not in sys.modules:  # simulio.py draws the tree PNG only; no effect on the data

        class _NoOp:
            def __init__(self, *a, **k):
                pass

            def __getattr__(self, name):
                return lambda *a, **k: _NoOp()

        gv = types.ModuleType('graphviz')
        gv.Digraph = _NoOp
        sys.modules['graphviz'] = gv
    from simulate import tx_simulation  # noqa: E402
    d = out / 'conipher'
    if (d / f's{seed}' / f's{seed}.tsv').exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    tx_simulation(f's{seed}', N_CLONES, N_SNV, 1, N_CLONES, N_CLONES,
                  prop_pos_gained=CN['prop_pos_gained'], prop_pos_lost=CN['prop_pos_lost'],
                  gain_events=CN['gain_events'], loss_events=CN['loss_events'],
                  coverage=COV, min_tumour_purity=0.9999, max_tumour_purity=1.0, rs=seed,
                  output_directory=str(d), save_output=True)


if __name__ == '__main__':
    out = Path(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    for seed in range(1, n + 1):
        run_diplosim(out, seed)
        try:
            run_conipher(out, seed)
        except Exception as e:  # CONIPHER asserts on some draws; record and move on
            print(f'conipher seed {seed} failed: {e!r}')
    print('done', n)
