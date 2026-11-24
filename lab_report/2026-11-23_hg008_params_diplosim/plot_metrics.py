"""One row per metric: 200 simulations (grey dots + 5-95% band) vs HG008 (red line). Reads per_sim.tsv, ks_null.tsv,
summary.tsv. Usage: python3 plot_metrics.py OUT_DIR  -> OUT_DIR/metrics_summary.png"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

font_manager.fontManager.addfont('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
plt.rcParams['font.family'] = 'Noto Sans CJK JP'

out = Path(sys.argv[1])
sims = list(csv.DictReader(open(out / 'per_sim.tsv'), delimiter='\t'))
null = [float(r['ks']) for r in csv.DictReader(open(out / 'ks_null.tsv'), delimiter='\t')]
summ = {r['metric']: r for r in csv.DictReader(open(out / 'summary.tsv'), delimiter='\t')}

ROWS = [  # key, label, sim values, hg008 value, kind, number format
    ('vaf_median', 'VAF 中位數', None, None, '判定', '{:.3f}'),
    ('peak_sd', '主峰寬度（VAF 0.3–0.7 的 SD）', None, None, '判定', '{:.3f}'),
    ('low_vaf', 'VAF < 0.2 的比例', None, None, '判定', '{:.2%}'),
    ('depth_vmr', '深度 VMR', None, None, '判定', '{:.2f}'),
    ('ks', 'KS 距離（灰：模擬對模擬；紅：HG008 對模擬中位數）', null, None, '判定', '{:.3f}'),
    ('n_clones', '真值樹 clone 數', None, 4.0, '健全檢查', '{:.0f}'),
    ('depth_mean', '平均深度', None, None, '健全檢查', '{:.1f}'),
    ('hp2_share', 'SNV 在 HP2 的比例', None, None, '健全檢查', '{:.2f}'),
]

fig, axes = plt.subplots(len(ROWS), 1, figsize=(10, 1.25 * len(ROWS) + 1.2))
rng = np.random.default_rng(0)
for ax, (k, lab, vals, hg, kind, fmt) in zip(axes, ROWS):
    v = np.array(vals if vals is not None else [float(r[k]) for r in sims])
    h = hg if hg is not None else float(summ[k]['hg008'])
    p5, p50, p95 = np.percentile(v, [5, 50, 95])
    verdict = summ[k]['verdict']
    ax.axvspan(p5, p95, color='#D5DAE0', zorder=0)
    ax.scatter(v, rng.uniform(-0.3, 0.3, len(v)), s=6, color='#6B7480', alpha=0.6, zorder=2)
    ax.axvline(p50, color='#6B7480', lw=1, zorder=1)
    ax.axvline(h, color='#D23A2E', lw=2.5, zorder=3)
    lo, hi = min(v.min(), h), max(v.max(), h)
    pad = (hi - lo) * 0.08 or 0.5
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(-0.6, 0.6)
    ax.set_yticks([])
    for s in ('left', 'right', 'top'):
        ax.spines[s].set_visible(False)
    if kind == '判定':
        tag, col = ('接近', '#2E7D32') if verdict == 'close' else ('範圍外', '#D23A2E')
    else:
        tag, col = ('健全檢查', '#6B7480')
    ax.set_title(f'{lab}    HG008 {fmt.format(h)}　｜　模擬 5–95%：{fmt.format(p5)}–{fmt.format(p95)}',
                 loc='left', fontsize=10.5)
    ax.text(1.0, 1.02, tag, transform=ax.transAxes, ha='right', va='bottom', fontsize=11, color=col,
            fontweight='bold')
    ax.tick_params(labelsize=8.5)

fig.suptitle('diplosim（4 群、4,000 SNV、main clone 0.98、深度 56、purity 1；200 次）對 HG008 嚴格 1+1（3,381 SNV）\n'
             '灰點＝每次模擬、灰帶＝模擬 5–95%、紅線＝HG008；紅線在灰帶內＝接近', fontsize=11.5)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(out / 'metrics_summary.png', dpi=140)
print(out / 'metrics_summary.png')
