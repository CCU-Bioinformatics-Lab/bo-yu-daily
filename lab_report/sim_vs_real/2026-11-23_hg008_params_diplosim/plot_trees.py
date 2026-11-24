"""Left: HG008 strict 1+1 reference main line. Right: tree shapes of the 200 diplosim runs (purity 1.0 set),
counted by topology, one example drawn per shape with its CCFs and SNV counts.
Usage: python3 plot_trees.py OUT_DIR -> OUT_DIR/tree_shapes.png, OUT_DIR/tree_shapes.tsv"""
import collections
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

font_manager.fontManager.addfont('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
plt.rcParams['font.family'] = 'Noto Sans CJK JP'
COL = ['#2E7D32', '#7B4FA0', '#D9772B', '#2C5F9E']

out = Path(sys.argv[1])
seeds = [int(r['seed']) for r in csv.DictReader(open(out / 'per_sim.tsv'), delimiter='\t')]


def load(seed):
    d = out / 'sims' / f'seed{seed}'
    edges = [r for r in csv.DictReader(open(d / 'diplosim_treeedges.tsv'), delimiter='\t')]
    prop = {r['Clone']: float(r['Proportion']) for r in csv.DictReader(open(d / 'diplosim_cloneprops.tsv'), delimiter='\t')}
    kids = collections.defaultdict(list)
    snv = {}
    root = None
    for e in edges:
        if e['Truncal'] == 'Yes':
            root = e['Child']
        else:
            kids[e['Parent']].append(e['Child'])
        snv[e['Child']] = int(e['SNVs'])
    ccf = {}

    def sub(n):
        ccf[n] = prop[n] + sum(sub(k) for k in kids[n])
        return ccf[n]
    sub(root)
    return root, kids, snv, ccf


def shape(root, kids):
    n1 = len(kids[root])
    if n1 == 3:
        return 'star'
    if n1 == 1:
        c = kids[root][0]
        return 'linear' if len(kids[c]) == 1 else 'fork_below'
    return 'fork_root'


NAMES = {'linear': '直線', 'fork_root': 'main clone 下分兩支，其中一支再往下', 'fork_below': 'main clone 下一層才分兩支',
         'star': 'main clone 下直接分三支'}
trees = {s: load(s) for s in seeds}
cnt = collections.Counter(shape(r, k) for r, k, _, _ in trees.values())
example = {}
for s, (r, k, snv, ccf) in trees.items():
    example.setdefault(shape(r, k), (s, r, k, snv, ccf))
with open(out / 'tree_shapes.tsv', 'w') as fh:
    fh.write('seed\tshape\n' + ''.join(f'{s}\t{shape(r, k)}\n' for s, (r, k, _, _) in trees.items()))


def draw(ax, root, kids, ccf, snv, x0, y0, dy=1.0, dx=1.3, labels=None):
    pos, order = {}, []

    def place(n, x, y):
        pos[n] = (x, y)
        order.append(n)
        ks = kids.get(n, [])
        for i, c in enumerate(ks):
            place(c, x + (i - (len(ks) - 1) / 2) * dx * (1.6 if len(ks) == 3 else 1), y - dy)
    ax.plot([x0, x0], [y0 + 0.6, y0], color='#9AA3AE', lw=2.5, zorder=1)
    ax.scatter([x0], [y0 + 0.6], s=90, color='white', edgecolor='#9AA3AE', zorder=3)
    place(root, x0, y0)
    for n, (x, y) in pos.items():
        for c in kids.get(n, []):
            ax.plot([x, pos[c][0]], [y, pos[c][1]], color='#9AA3AE', lw=2.5, zorder=1)
    for i, n in enumerate(order):
        x, y = pos[n]
        ax.scatter([x], [y], s=260, color=COL[i % 4], edgecolor='white', zorder=3)
        name = labels[i] if labels else f'clone {i + 1}'
        left = x < x0 - 1e-9
        ax.text(x + (-0.17 if left else 0.17), y, f'{name}  CCF {ccf[n]:.2f}\n{snv[n]:,} 個 SNV', va='center',
                ha='right' if left else 'left', fontsize=9)


fig, axes = plt.subplots(1, 4, figsize=(17, 6.4))
for a in axes:
    a.set_xlim(-1.9, 2.1)
    a.set_ylim(-3.6, 1.6)
    a.axis('off')
hk = {'c1': ['c2'], 'c2': ['c3'], 'c3': ['c4']}
draw(axes[0], 'c1', hk, {'c1': 1.0, 'c2': 0.93, 'c3': 0.40, 'c4': 0.13}, {'c1': 3302, 'c2': 72, 'c3': 5, 'c4': 2}, 0, 0.4)
axes[0].set_title('HG008（嚴格 1+1，3,381 SNV）\n參考樹主線：直線', fontsize=12, color='#D23A2E')
for a, key in zip(axes[1:], ['linear', 'fork_root', 'fork_below']):
    n = cnt.get(key, 0)
    a.set_title(f'模擬：{NAMES[key]}\n{n}／{len(seeds)} 次（{100 * n / len(seeds):.0f}%）', fontsize=11,
                color='#D23A2E' if key == 'linear' else 'black')
    if key in example:
        s, r, k, snv, ccf = example[key]
        draw(a, r, k, ccf, snv, 0, 0.4)
        a.text(0.5, -3.45, f'例：seed {s}', ha='center', fontsize=9, color='#6B7480')
fig.suptitle('HG008 主線 vs diplosim 200 次模擬的樹形（4 群、4,000 SNV、main clone 0.98、深度 56、purity 1）\n'
             f'白圈＝正常細胞；CCF＝帶這群 SNV 的細胞比例；模擬的 CCF 每次隨機；「main clone 下直接分三支」{cnt.get("star", 0)} 次', fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.9))
fig.savefig(out / 'tree_shapes.png', dpi=140)
print(dict(cnt))
