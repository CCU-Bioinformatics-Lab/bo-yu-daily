"""Figure: the two trees, what the reads say, and the redraw. usage: python3 figure.py -> compare.png (needs the finished runs)"""
import collections, glob, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
import lib, lib2
plt.rcParams.update({'font.family': ['Noto Sans CJK JP'], 'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#bbbbbb', 'text.color': '#191919', 'axes.labelcolor': '#666666', 'xtick.color': '#666666', 'ytick.color': '#666666'})
GR, P, C, INK, SUB = '#b5b5b5', '#257de0', '#f47230', '#191919', '#666666'
fig = plt.figure(figsize=(13, 12.4), dpi=130); gs = fig.add_gridspec(4, 2, height_ratios=[.8, 1.15, 1.35, 1.2], hspace=.55, wspace=.16, left=.07, right=.97, top=.925, bottom=.055)
TREES = ((4, '5', '3', '樹 4：分得開（5 次中 4 次）', 0), (28, '5', '1', '樹 28：分不開（5 次中 0 次）', 1))
for s, p, c, title, col in TREES:
    cc = {r['clone']: float(r['true_ccf']) for r in lib.tsv(f'{lib.OLD}/q0/s{s}/in/truth_tree.tsv')}; n = collections.Counter(r['clone'] for r in lib.tsv(f'{lib.OLD}/q0/s{s}/in/truth.tsv'))
    ax = fig.add_subplot(gs[0, col]); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(-.3, 3); ax.set_title(title, loc='left', fontsize=15, fontweight='bold', pad=10)
    for x, k, colr, nm in ((1.3, '4', GR, '主幹'), (5, p, P, '父'), (8.7, c, C, '子')):
        if x < 8: ax.plot([x, x + 3.7], [1.5, 1.5], color='#999999', lw=2, zorder=1)
        ax.scatter([x], [1.5], s=300 + 2.6 * n[k], color=colr, zorder=2, edgecolor='white', lw=2); ax.text(x, 2.62, nm, ha='center', fontsize=12.5); ax.text(x, .28, f'CCF {cc[k]:.3f}\n{n[k]} 個 SNV', ha='center', va='center', fontsize=11, color=SUB)
    ax.text(6.85, 1.72, f'差 {cc[p] - cc[c]:.3f}', ha='center', fontsize=11)
    # VAF
    W = f'{lib.OLD}/q0/s{s}'; tc = {r['mutation_id']: r['clone'] for r in lib.tsv(W + '/in/truth.tsv')}; v = {p: [], c: []}
    for r in lib.tsv(W + '/work/a1.tsv'):
        h = r['snv_hp'][-1]; a, b = int(r['alt_hp' + h]), int(r['ref_hp' + h])
        if tc[r['mutation_id']] in v: v[tc[r['mutation_id']]].append(a / (a + b))
    ax = fig.add_subplot(gs[1, col]); bins = np.arange(0, 1.0001, .05); hp, _ = np.histogram(v[p], bins); hc, _ = np.histogram(v[c], bins); x = bins[:-1] + .025
    ax.bar(x, hp, .042, color=P, label='父的 SNV'); ax.bar(x, hc, .042, bottom=hp, color=C, label='子的 SNV', edgecolor='white', lw=.8); ax.set_xlabel('SNV 在自己那條 HP 上的突變 read 比例（第 1 次重抽）'); ax.set_ylabel('SNV 數'); ax.set_xlim(0, 1); ax.legend(frameon=False, loc='upper right', labelcolor=SUB)
    ax.set_title('只看比例：兩群疊成一座山，看不出是兩群', loc='left', fontsize=12, pad=8)
    # reads
    ax = fig.add_subplot(gs[2, col]); ax.set_title('跨過「父、子各一個 SNV」的 read', loc='left', fontsize=12, pad=8); ax.set_xlim(0, 13.6); ax.set_ylim(5, -.75); ax.set_xticks([]); ax.spines[['left', 'bottom']].set_visible(False)
    ks = [lib.K_of(f'{lib.OLD}/q{q}/s{s}/kpath_joint.tsv') for q in range(5)]; ax.set_yticks(range(5)); ax.set_yticklabels([f'第 {q + 1} 次' for q in range(5)]); ax.tick_params(length=0)
    for q in range(5):
        X = lib.cross(f'{lib.OLD}/q{q}/s{s}', p, c); v4 = X[0][2] if X else None; xx = 0
        if v4:
            for kind, m in ((1, v4[1]), (0, v4[0]), (3, v4[3])):
                for _ in range(m):
                    ax.plot([xx + .12, xx + .82], [q, q], color='#d0d0d0', lw=1.5, zorder=1)
                    for d, colr, on in ((.28, P, kind in (0, 1)), (.66, C, kind == 0)): ax.scatter([xx + d], [q], s=42, zorder=2, facecolor=colr if on else 'white', edgecolor=colr if on else '#aaaaaa', lw=1.3)
                    if kind == 1: ax.add_patch(plt.Rectangle((xx + .06, q - .34), .84, .68, fill=False, ec=INK, lw=1.3))
                    xx += .97
        else: ax.text(.25, q, '沒有一條 read 同時跨過父、子的 SNV', va='center', color=SUB)
        ax.text(13.6, q, f'分出 {ks[q]} 群', ha='right', va='center', fontsize=11, fontweight='bold' if ks[q] == 3 else 'normal', color=INK if ks[q] == 3 else SUB)
    if s == 4: ax.text(0, 4.95, '實心＝帶突變，空心＝沒有；藍＝父的 SNV，橘＝子的 SNV\n黑框＝只有父突變的 read：只有兩群才會出現', fontsize=10, color=SUB, va='center')
R = []
for cell in ('ccf4_n4', 'ccf4_n28', 'ccf28_n4', 'ccf28_n28'):
    for W in glob.glob(f'{lib.DATA}/{cell}/s*'):
        f = lib2.fit(W); X = lib.cross_raw(W, '2', '3'); R.append((cell, f['K'], sum(x[2][1] for x in X)))
def bars(ax, names, k, n, colr):
    y = np.arange(len(names))[::-1]; ax.barh(y, [100 * a / b if b else 0 for a, b in zip(k, n)], .56, color=colr); ax.set_yticks(y); ax.set_yticklabels(names, color=INK, fontsize=10.5); ax.set_xlim(0, 118); ax.set_xticks([0, 50, 100]); ax.set_xticklabels(['0%', '50%', '100%']); ax.tick_params(length=0)
    for i, a, b in zip(y, k, n): ax.text(100 * a / b + 2 if b else 2, i, f'{a}／{b}', va='center', fontsize=11)
    ax.spines['bottom'].set_visible(False); ax.grid(axis='x', color='#eeeeee'); ax.set_axisbelow(True)
nm = {'ccf4_n4': '樹 4 的 CCF、父 91 子 409', 'ccf28_n4': '樹 28 的 CCF、父 91 子 409', 'ccf4_n28': '樹 4 的 CCF、父 484 子 16', 'ccf28_n28': '樹 28 的 CCF、父 484 子 16'}
ax = fig.add_axes([.215, .055, .275, .165]); ax.set_title('SNV 位置和 read 全部重抽：分出 3 群的比例', loc='left', fontsize=12, pad=8, x=-.52)
bars(ax, list(nm.values()), [sum(r[1] == 3 for r in R if r[0] == c) for c in nm], [sum(r[0] == c for r in R) for c in nm], P)
ax = fig.add_axes([.665, .055, .305, .165]); ax.set_title(f'同一批 {len(R)} 棵，改依「只有父突變的 read」條數分', loc='left', fontsize=12, pad=8, x=-.24)
g = [('0 條', lambda t: t == 0), ('1 條', lambda t: t == 1), ('2 條', lambda t: t == 2), ('3 條以上', lambda t: t >= 3)]
bars(ax, [a for a, _ in g], [sum(r[1] == 3 for r in R if f(r[2])) for _, f in g], [sum(f(r[2]) for r in R) for _, f in g], P)
fig.suptitle('兩棵父子樹的 CCF 差相近，差別在有沒有「只有父突變」的 read', x=.07, ha='left', fontsize=17, fontweight='bold', y=.978)
fig.savefig(os.path.join(lib.H, 'compare.png')); print('saved')
