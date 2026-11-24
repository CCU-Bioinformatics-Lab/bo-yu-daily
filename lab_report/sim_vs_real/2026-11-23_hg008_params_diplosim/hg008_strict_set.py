"""HG008 comparison set for the diplosim check (2026-11-23).

Keeps SNVs that are 1+1 in NIST bulk (already true for data_hp.tsv) AND 1+1 in all 8 clones by PURPLE
(rounded minor/major CN, same rounding as tools/hg008_tree_rebuild.py:read_segments) AND on the 4-layer
reference main line (truncal / L111 / L48 / L16).
Usage: python3 -I hg008_strict_set.py OUT_DIR
Writes OUT_DIR/hg008_strict.tsv (data_hp.tsv columns + layer) and prints the layer counts.
"""
import collections
import csv
import sys
from pathlib import Path

IN = Path('/bip8_disk/boyu114/hg008_haploclone/input')
CLONES = Path('/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones')
NAMES = ['2D6', '2E6', '3E4', 'SC14', 'SC24', 'SC28', 'SC6', 'SC9']
LAYERS = ('truncal', 'L111', 'L48', 'L16')


def segments(name):
    path = next(CLONES.rglob(f'HG008T-{name}.purple.segment.tsv'))
    segs = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter='\t'):
        if int(r['depthWindowCount']) == 0:
            continue
        cn = tuple(sorted((max(0, round(float(r['minorAlleleCopyNumber']))),
                           max(0, round(float(r['majorAlleleCopyNumber']))))))
        segs[r['chromosome']].append((int(r['start']), int(r['end']), cn))
    return segs


def state(segs, chrom, pos):
    for s, e, cn in segs.get(chrom, ()):
        if s <= pos <= e:
            return cn
    return None


def main():
    out = Path(sys.argv[1])
    segs = {n: segments(n) for n in NAMES}
    layer = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(IN / 'labels.tsv'), delimiter='\t')}
    rows, n = [], collections.Counter()
    with open(IN / 'data_hp.tsv') as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        cols = rd.fieldnames + ['layer']
        for r in rd:
            lay = layer[r['mutation_id']]
            if lay not in LAYERS:
                continue
            chrom, pos = r['mutation_id'].split('_')[:2]
            if all(state(segs[c], chrom, int(pos)) == (1, 1) for c in NAMES):
                rows.append({**r, 'layer': lay})
                n[lay] += 1
    with open(out / 'hg008_strict.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    print(dict(n), 'total', len(rows))


if __name__ == '__main__':
    main()
