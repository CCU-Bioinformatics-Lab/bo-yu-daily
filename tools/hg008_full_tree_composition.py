#!/usr/bin/env python3
"""SNV composition of the full HG008 8-clone tree, whole genome, no copy-number (1+1) filter.

Input: snv_classes TSV from tools/hg008_tree_rebuild.py (chrom, pos, ref, alt, pattern, class).
Each SNV is placed on the reference tree (2026-11-07):
  truncal (8) > L111 (all but 3E4) > L6 (L111 minus SC6) > {2D6,2E6} | L48 {SC14,SC24,SC28,SC9}
  L48 > L16 {SC14,SC28} | EF {SC24,SC9}; single-clone patterns = private.
Two placements:
  exact  : pattern equals a tree clade (or one clone = private); otherwise 'off_tree'.
  dollo  : pattern placed on the smallest tree clade that contains all carriers (absence = loss).
low_qual SNVs (QUAL < 20) are dropped, as in the reference tree; no CN filter is applied.

Usage: python3 tools/hg008_full_tree_composition.py SNV_CLASSES.tsv OUT.tsv
Prints a table: node, exact count, dollo count, and fractions of all SNVs and of main-line SNVs.
"""
import collections
import csv
import sys

ALL = frozenset(['2D6', '2E6', '3E4', 'SC14', 'SC24', 'SC28', 'SC6', 'SC9'])
CLADES = {  # name -> clone set; order = from largest to smallest
    'truncal': ALL,
    'L111': ALL - {'3E4'},
    'L6': ALL - {'3E4', 'SC6'},
    'L48': frozenset(['SC14', 'SC24', 'SC28', 'SC9']),
    'AB_2D6_2E6': frozenset(['2D6', '2E6']),
    'L16': frozenset(['SC14', 'SC28']),
    'EF_SC24_SC9': frozenset(['SC24', 'SC9']),
}
MAIN = ('truncal', 'L111', 'L48', 'L16')  # the 4-layer main line verified by single cells


def place(carriers, exact):
    if len(carriers) == 1:
        return 'private_' + next(iter(carriers))
    if exact:
        for name, s in CLADES.items():
            if carriers == s:
                return name
        return 'off_tree'
    best = min((s for s in CLADES.values() if carriers <= s), key=len)
    return next(n for n, s in CLADES.items() if s == best)


def main():
    src, out = sys.argv[1:3]
    ex, do = collections.Counter(), collections.Counter()
    with open(src) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['class'] == 'low_qual':
                continue
            c = frozenset(r['pattern'].split(','))
            ex[place(c, True)] += 1
            do[place(c, False)] += 1
    total = sum(ex.values())
    nodes = list(CLADES) + sorted(k for k in set(ex) | set(do) if k.startswith('private_')) + ['off_tree']
    priv = lambda cnt: sum(v for k, v in cnt.items() if k.startswith('private_'))
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['node', 'exact', 'dollo', 'dollo_frac_all'])
        for n in nodes:
            w.writerow([n, ex[n], do[n], f'{do[n] / total:.4f}'])
    print(f'SNVs (QUAL>=20, VAF>=0.25, no CN filter): {total}')
    for lab, cnt in (('exact', ex), ('dollo', do)):
        main_n = sum(cnt[m] for m in MAIN)
        print(f'{lab}: truncal {cnt["truncal"]} = {cnt["truncal"] / total:.1%} of all; '
              f'main line {main_n}, truncal/main = {cnt["truncal"] / main_n:.1%}; '
              f'side (L6+AB+EF) {cnt["L6"] + cnt["AB_2D6_2E6"] + cnt["EF_SC24_SC9"]}; '
              f'private {priv(cnt)}; off_tree {cnt["off_tree"]}')


if __name__ == '__main__':
    main()
