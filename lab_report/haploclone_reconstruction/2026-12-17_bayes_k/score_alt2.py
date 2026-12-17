"""Score result_alt2.tsv (alt >= 2 filter): truth K = clones with >= 5 phased SNVs left. usage: python3 score_alt2.py > summary_alt2.txt"""
import collections
R = [l.rstrip('\n').split('\t') for l in open('result_alt2.tsv') if l.strip()]
old = {l.split('\t')[0]: l.split('\t') for l in open('result.tsv') if l.strip()}
def t(col):
    c = collections.Counter('right' if int(r[col]) == int(r[1]) else 'under' if int(r[col]) < int(r[1]) else 'over' for r in R); return c
print(f'trees {len(R)}; truth K after filter: {dict(sorted(collections.Counter(int(r[1]) for r in R).items()))}; '
      f'SNVs kept (phased) median {sorted(int(r[5]) for r in R)[len(R) // 2]}')
for col, name in ((2, 'haploclone now (alt>=2)'), (3, 'oracle (alt>=2)')):
    c = t(col); print(f'{name:28s} right {c["right"]:2d} | under {c["under"]:2d} | over {c["over"]:2d}')
print('--- trees not right (seed truthK haploclone oracle | oracle 2dLL | clone:CCF:SNVs left)')
for r in sorted(R, key=lambda r: int(r[0])):
    if r[2] != r[1] or r[3] != r[1]: print(f's{r[0]}\t{r[1]} {r[2]} {r[3]}\t{r[4]}\t{r[6]}')
