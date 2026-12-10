"""Parse samtools mpileup (run without -f, so bases are literal letters) at germline het sites into ref/alt
counts. Usage: python3 parse_pileup.py SITES.tsv PILEUP.txt OUT.tsv"""
import re, sys
sites = {(c, int(p)): (r.upper(), a.upper()) for c, p, r, a in (l.split() for l in open(sys.argv[1]))}
out = open(sys.argv[3], 'w'); out.write('ref\talt\n'); n = 0
for l in open(sys.argv[2]):
    c, p, _, _, bases = l.split('\t')[:5]; k = (c, int(p))
    if k not in sites: continue
    b = re.sub(r'\^.', '', bases).replace('$', '')
    s, i = [], 0
    while i < len(b):
        if b[i] in '+-':
            j = i + 1
            while j < len(b) and b[j].isdigit(): j += 1
            i = j + int(b[i + 1:j]); continue
        s.append(b[i]); i += 1
    s = ''.join(s).upper(); r, a = s.count(sites[k][0]), s.count(sites[k][1])
    if r + a > 0: out.write(f'{r}\t{a}\n'); n += 1
print('sites', n)
