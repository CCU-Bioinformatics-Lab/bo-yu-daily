"""G1 summary: allele error rates at germline het SNPs per HP side, by substitution class / homopolymer / BQ.
Also recomputes the somatic truncal baseline from the 11-13 data_hp.tsv for the same platform.
Run: python3 autoexp/20261213b/g1/summarize.py PREFIX SOMATIC_DIR > table.tsv
Main filter: nearest other VCF record > 10 bp. Rates: altHP_ref = ref/(ref+alt) among reads tagged to the ALT haplotype;
refHP_alt = alt/(ref+alt) among reads tagged to the REF haplotype; oth = non-ref/alt base / all bases on that side."""
import csv, gzip, sys, collections as co

pref, som = sys.argv[1], sys.argv[2]
COMP = str.maketrans('ACGT', 'TGCA')
sites = {r['site']: r for r in csv.DictReader(open(pref + '.sites.tsv'), delimiter='\t')}


def sclass(r, a):
    return f'{r}>{a}' if r in 'CT' else f'{r.translate(COMP)}>{a.translate(COMP)}'


def hpbin(h):
    h = int(h)
    return '1' if h <= 1 else '2-3' if h <= 3 else '4-5' if h <= 5 else '6+'


cnt = co.defaultdict(lambda: co.Counter())  # group -> Counter[(side, allele)]
sitecnt = co.Counter()
for r in csv.DictReader(gzip.open(pref + '.reads.tsv.gz', 'rt'), delimiter='\t'):
    s = sites[r['site']]
    clean = int(s['nearest_var_bp']) > 10
    key = (r['side'], r['allele'])
    groups = ['all_sites'] + (['main(nearest>10bp)'] if clean else [])
    if clean:
        groups += [f'class {sclass(s["ref"], s["alt"])}', f'adj_homopolymer {hpbin(s["homopolymer"])}',
                   'BQ>=20' if int(r['bq']) >= 20 else 'BQ<20' if int(r['bq']) >= 0 else 'BQ_na',
                   'agree=1.0' if float(r['agree']) >= 0.999 else 'agree<1.0',
                   'n_inf>=10' if int(r['n_inf']) >= 10 else 'n_inf<10']
    for g in groups:
        cnt[g][key] += 1


def rate(c, side, num):
    d = c[(side, 'ref')] + c[(side, 'alt')]
    return c[(side, num)] / d if d else float('nan'), d


print('group\taltHP_ref\trefHP_alt\tdiff(bias)\toth_altHP\tphased_frac\treads_altHP\treads_refHP')
order = sorted(cnt, key=lambda g: (not g.startswith('main'), not g.startswith('all'), g))
for g in order:
    c = cnt[g]
    a, na = rate(c, 'altHP', 'ref')
    b, nb = rate(c, 'refHP', 'alt')
    oth = c[('altHP', 'oth')] / max(1, sum(v for (sd, _), v in c.items() if sd == 'altHP' and _ != 'del'))
    tot = sum(v for (sd, al), v in c.items() if al in ('ref', 'alt'))
    ph = sum(v for (sd, al), v in c.items() if al in ('ref', 'alt') and sd != 'unph') / max(1, tot)
    print(f'{g}\t{a:.4f}\t{b:.4f}\t{a - b:+.4f}\t{oth:.4f}\t{ph:.3f}\t{na}\t{nb}')

# overall unphased VAF (reference bias without HP)
c = cnt['main(nearest>10bp)']
r_, a_ = sum(v for (sd, al), v in c.items() if al == 'ref'), sum(v for (sd, al), v in c.items() if al == 'alt')
print(f'# main: all-read ALT fraction at het SNPs = {a_ / (r_ + a_):.4f} (0.5 = no reference bias)')

lab = {r['mutation_id']: r['layer'] for r in csv.DictReader(open(som + '/labels.tsv'), delimiter='\t')}
o, x = [0, 0], [0, 0]
for r in csv.DictReader(open(som + '/data_hp.tsv'), delimiter='\t'):
    if r['snv_hp'] == 'NA' or lab[r['mutation_id']] != 'truncal':
        continue
    h = r['snv_hp'].lower()
    g = 'hp2' if h == 'hp1' else 'hp1'
    o[0] += int(r['ref_' + h]); o[1] += int(r['alt_' + h]); x[0] += int(r['ref_' + g]); x[1] += int(r['alt_' + g])
print(f'# somatic truncal ({som}): own-HP ref {o[0] / sum(o):.4f} (n={sum(o)}), other-HP alt {x[1] / sum(x):.4f} (n={sum(x)})')
