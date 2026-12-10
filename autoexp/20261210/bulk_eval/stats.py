"""Bulk statistics shared by real and simulated tables (PROTOCOL (B)).

A row needs hp1_ref, hp1_alt, hp2_ref, hp2_alt (ints) and a 'balanced' flag.
hVAF = alt on the HP holding more alt reads / (ref + alt on that HP); SNVs need >= 3 phased alt reads
and >= 8 reads on that HP.
"""
import gzip, csv, math

def hvaf_rows(rows):
    out = []
    for r in rows:
        a1, a2 = r['hp1_alt'], r['hp2_alt']
        if a1 + a2 < 3:
            continue
        if a1 >= a2:
            alt, d = a1, a1 + r['hp1_ref']
        else:
            alt, d = a2, a2 + r['hp2_ref']
        if d < 8:
            continue
        out.append((alt / d, d, r))
    return out

def alt_purity(rows):
    """Share of phased alt reads on the carrying HP (HP mis-tag proxy), SNVs with >= 5 phased alt."""
    s = t = 0
    for r in rows:
        a1, a2 = r['hp1_alt'], r['hp2_alt']
        if a1 + a2 >= 5:
            s += max(a1, a2); t += a1 + a2
    return s / t if t else float('nan')

def ks(x, y):
    if not x or not y:
        return float('nan')
    x, y = sorted(x), sorted(y); i = j = 0; d = 0.0
    while i < len(x) and j < len(y):
        v = min(x[i], y[j])
        while i < len(x) and x[i] <= v: i += 1
        while j < len(y) and y[j] <= v: j += 1
        d = max(d, abs(i / len(x) - j / len(y)))
    return d

def read_real(path):
    op = gzip.open if path.endswith('.gz') else open
    rows = []
    with op(path, 'rt') as f:
        rd = csv.DictReader(f, delimiter='\t')
        for r in rd:
            if 'ref_hp1' in r:  # HG008 table column names
                r = dict(r, hp1_ref=r['ref_hp1'], hp1_alt=r['alt_hp1'], hp2_ref=r['ref_hp2'], hp2_alt=r['alt_hp2'],
                         unphased_ref=r['ref_unphased'], unphased_alt=r['alt_unphased'])
            g = lambda k: int(float(r[k])) if r.get(k) not in (None, '', 'NA', '.') else 0
            row = {'hp1_ref': g('hp1_ref'), 'hp1_alt': g('hp1_alt'), 'hp2_ref': g('hp2_ref'), 'hp2_alt': g('hp2_alt')}
            row['unph'] = g('unphased_ref') + g('unphased_alt')
            if 'cn_hp1' in r:  # HG008 table: NIST integer haplotype CN
                row['balanced'] = r['cn_hp1'] == '1' and r['cn_hp2'] == '1'
                row['ratio'] = None
            else:
                ltd, lnd = float(r['loc_tumor_depth'] or 0), float(r['loc_normal_depth'] or 0)
                h1, h2 = float(r['loc_hp1'] or 0), float(r['loc_hp2'] or 0)
                row['ratio'] = ltd / lnd if lnd > 0 else None
                row['bal'] = h1 / (h1 + h2) if h1 + h2 >= 50 else None
            rows.append(row)
    if rows and 'balanced' not in rows[0]:
        rs = sorted(x['ratio'] for x in rows if x['ratio'])
        med = rs[len(rs) // 2] if rs else 1.0
        for x in rows:
            x['balanced'] = (x['ratio'] is not None and abs(x['ratio'] / med - 1) < 0.2
                             and x['bal'] is not None and 0.4 <= x['bal'] <= 0.6)
    return rows

def read_sim(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            row = {k: int(r[k.upper()]) for k in ('hp1_ref', 'hp1_alt', 'hp2_ref', 'hp2_alt')}
            row['balanced'] = r['CN_A'] in ('1', '1.0') and r['CN_B'] in ('1', '1.0')
            row['unph'] = 0
            rows.append(row)
    return rows

def summarize(rows, trunk_min=0.6):
    hv = hvaf_rows([r for r in rows if r['balanced']])
    trunk = [h for h, d, _ in hv if h > trunk_min]
    depth = sorted(d for h, d, _ in hv)
    return {
        'n_bal': len(hv),
        'trunk_hvaf': trunk,
        'all_hvaf': [h for h, d, _ in hv],
        'leak': (sum(1 - h for h in trunk) / len(trunk)) if trunk else float('nan'),
        'frac_eq1': (sum(h >= 0.999 for h in trunk) / len(trunk)) if trunk else float('nan'),
        'alt_purity': alt_purity(rows),
        'hp_depth_med': depth[len(depth) // 2] if depth else float('nan'),
    }
