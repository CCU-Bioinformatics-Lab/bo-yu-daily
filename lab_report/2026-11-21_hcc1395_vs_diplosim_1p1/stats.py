"""Per-SNV stats on HP-split counts. Real: per_snv_hp.tsv (HCC1395, 1+1 only). Sim: diplosim data_hp.tsv files."""
import csv, sys, statistics as st, glob

def summarize(rows, name):
    # rows: list of dicts with alt1, alt2, altu, ref1, ref2, refu
    dep = [r['alt1']+r['alt2']+r['altu']+r['ref1']+r['ref2']+r['refu'] for r in rows]
    vaf = [(r['alt1']+r['alt2']+r['altu'])/d for r, d in zip(rows, dep) if d > 0]
    mean = st.mean(dep); var = st.pvariance(dep)
    tagged = [r for r in rows]
    at = sum(r['alt1']+r['alt2'] for r in rows); aa = sum(r['alt1']+r['alt2']+r['altu'] for r in rows)
    dt = sum(r['alt1']+r['alt2']+r['ref1']+r['ref2'] for r in rows)
    # SNVs with >=3 tagged alt: one-HP fraction, HP side, HP-specific VAF
    one = two = 0; h1 = h2 = 0; hpvaf = []; hp_share = []
    for r in rows:
        ta = r['alt1'] + r['alt2']
        if ta < 3:
            continue
        side = 1 if r['alt1'] >= r['alt2'] else 2
        frac = max(r['alt1'], r['alt2']) / ta
        if frac >= 0.9:
            one += 1
            if side == 1: h1 += 1
            else: h2 += 1
            a = r['alt1'] if side == 1 else r['alt2']; f = r['ref1'] if side == 1 else r['ref2']
            if a + f > 0: hpvaf.append(a / (a + f))
        else:
            two += 1
        t1 = r['alt1'] + r['ref1']; t2 = r['alt2'] + r['ref2']
        if t1 + t2 >= 10: hp_share.append(t1 / (t1 + t2))
    q = lambda xs, p: sorted(xs)[int(p * (len(xs) - 1))]
    print(f"== {name}")
    print(f"SNV n={len(rows)}  depth median={st.median(dep):.0f} mean={mean:.1f} VMR={var/mean:.2f}")
    print(f"VAF quartiles {q(vaf,.25):.3f} {q(vaf,.5):.3f} {q(vaf,.75):.3f}; frac VAF>=0.4 {sum(v>=0.4 for v in vaf)/len(vaf):.3f}")
    print(f"alt reads tagged {at/aa:.3f}; all reads tagged {dt/sum(dep):.3f}")
    print(f">=3 tagged alt: {one+two}; one-HP(>=90%) {one/(one+two):.3f}; HP1:HP2 {h1}:{h2} ({h1/(h1+h2):.3f})")
    print(f"HP-specific VAF (on SNV's HP) quartiles {q(hpvaf,.25):.3f} {q(hpvaf,.5):.3f} {q(hpvaf,.75):.3f}; frac>=0.9 {sum(v>=0.9 for v in hpvaf)/len(hpvaf):.3f}")
    print(f"HP1 depth share median {st.median(hp_share):.3f} IQR {q(hp_share,.25):.3f}-{q(hp_share,.75):.3f}")

real = []
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if r['ascat_total'] == '2' and r['ascat_minor'] == '1':
        real.append(dict(alt1=int(r['alt_hp1']), alt2=int(r['alt_hp2']), altu=int(r['alt_untagged']),
                         ref1=int(r['ref_hp1']), ref2=int(r['ref_hp2']), refu=int(r['ref_untagged'])))
summarize(real, "HCC1395 ONT t50_n00, ASCAT 1+1")

sim = []
for f in sys.argv[2:]:
    for r in csv.DictReader(open(f), delimiter='\t'):
        sim.append(dict(alt1=int(r['alt_hp1']), alt2=int(r['alt_hp2']), altu=int(r['alt_unphased']),
                        ref1=int(r['ref_hp1']), ref2=int(r['ref_hp2']), refu=int(r['ref_unphased'])))
if sim:
    summarize(sim, f"diplosim ({len(sys.argv)-2} trees)")
