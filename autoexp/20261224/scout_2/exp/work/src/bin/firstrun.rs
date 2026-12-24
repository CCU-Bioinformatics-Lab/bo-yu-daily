// First diplosim run (seed 7): re-score the MAP tables, ask whether the counts themselves support 5 groups, count sum-rule trees.
use scout2exp::*;
use std::collections::{BTreeMap, HashMap};
const G: usize = 101;
type Mat = Vec<[f64; G]>;
fn lg(x: f64) -> f64 { // Lanczos ln gamma
    let c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let t = x + 5.5; let t = t - (x + 0.5) * t.ln();
    let mut s = 1.000000000190015; for (i, k) in c.iter().enumerate() { s += k / (x + 1.0 + i as f64); }
    -t + (2.5066282746310005 * s / x).ln()
}
fn mat(d: &[(u32, u32)], mult: f64, bb: Option<f64>) -> Mat { // d = (alt, depth); p = ccf * mult
    d.iter().map(|&(a, n)| { let mut r = [0.0; G]; for (g, x) in r.iter_mut().enumerate() {
        let p = (g as f64 / (G - 1) as f64 * mult).clamp(1e-4, 1.0 - 1e-4);
        let (a, b) = (a as f64, (n - a) as f64);
        *x = match bb { None => a * p.ln() + b * (1.0 - p).ln(),
            Some(s) => { let (al, be) = (p * s, (1.0 - p) * s); lg(a + al) + lg(b + be) - lg(a + b + s) - lg(al) - lg(be) + lg(s) } };
    } r }).collect()
}
fn em(l: &Mat, k: usize, rng: &mut Rng, starts: usize) -> (f64, Vec<(f64, f64)>) {
    let n = l.len();
    let mut best = (f64::MIN, vec![]);
    for st in 0..starts {
        let mut g: Vec<usize> = (0..k).map(|j| if st == 0 { (100 * (j + 1)) / k } else if j == 0 { 100 } else { 2 + (rng.u() * 95.0) as usize }).collect();
        let mut w = vec![1.0 / k as f64; k];
        let mut old = f64::MIN;
        for _ in 0..200 {
            let mut s = vec![[0.0f64; G]; k]; let mut nw = vec![0.0; k]; let mut ll = 0.0;
            for r in l {
                let mut q: Vec<f64> = (0..k).map(|j| w[j].max(1e-300).ln() + r[g[j]]).collect();
                let m = q.iter().cloned().fold(f64::MIN, f64::max);
                let z: f64 = q.iter().map(|x| (x - m).exp()).sum(); ll += m + z.ln();
                for j in 0..k { q[j] = (q[j] - m).exp() / z; nw[j] += q[j]; if q[j] > 1e-6 { for i in 0..G { s[j][i] += q[j] * r[i]; } } }
            }
            for j in 0..k { w[j] = nw[j] / n as f64; if nw[j] > 1e-6 { g[j] = (0..G).max_by(|&a, &b| s[j][a].partial_cmp(&s[j][b]).unwrap()).unwrap(); } }
            if ll - old < 1e-5 { old = ll; break; } old = ll;
        }
        if old > best.0 { let mut c: Vec<(f64, f64)> = (0..k).map(|j| (g[j] as f64 / 100.0, w[j])).collect(); c.sort_by(|a, b| b.partial_cmp(a).unwrap()); best = (old, c); }
    }
    best
}
fn pick(l: &Mat, rng: &mut Rng, starts: usize, show: bool) -> usize {
    let mut b = (f64::MAX, 0);
    for k in 2..=7 { let (ll, c) = em(l, k, rng, starts); let bic = -2.0 * ll + (2 * k - 1) as f64 * (l.len() as f64).ln();
        if show { println!("  K={k}\tlnL={ll:.1}\tBIC={bic:.1}\t{}", c.iter().map(|x| format!("{:.2}({:.0})", x.0, x.1 * l.len() as f64)).collect::<Vec<_>>().join(" ")); }
        if bic < b.0 { b = (bic, k); } }
    b.1
}
/// Binomial mixture with continuous centres; the first start for K=5 is the truth, so a miss is not a search failure.
fn emb(d: &[(u32, u32)], mu: f64, k: usize, rng: &mut Rng, starts: usize) -> (f64, Vec<(f64, f64)>) {
    let mut best = (f64::MIN, vec![]);
    for st in 0..starts {
        let mut c: Vec<f64> = if st == 0 && k == 5 { TRUE5.to_vec() } else { (0..k).map(|j| if j == 0 { 1.0 } else { 0.02 + rng.u() * 0.9 }).collect() };
        let mut w = vec![1.0 / k as f64; k];
        let mut old = f64::MIN;
        for _ in 0..500 {
            let lp: Vec<(f64, f64, f64)> = (0..k).map(|j| { let p = (c[j] * mu).clamp(1e-6, 1.0 - 1e-6); (w[j].max(1e-300).ln(), p.ln(), (1.0 - p).ln()) }).collect();
            let (mut sa, mut sn, mut sw, mut ll) = (vec![0.0; k], vec![0.0; k], vec![0.0; k], 0.0);
            let mut q = vec![0.0; k];
            for &(a, n) in d {
                for j in 0..k { q[j] = lp[j].0 + a as f64 * lp[j].1 + (n - a) as f64 * lp[j].2; }
                let m = q.iter().cloned().fold(f64::MIN, f64::max);
                let z: f64 = q.iter().map(|x| (x - m).exp()).sum(); ll += m + z.ln();
                for j in 0..k { let r = (q[j] - m).exp() / z; sw[j] += r; sa[j] += r * a as f64; sn[j] += r * n as f64; }
            }
            for j in 0..k { w[j] = sw[j] / d.len() as f64; if sn[j] > 0.0 { c[j] = (sa[j] / sn[j] / mu).min(1.0); } }
            if ll - old < 1e-4 { old = ll; break; } old = ll;
        }
        if old > best.0 { let mut v: Vec<(f64, f64)> = (0..k).map(|j| (c[j], w[j])).collect(); v.sort_by(|a, b| b.partial_cmp(a).unwrap()); best = (old, v); }
    }
    best
}
const TRUE5: [f64; 5] = [1.0, 0.4892, 0.4233, 0.3356, 0.0826];
fn pickb(d: &[(u32, u32)], mu: f64, rng: &mut Rng, starts: usize, show: bool) -> usize {
    let mut b = (f64::MAX, 0);
    for k in 2..=7 { let (ll, c) = emb(d, mu, k, rng, starts); let bic = -2.0 * ll + (2 * k - 1) as f64 * (d.len() as f64).ln();
        if show { println!("  K={k}\tlnL={ll:.1}\tBIC={bic:.1}\t{}", c.iter().map(|x| format!("{:.3}({:.0})", x.0, x.1 * d.len() as f64)).collect::<Vec<_>>().join(" ")); }
        if bic < b.0 { b = (bic, k); } }
    b.1
}
fn trees(c: &[f64]) -> (u64, u64) { // nodes sorted by CCF desc, node 0 = trunk; (sum rule, parent CCF >= child only)
    fn go(i: usize, c: &[f64], rem: &mut Vec<f64>) -> u64 { if i == c.len() { return 1; } let mut t = 0; for p in 0..i { if rem[p] + 1e-9 >= c[i] { rem[p] -= c[i]; t += go(i + 1, c, rem); rem[p] += c[i]; } } t }
    let mut r = c.to_vec(); (go(1, c, &mut r), (1..c.len() as u64).product())
}
fn main() {
    let dir = std::env::args().nth(1).unwrap();
    let tr = tsv(&format!("{dir}/input/truth.tsv"));
    let truth: HashMap<&str, &str> = tr.r.iter().map(|r| (r[0].as_str(), r[1].as_str())).collect();
    for m in ["map_base_bb", "map_base_bin", "map_a1"] {
        let t = tsv(&format!("{dir}/map/{m}.tsv"));
        let mut x: BTreeMap<(&str, &str), f64> = BTreeMap::new();
        for r in &t.r { *x.entry((truth[r[0].as_str()], r[1].as_str())).or_default() += 1.0; }
        let c2 = |v: f64| v * (v - 1.0) / 2.0;
        let (mut a, mut b): (BTreeMap<&str, f64>, BTreeMap<&str, f64>) = Default::default();
        for ((p, q), v) in &x { *a.entry(p).or_default() += v; *b.entry(q).or_default() += v; }
        let (s, sa, sb) = (x.values().map(|v| c2(*v)).sum::<f64>(), a.values().map(|v| c2(*v)).sum::<f64>(), b.values().map(|v| c2(*v)).sum::<f64>());
        let e = sa * sb / c2(t.r.len() as f64);
        println!("{m}\tclones={}\tARI={:.3}\t{}", b.len(), (s - e) / ((sa + sb) / 2.0 - e), x.iter().map(|((p, q), v)| format!("t{p}>c{q}:{v}")).collect::<Vec<_>>().join(" "));
    }
    let d = tsv(&format!("{dir}/input/data_hp.tsv"));
    let u = |r: &Vec<String>, c: &str| r[d.c(c)].parse::<u32>().unwrap();
    let tot: Vec<(u32, u32)> = d.r.iter().map(|r| (u(r, "alt_counts"), u(r, "alt_counts") + u(r, "ref_counts"))).collect();
    let hp: Vec<(u32, u32)> = d.r.iter().map(|r| { let h = if r[d.c("snv_hp")] == "HP1" { "hp1" } else { "hp2" }; let a = u(r, &format!("alt_{h}")); (a, a + u(r, &format!("ref_{h}"))) }).collect();
    let pur = 0.7748;
    let mean = |v: &[(u32, u32)]| v.iter().map(|x| x.1 as f64).sum::<f64>() / v.len() as f64;
    println!("mean depth total {:.1}, own HP {:.1}", mean(&tot), mean(&hp));
    let mut rng = Rng(11);
    for (n, l) in [("total beta-binomial s=400 (0.01 grid)", mat(&tot, pur / 2.0, Some(400.0)))] {
        println!("{n}"); let k = pick(&l, &mut rng, 12, true); println!("  BIC picks K={k}");
    }
    for (n, d, mu) in [("total binomial", &tot, pur / 2.0), ("own-HP binomial", &hp, pur)] { println!("{n}"); let k = pickb(d, mu, &mut rng, 40, true); println!("  BIC picks K={k}"); }
    println!("\nsum-rule trees / trees with parent CCF >= child CCF only");
    for (n, c) in [("truth 5 clones", vec![1.0, 0.4892, 0.4233, 0.3356, 0.0826]), ("MAP 4 clones", vec![1.0, 0.48, 0.34, 0.08])] { println!("{n}\t{:?}", trees(&c)); }
    // redraw counts from the same truth, same depths scaled
    let ccf: HashMap<&str, f64> = tsv_ccf(&dir).into_iter().map(|(k, v)| (Box::leak(k.into_boxed_str()) as &str, v)).collect();
    let cc: Vec<f64> = d.r.iter().map(|r| ccf[truth[r[0].as_str()]]).collect();
    println!("\nredraws: how often BIC picks K (100 redraws, same SNVs per clone)\ncoverage\tinput\tK=2\t3\t4\t5\t6\t7");
    for cov in [40u32, 160, 400, 800] {
        for input in ["total", "ownHP"] {
            let hs: Vec<_> = (0..4u64).map(|th| { let (cc, tot, hp) = (cc.clone(), tot.clone(), hp.clone()); std::thread::spawn(move || {
                let mut rng = Rng(1000 + th * 7919 + cov as u64); let mut o = [0u32; 8];
                for _ in 0..25 {
                    let own = input == "ownHP"; let src = if own { &hp } else { &tot }; let mu = if own { pur } else { pur / 2.0 };
                    let dd: Vec<(u32, u32)> = src.iter().zip(&cc).map(|(x, c)| { let n = (x.1 * cov / 400).max(1); (rng.binom(n, c * mu), n) }).collect();
                    o[pickb(&dd, mu, &mut rng, 20, false)] += 1;
                } o }) }).collect();
            let mut o = [0u32; 8]; for h in hs { for (i, x) in h.join().unwrap().iter().enumerate() { o[i] += x; } }
            println!("{cov}\t{input}\t{}", o[2..].iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t"));
        }
    }
}
fn tsv_ccf(dir: &str) -> Vec<(String, f64)> { let t = tsv(&format!("{dir}/input/truth_tree.tsv")); t.r.iter().map(|r| (r[0].clone(), r[2].parse().unwrap())).collect() }
