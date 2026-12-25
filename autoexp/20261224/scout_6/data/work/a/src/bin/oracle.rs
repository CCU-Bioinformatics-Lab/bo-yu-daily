// Re-check of the 2026-11-15 read-count ceiling: more EM starts, evidence for the last clone, and undetected SNVs.
use std::collections::HashMap;
use std::fs;
use std::thread;

const ROOT: &str = "/bip8_disk/boyu114/diplosim_ofat_2026-11-14";
const E: f64 = 1e-3;

struct R(u64);
impl R {
    fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}
fn rd(p: &str) -> Vec<Vec<String>> {
    fs::read_to_string(p).unwrap().lines().skip(1).map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect()
}

struct D { g: Vec<(usize, usize, f64, f64)>, ns: Vec<usize>, t: f64, min: usize, n: f64 } // (k, index of n, weight, ln C)

fn lgam(n: usize) -> f64 { (1..=n).map(|x| (x as f64).ln()).sum() }

fn build(obs: &[(usize, usize)], t: f64, min: usize) -> D {
    let mut m: HashMap<(usize, usize), f64> = HashMap::new();
    for &(k, n) in obs { if k >= min && n > 0 { *m.entry((k, n)).or_default() += 1.0; } }
    let mut ns: Vec<usize> = m.keys().map(|x| x.1).collect();
    ns.sort(); ns.dedup();
    let mut g: Vec<_> = m.iter().map(|(&(k, n), &w)| (k, ns.binary_search(&n).unwrap(), w, lgam(n) - lgam(k) - lgam(n - k))).collect();
    g.sort_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
    let n = g.iter().map(|x| x.2).sum();
    D { g, ns, t, min, n }
}

/// P(k < min) and sum of k * P(k) over k < min, for one n
fn trunc(n: usize, p: f64, min: usize) -> (f64, f64) {
    let mut pk = (n as f64 * (1.0 - p).ln()).exp();
    let (mut q, mut kq) = (0.0, 0.0);
    for k in 0..min.min(n + 1) {
        q += pk; kq += k as f64 * pk;
        pk *= (n - k) as f64 / (k + 1) as f64 * p / (1.0 - p);
    }
    (q.min(1.0 - 1e-9), kq)
}

fn em(d: &D, init: &[f64], w0: Option<&[f64]>, iters: usize) -> (f64, Vec<f64>, Vec<f64>) {
    let kk = init.len();
    let mut f = init.to_vec();
    let mut w = w0.map(|x| x.to_vec()).unwrap_or(vec![1.0 / kk as f64; kk]);
    let mut prev = f64::NEG_INFINITY;
    let mut r = vec![0.0; kk];
    for it in 0..=iters {
        let p: Vec<f64> = f.iter().map(|x| (x * d.t).clamp(E, 1.0 - E)).collect();
        let lp: Vec<(f64, f64, f64)> = p.iter().zip(&w).map(|(p, w)| (p.ln(), (1.0 - p).ln(), (w + 1e-300).ln())).collect();
        let tr: Vec<Vec<(f64, f64)>> = p.iter().map(|&p| if d.min == 0 { vec![] } else { d.ns.iter().map(|&n| trunc(n, p, d.min)).collect() }).collect();
        let (mut nw, mut num, mut den, mut ll) = (vec![0.0; kk], vec![0.0; kk], vec![0.0; kk], 0.0);
        for &(k, ni, wt, lc) in &d.g {
            let n = d.ns[ni];
            let mut mx = f64::NEG_INFINITY;
            for c in 0..kk {
                r[c] = lc + k as f64 * lp[c].0 + (n - k) as f64 * lp[c].1 + lp[c].2;
                if d.min > 0 { r[c] -= (1.0 - tr[c][ni].0).ln(); }
                if r[c] > mx { mx = r[c]; }
            }
            let mut s = 0.0;
            for c in 0..kk { r[c] = (r[c] - mx).exp(); s += r[c]; }
            ll += wt * (mx + s.ln());
            for c in 0..kk {
                let z = wt * r[c] / s;
                nw[c] += z;
                let (mut a, mut b) = (k as f64, n as f64);
                if d.min > 0 { let (q, kq) = tr[c][ni]; a += kq / (1.0 - q); b += n as f64 * q / (1.0 - q); }
                num[c] += z * a; den[c] += z * b;
            }
        }
        if it == iters || ll - prev < 1e-7 { return (ll, f, w); }
        prev = ll;
        for c in 0..kk {
            w[c] = nw[c] / d.n;
            if den[c] > 0.0 { f[c] = (num[c] / den[c] / d.t).clamp(0.0, 1.0); }
        }
    }
    unreachable!()
}

fn fit(d: &D, k: usize, starts: &[Vec<f64>], nrand: usize, rng: &mut R) -> (f64, Vec<f64>, Vec<f64>) {
    let mut c: Vec<(f64, Vec<f64>, Vec<f64>)> = starts.iter().map(|s| em(d, s, None, 60)).collect();
    for _ in 0..nrand { let s: Vec<f64> = (0..k).map(|_| 0.02 + 0.98 * rng.u()).collect(); c.push(em(d, &s, None, 60)); }
    c.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    c.truncate(6);
    c.into_iter().map(|x| em(d, &x.1, Some(&x.2), 5000)).max_by(|a, b| a.0.partial_cmp(&b.0).unwrap()).unwrap()
}

/// order-preserving optimal matching, as in group_level.py; number of true CCFs matched within 0.05
fn found(t: &[f64], r: &[f64]) -> usize {
    let mut a = t.to_vec(); let mut b = r.to_vec();
    a.sort_by(|x, y| x.partial_cmp(y).unwrap()); b.sort_by(|x, y| x.partial_cmp(y).unwrap());
    if a.len() > b.len() { std::mem::swap(&mut a, &mut b); }
    let (n, m) = (a.len(), b.len());
    let mut f = vec![vec![f64::INFINITY; m + 1]; n + 1];
    f[0] = vec![0.0; m + 1];
    for i in 1..=n { for j in i..=m { f[i][j] = f[i][j - 1].min(f[i - 1][j - 1] + (a[i - 1] - b[j - 1]).abs()); } }
    let (mut i, mut j, mut c) = (n, m, 0);
    while i > 0 {
        if j > i && f[i][j] == f[i][j - 1] { j -= 1; } else { if (a[i - 1] - b[j - 1]).abs() <= 0.05 { c += 1; } i -= 1; j -= 1; }
    }
    c
}

fn run(cell: &str) -> String {
    let mut out = String::new();
    for (mode, min) in [("allreads", 0usize), ("HP", 0), ("HP", 1), ("HP", 3)] {
        let mut rng = R(20261225);
        let (mut fa, mut bic_ok, mut bic1, mut aic_ok, mut aic1, mut kept, mut kb, mut ka) = (0, 0, 0, 0, 0, 0.0, 0, 0);
        let mut det = String::new();
        let mut better = 0;
        for s in 1..=10 {
            let w = format!("{ROOT}/{cell}/work/in{s}");
            let tt = rd(&format!("{w}/truth_tree.tsv"));
            let mut ccf: Vec<f64> = tt.iter().map(|r| r[2].parse().unwrap()).collect();
            ccf.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let rows = rd(&format!("{w}/data_hp.tsv"));
            let t: f64 = rows[0][7].parse().unwrap();
            let obs: Vec<(usize, usize)> = rows.iter().map(|r| {
                let g = |i: usize| r[i].parse::<usize>().unwrap();
                if mode == "allreads" { (g(3), g(2) + g(3)) } else if r[8] == "HP1" { (g(12), g(11) + g(12)) } else { (g(14), g(13) + g(14)) }
            }).collect();
            let d = build(&obs, if mode == "allreads" { t / 2.0 } else { t }, min);
            kept += d.n;
            let k = ccf.len();
            let mut fits = vec![];
            for kc in 1..=k + 2 {
                let mut st = vec![];
                if kc == k { st.push(ccf.clone()); }
                if kc + 1 == k { for i in 0..k - 1 { let mut c = ccf.clone(); c[i] = (c[i] + c[i + 1]) / 2.0; c.remove(i + 1); st.push(c); } }
                fits.push(fit(&d, kc, &st, 60, &mut rng));
            }
            let only_truth = fit(&d, k, &[ccf.clone()], 0, &mut rng);
            if fits[k - 1].0 > only_truth.0 + 0.5 { better += 1; }
            fa += found(&ccf, &fits[k - 1].1);
            let pick = |pen: f64| -> usize { (1..=k + 2).min_by(|&a, &b| { let c = |x: usize| -2.0 * fits[x - 1].0 + pen * (2 * x - 1) as f64; c(a).partial_cmp(&c(b)).unwrap() }).unwrap() };
            let (b, a) = (pick(d.n.ln()), pick(2.0));
            kb += b; ka += a;
            if b == k { bic_ok += 1; } if b.abs_diff(k) <= 1 { bic1 += 1; }
            if a == k { aic_ok += 1; } if a.abs_diff(k) <= 1 { aic1 += 1; }
            det += &format!(" {:.1}", 2.0 * (fits[k - 1].0 - fits[k - 2].0));
        }
        out += &format!("{cell:<13} {mode:<8} alt>={min} SNVs {:>6.1} | K known found {:.2} | BIC exact {bic_ok} within1 {bic1} meanK {:.1} | AIC exact {aic_ok} within1 {aic1} meanK {:.1} | better optimum than truth start {better}\n      2dLL(K vs K-1):{det}\n",
            kept / 10.0, fa as f64 / 10.0, kb as f64 / 10.0, ka as f64 / 10.0);
    }
    out
}

fn main() {
    let cells = ["c02_depth30", "c01_center", "c03_depth120", "c04_depth400", "c07_pur0.7", "c09_clone8", "c08_clone3"];
    let mut hs = vec![];
    for c in &cells[..6] { let c = c.to_string(); hs.push(thread::spawn(move || run(&c))); }
    for h in hs { print!("{}", h.join().unwrap()); }
    print!("{}", run(cells[6]));
}
