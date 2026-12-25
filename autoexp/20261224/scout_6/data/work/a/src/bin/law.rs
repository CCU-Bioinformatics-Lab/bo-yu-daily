// Expected evidence 2*N*KL(two clones | best single clone) for every pair of CCF-adjacent clones, as a function of depth.
use std::collections::HashMap;
use std::fs;
fn lg(x: f64) -> f64 {
    let c = [676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if x < 0.5 { return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - lg(1.0 - x); }
    let x = x - 1.0; let mut a = 0.99999999999980993; let t = x + 7.5;
    for (i, v) in c.iter().enumerate() { a += v / (x + i as f64 + 1.0); }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}
fn pmf(n: usize, p: f64, rho: f64) -> Vec<f64> {
    let p = p.clamp(1e-3, 0.999); let nf = n as f64;
    (0..=n).map(|k| { let k = k as f64; let c = lg(nf + 1.0) - lg(k + 1.0) - lg(nf - k + 1.0);
        if rho == 0.0 { (c + k * p.ln() + (nf - k) * (1.0 - p).ln()).exp() }
        else { let s = (1.0 - rho) / rho; let (a, b) = (p * s, (1.0 - p) * s); (c + lg(k + a) + lg(nf - k + b) - lg(nf + s) - lg(a) - lg(b) + lg(s)).exp() } }).collect()
}
fn ev(n: usize, p1: f64, p2: f64, n1: f64, n2: f64, rho: f64) -> f64 {
    let w = n1 / (n1 + n2);
    let (a, b, m) = (pmf(n, p1, rho), pmf(n, p2, rho), pmf(n, w * p1 + (1.0 - w) * p2, rho));
    2.0 * (n1 + n2) * (0..=n).map(|k| { let f = w * a[k] + (1.0 - w) * b[k]; if f < 1e-14 || m[k] < 1e-300 { 0.0 } else { f * (f / m[k]).ln() } }).sum::<f64>()
}
fn main() {
    let depths = [30usize, 40, 60, 120, 160, 300, 400, 1000, 2000, 4000];
    let mut ok: HashMap<(usize, usize), (usize, usize)> = HashMap::new();
    for s in 1..=10 {
        let w = format!("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/c04_depth400/work/in{s}");
        let rd = |f: &str| -> Vec<Vec<String>> { fs::read_to_string(format!("{w}/{f}")).unwrap().lines().skip(1).map(|l| l.split('\t').map(|x| x.to_string()).collect()).collect() };
        let mut cnt: HashMap<String, f64> = HashMap::new();
        for r in rd("truth.tsv") { *cnt.entry(r[1].clone()).or_default() += 1.0; }
        let mut c: Vec<(f64, f64, String, String)> = rd("truth_tree.tsv").into_iter().map(|r| (r[2].parse().unwrap(), cnt.get(&r[0]).copied().unwrap_or(0.0), r[0].clone(), r[1].clone())).collect();
        c.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        println!("tree {s}: {}", c.iter().map(|x| format!("{:.3}({:.0})", x.0, x.1)).collect::<Vec<_>>().join(" "));
        for (ri, rho) in [0.0, 0.005].iter().enumerate() {
            let mut line = format!("   rho {rho}: weakest-pair evidence");
            for d in depths {
                let e: Vec<f64> = (0..c.len() - 1).map(|i| ev(d / 2, 0.9 * c[i].0, 0.9 * c[i + 1].0, c[i].1, c[i + 1].1, *rho)).collect();
                let bad = e.iter().filter(|x| **x < 13.8).count();
                let z = ok.entry((ri, d)).or_default();
                if bad == 0 { z.0 += 1; } if bad <= 1 { z.1 += 1; }
                line += &format!(" {}x:{:.1}", d, e.iter().cloned().fold(f64::INFINITY, f64::min));
            }
            println!("{line}");
        }
    }
    for (ri, rho) in [0.0, 0.005].iter().enumerate() {
        println!("rho {rho}: trees with every pair >= 13.8 / at most one pair below");
        for d in depths { let z = ok[&(ri, d)]; println!("   {d}x  {} / {}", z.0, z.1); }
    }
}
