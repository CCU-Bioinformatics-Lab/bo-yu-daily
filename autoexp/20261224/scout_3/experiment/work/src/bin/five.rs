//! 20261208: cluster count of the pre-clustering at depth 60/120/240 and with AIC, against the true CCFs in score/per_run.tsv
use std::collections::{BTreeMap, BTreeSet};
const D: &str = "/bip8_disk/boyu114/main_work/autoexp/20261208";

fn k_of(dir: &str, s: u32) -> Option<usize> {
    let t = std::fs::read_to_string(format!("{D}/{dir}/clusters_s{s}.tsv")).ok()?;
    Some(t.lines().skip(1).filter_map(|l| l.split('\t').nth(2)).collect::<BTreeSet<_>>().len())
}
fn truth(dir: &str) -> BTreeMap<u32, Vec<f64>> {
    let t = std::fs::read_to_string(format!("{D}/{dir}/score/per_run.tsv")).unwrap();
    t.lines().skip(1).map(|l| {
        let c: Vec<&str> = l.split('\t').collect();
        let mut v: Vec<f64> = c[10].split(',').map(|x| x.parse().unwrap()).collect();
        v.sort_by(|a, b| b.total_cmp(a));
        (c[0].parse().unwrap(), v)
    }).collect()
}
fn rates(dir: &str) -> BTreeMap<u32, Vec<f64>> {
    std::fs::read_to_string(format!("{D}/{dir}/precluster.txt")).unwrap_or_default().lines().filter_map(|l| {
        let s = l.split(' ').next()?.parse().ok()?;
        Some((s, l.split("rates=").nth(1)?.split(' ').next()?.split(',').map(|x| x.parse().unwrap()).collect()))
    }).collect()
}
/// Number of true clones when neighbours closer than g count as one.
fn merged(c: &[f64], g: f64) -> usize { 1 + c.windows(2).filter(|w| w[0] - w[1] >= g - 1e-9).count() }

fn main() {
    let t5 = truth("run_5clone_pre");
    println!("5 clones, trees with truth: {}", t5.len());
    for d in ["run_5clone_pre", "run_v12_c5", "run_5clone_d120", "run_5clone_d240"] {
        let r = rates(d);
        let (mut ok, mut one, mut over, mut n, mut fit, mut m) = (0, 0, 0, 0, 0, [0; 5]);
        for (s, c) in &t5 {
            let Some(k) = k_of(d, *s) else { continue };
            n += 1;
            ok += (k == c.len()) as u32;
            one += (k.abs_diff(c.len()) <= 1) as u32;
            over += (k > c.len()) as u32;
            for (i, g) in [0.02, 0.03, 0.05, 0.08, 0.10].iter().enumerate() { m[i] += (k == merged(c, *g)) as u32; }
            if k == c.len() {
                if let Some(r) = r.get(s) {
                    if r.iter().zip(c).all(|(a, b)| (a - b).abs() <= 0.05) { fit += 1; } else { println!("    {d} s{s}: 5 groups, other CCFs: true {c:?} fitted {r:?}"); }
                }
            }
        }
        println!("{d:<16} n {n}, right {ok} (all CCFs within 0.05: {fit}), off by <= 1 {one}, too many {over} | right when true clones closer than 0.02/0.03/0.05/0.08/0.10 count as one: {m:?}");
    }
    for (s, c) in &t5 {
        let ks: Vec<usize> = ["run_5clone_pre", "run_5clone_d120", "run_5clone_d240"].iter().filter_map(|d| k_of(d, *s)).collect();
        println!("  s{s} true {c:?} smallest gap {:.2}, groups at 60/120/240x {ks:?}", c.windows(2).map(|w| w[0] - w[1]).fold(9.0, f64::min));
    }
    println!("3 clones, (n, right, too many, too few):");
    for (lab, b, a) in [("tuning", "run_v7_tune", "run_v12_tune"), ("holdout", "run_v7_hold", "run_v12_hold")] {
        let seeds: Vec<u32> = truth(b).keys().copied().collect();
        let f = |d: &str| {
            let v: Vec<usize> = seeds.iter().filter_map(|s| k_of(d, *s)).collect();
            (v.len(), v.iter().filter(|k| **k == 3).count(), v.iter().filter(|k| **k > 3).count(), v.iter().filter(|k| **k < 3).count())
        };
        println!("  {lab}: BIC {:?}  AIC {:?}", f(b), f(a));
    }
}
