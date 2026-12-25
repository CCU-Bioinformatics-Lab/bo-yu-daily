//! TRACERx: is "child lost it, parent kept it" one-way?  usage: reverse <derived_tsv> [min purity]
use std::collections::{BTreeMap, BTreeSet, HashMap};
use subclonal_loss::*;

type Seg = (u32, u64, u64);
#[derive(Default)]
struct Region { ccf: HashMap<String, f64>, minor: HashMap<Seg, f64>, purity: f64 }

/// Mb with the rarer haplotype < 0.3 in all of `gone` and > 0.7 in all of `kept`.
fn loss(gone: &[&Region], kept: &[&Region]) -> f64 {
    let all = |x: &[&Region], s: &Seg, ok: &dyn Fn(f64) -> bool| x.iter().all(|r| r.minor.get(s).map_or(false, |m| ok(*m)));
    gone[0].minor.keys().filter(|s| all(gone, s, &|m| m < 0.3) && all(kept, s, &|m| m > 0.7)).map(|s| (s.2 - s.1) as f64 / 1e6).sum()
}
fn below(ch: &HashMap<&str, Vec<&str>>, x: &str) -> BTreeSet<String> {
    let (mut out, mut todo) = (BTreeSet::new(), vec![x.to_string()]);
    while let Some(y) = todo.pop() {
        for c in ch.get(y.as_str()).into_iter().flatten() { if out.insert(c.to_string()) { todo.push(c.to_string()); } }
    }
    out
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mp: f64 = a.get(2).map_or(0.2, |x| x.parse().unwrap());
    let mut reg: BTreeMap<String, BTreeMap<String, Region>> = BTreeMap::new();
    let t = Table::read(&format!("{}/cluster_ccf_region.tsv", a[1]));
    let (c, r, p, u) = (t.i("cluster"), t.i("region"), t.i("ccf_pct"), t.i("tumour_id"));
    for x in &t.rows { reg.entry(x[u].clone()).or_default().entry(x[r].replace('.', "-")).or_default().ccf.insert(x[c].clone(), num(&x[p]).unwrap_or(f64::NAN)); }
    let t = Table::read(&format!("{}/scna_region.tsv", a[1]));
    let (u, s, c, b, e, f, m) = (t.i("tumour_id"), t.i("sample"), t.i("chr"), t.i("startpos"), t.i("endpos"), t.i("ACF"), t.i("nBraw"));
    for x in &t.rows {
        let Some(q) = reg.get_mut(&x[u]).and_then(|y| y.get_mut(&x[s])) else { continue };
        q.purity = num(&x[f]).unwrap_or(0.0);
        if let Some(v) = num(&x[m]) { q.minor.insert((x[c].parse().unwrap(), num(&x[b]).unwrap() as u64, num(&x[e]).unwrap() as u64), v); }
    }
    let t = Table::read(&format!("{}/tree_edges.tsv", a[1]));
    let mut tree: BTreeMap<&str, Vec<(&str, &str)>> = BTreeMap::new();
    for x in &t.rows { if x[1] != x[2] { tree.entry(&x[0]).or_default().push((&x[1], &x[2])); } }
    // Parent regions are kept only if no clone outside the parent's own ancestor line reaches `lim` % there.
    let lims = [f64::INFINITY, 90.0, 50.0, 10.0, 1.0];
    let mut res: Vec<[Vec<f64>; 4]> = vec![Default::default(); lims.len()];
    let mut ctl: [Vec<f64>; 2] = Default::default();
    for (tum, rs) in &reg {
        let ok: Vec<&Region> = rs.values().filter(|r| r.purity >= mp && !r.minor.is_empty()).collect();
        if ok.len() < 2 { continue; }
        let at = |r: &Region, c: &str| r.ccf.get(c).copied().unwrap_or(f64::NAN);
        let none = vec![];
        let ed = tree.get(tum.as_str()).unwrap_or(&none);
        let mut ch: HashMap<&str, Vec<&str>> = HashMap::new();
        ed.iter().for_each(|(p, c)| ch.entry(p).or_default().push(c));
        let nodes: BTreeSet<&str> = ed.iter().flat_map(|(p, c)| [*p, *c]).collect();
        for (p, c) in ed {
            let plus: Vec<&Region> = ok.iter().copied().filter(|r| at(r, c) >= 90.0).collect();
            let minus: Vec<&Region> = ok.iter().copied().filter(|r| at(r, p) >= 90.0 && at(r, c) <= 5.0).collect();
            if plus.is_empty() || minus.is_empty() { continue; }
            let line: BTreeSet<&str> = nodes.iter().copied().filter(|n| n == p || below(&ch, n).contains(*p)).collect();
            for (i, lim) in lims.iter().enumerate() {
                let pure: Vec<&Region> = minus.iter().copied().filter(|r| nodes.iter().filter(|n| !line.contains(*n)).all(|n| !(at(r, n) >= *lim))).collect();
                if pure.is_empty() { continue; }
                res[i][0].push(loss(&plus, &pure));
                res[i][1].push(loss(&pure, &plus));
                res[i][2].push(loss(&plus[..1], &pure[..1]));
                res[i][3].push(loss(&pure[..1], &plus[..1]));
            }
        }
        let sig = |r: &Region, l: f64| nodes.iter().filter(|n| at(r, n) >= l).copied().collect::<Vec<_>>();
        for i in 0..ok.len() { for j in i + 1..ok.len() {
            if sig(ok[i], 90.0).is_empty() || sig(ok[i], 90.0) != sig(ok[j], 90.0) { continue; }
            for (x, y) in [(i, j), (j, i)] {
                let l = loss(&ok[x..=x], &ok[y..=y]);
                ctl[0].push(l);
                if sig(ok[i], 5.0) == sig(ok[j], 5.0) { ctl[1].push(l); }
            }
        } }
    }
    let k = |v: &Vec<f64>| rate(v.iter().filter(|x| **x >= 30.0).count(), v.len());
    println!("purity >= {mp}; share with >= 30 Mb");
    for (i, l) in lims.iter().enumerate() {
        println!("other clones in the parent region < {l:>3} %: all regions, child lost {:<22} parent-only lost {:<22} | one region each, child lost {:<22} parent-only lost {}", k(&res[i][0]), k(&res[i][1]), k(&res[i][2]), k(&res[i][3]));
    }
    println!("control, same clones at >= 90 %: {}; and the same clones at >= 5 %: {}", k(&ctl[0]), k(&ctl[1]));
}
