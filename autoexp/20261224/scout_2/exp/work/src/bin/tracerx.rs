// TRACERx421: recompute rho(subclones, truncal), sign flip of clonal count within TMB tertiles, and per-region CCF gaps.
use scout2exp::*;
use std::collections::{BTreeMap, HashMap, HashSet};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tsv(&a[1]);
    let f = |r: &Vec<String>, c: &str| r[t.c(c)].parse::<f64>().ok();
    let mut v: Vec<(f64, f64, f64, f64, f64)> = vec![]; // nsub, truncal, clonal, TMB, branching
    for r in &t.r { if let (Some(p), Some(n)) = (f(r, "perc_subclonal"), f(r, "num_subclones")) {
        v.push((n, 1.0 - p, f(r, "clonal_tmb").unwrap_or(f64::NAN), f(r, "TMB").unwrap_or(f64::NAN), f(r, "branching_index").unwrap_or(f64::NAN)));
    } }
    let col = |v: &[(f64, f64, f64, f64, f64)], k: usize| -> Vec<f64> { v.iter().map(|x| [x.0, x.1, x.2, x.3, x.4][k]).collect() };
    println!("n={} rho(nsub,truncal)={:.3} rho(nsub,clonal_n)={:.3} rho(nsub,TMB)={:.3}", v.len(), spearman(&col(&v, 0), &col(&v, 1)), spearman(&col(&v, 0), &col(&v, 2)), spearman(&col(&v, 0), &col(&v, 3)));
    let mut tm = col(&v, 3);
    let (q1, q2) = (quant(&mut tm, 1.0 / 3.0), quant(&mut tm, 2.0 / 3.0));
    println!("TMB tertile cuts {q1:.0} {q2:.0}");
    for (n, lo, hi) in [("low", -1.0, q1), ("mid", q1, q2), ("high", q2, f64::MAX)] {
        let w: Vec<_> = v.iter().filter(|x| x.3 > lo && x.3 <= hi).cloned().collect();
        println!("TMB {n}\tn={}\trho(nsub,clonal_n)={:.3}\trho(nsub,truncal)={:.3}\trho(nsub,TMB)={:.3}", w.len(), spearman(&col(&w, 0), &col(&w, 2)), spearman(&col(&w, 0), &col(&w, 1)), spearman(&col(&w, 0), &col(&w, 3)));
    }
    println!("\n# rho(branching_index, truncal) by subclone bin");
    for (lo, hi) in [(0.0, 2.0), (3.0, 5.0), (6.0, 9.0), (10.0, 14.0), (15.0, 1e6)] {
        let w: Vec<_> = v.iter().filter(|x| x.0 >= lo && x.0 <= hi).cloned().collect();
        println!("{lo}-{hi}\tn={}\trho={:.3}", w.len(), spearman(&col(&w, 4), &col(&w, 1)));
    }
    // clones on the tree, per region
    let e = tsv(&format!("{}/tree_edges.tsv", a[2]));
    let mut node: HashSet<(String, String)> = HashSet::new();
    for r in &e.r { node.insert((r[0].clone(), r[1].clone())); node.insert((r[0].clone(), r[2].clone())); }
    let m = tsv(&format!("{}/tree_meta.tsv", a[2]));
    let trunk: HashMap<String, String> = m.r.iter().map(|r| (r[0].clone(), r[1].clone())).collect();
    let c = tsv(&format!("{}/cluster_ccf_region.tsv", a[2]));
    let mut reg: BTreeMap<(String, String), Vec<(f64, bool)>> = BTreeMap::new();
    for r in &c.r {
        let (cl, rg, tu) = (r[0].clone(), r[1].clone(), r[3].clone());
        let Ok(ccf) = r[2].parse::<f64>() else { continue };
        if !node.contains(&(tu.clone(), cl.clone())) { continue; }
        let tr = trunk.get(&tu) == Some(&cl);
        reg.entry((tu, rg)).or_default().push((ccf.min(100.0) / 100.0, tr));
    }
    for fold in [false, true] {
    println!("\n## clones with region CCF >= 0.95 folded into the trunk: {fold}");
    println!("\n# regions with a tree: {}; clones counted when region CCF >= 0.05 (trunk included, CCF capped at 1)", reg.len());
    println!("K\tregions\ttumours\tmin_gap_median\tgap<0.05\tgap<0.10\tnontrunk_CCF>=0.95\tmerged(<0.10)_K_right\toff_by_1\toff_by_2+\tmerged(<0.05)_right\toff1\toff2+");
    let mut by: BTreeMap<usize, Vec<(&String, Vec<(f64, bool)>)>> = BTreeMap::new();
    for ((tu, _), x) in &reg {
        let mut y: Vec<(f64, bool)> = x.iter().filter(|z| z.1 || (z.0 >= 0.05 && !(fold && z.0 >= 0.95))).cloned().collect();
        y.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap());
        by.entry(y.len().min(9)).or_default().push((tu, y));
    }
    let mut rows: Vec<(String, Vec<&(&String, Vec<(f64, bool)>)>)> = by.iter().map(|(k, v)| (if *k == 9 { "9+".into() } else { k.to_string() }, v.iter().collect())).collect();
    rows.push(("3-5".into(), by.iter().filter(|(k, _)| (3..=5).contains(*k)).flat_map(|(_, v)| v.iter()).collect()));
    for (k, v) in rows {
        if v[0].1.len() < 2 { println!("{k}\t{}", v.len()); continue; }
        let n = v.len() as f64;
        let gaps = |y: &Vec<(f64, bool)>| -> Vec<f64> { y.windows(2).map(|w| w[1].0 - w[0].0).collect() };
        let mut mg: Vec<f64> = v.iter().map(|x| gaps(&x.1).into_iter().fold(9.0, f64::min)).collect();
        let sh = |c: f64| mg.iter().filter(|g| **g < c - 1e-9).count() as f64 / n;
        let (s5, s10) = (sh(0.05), sh(0.10));
        let nt = v.iter().filter(|x| x.1.iter().any(|z| !z.1 && z.0 >= 0.95)).count() as f64 / n;
        let mut o = [[0usize; 3]; 2];
        for x in &v { for (i, c) in [0.10, 0.05].iter().enumerate() { let l = gaps(&x.1).iter().filter(|g| **g < c - 1e-9).count(); o[i][l.min(2)] += 1; } }
        let tus: HashSet<&String> = v.iter().map(|x| x.0).collect();
        println!("{k}\t{}\t{}\t{:.3}\t{s5:.3}\t{s10:.3}\t{nt:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}", v.len(), tus.len(), quant(&mut mg, 0.5),
            o[0][0] as f64 / n, o[0][1] as f64 / n, o[0][2] as f64 / n, o[1][0] as f64 / n, o[1][1] as f64 / n, o[1][2] as f64 / n);
    }
    }
}
