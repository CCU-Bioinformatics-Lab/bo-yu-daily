//! kinds <set> <arm>：答錯的樹，最難分那對真 clone 是上下關係還是分支、CCF 差、小的那群有幾個 SNV。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    for q in &a {
    let (set, arm) = q.split_once(':').unwrap();
    let l = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    let r: Vec<Option<(bool, bool, bool, f64, usize, i64)>> = parallel(&l, 4, |i| {
        let d = dir(set, i["seed"].parse().unwrap());
        let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).ok()?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).ok()?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        let full = parents(&format!("{d}/in/truth_tree.tsv")).ok()?;
        let ccf: HashMap<String, f64> = table(&format!("{d}/in/truth_tree.tsv")).ok()?.into_iter().map(|r| (r["clone"].clone(), r["true_ccf"].parse().unwrap())).collect();
        let s = grade(&clone, &full, &seen, &answer(&format!("{d}/{arm}")).ok()?);
        let up = |x: &str, y: &str| { let mut c = x.to_string(); while let Some(p) = full.get(&c) { if p == y { return true; } c = p.clone(); } false };
        let (x, y) = (&s.worst.0, &s.worst.1);
        if x.is_empty() { return None; }
        let n = |c: &str| seen.iter().filter(|m| clone[*m] == c).count();
        Some((s.k_ok, s.tree_ok, up(x, y) || up(y, x), (ccf[x] - ccf[y]).abs(), n(x).min(n(y)), s.k as i64 - s.k5 as i64))
    });
    let r: Vec<_> = r.into_iter().flatten().collect();
    println!("== {set} {arm}: scored {}, K right {}, too few {}, too many {}", r.len(), r.iter().filter(|x| x.0).count(), r.iter().filter(|x| !x.0 && x.5 < 0).count(), r.iter().filter(|x| !x.0 && x.5 >= 0).count());
    println!("too few, hardest pair:\tgap<0.01\t0.01-0.02\t0.02-0.05\t0.05-0.1\t>=0.1\tsmaller clone <16 SNVs");
    for (name, w) in [("ancestor-descendant", true), ("different branches", false)] {
        let v: Vec<_> = r.iter().filter(|x| !x.0 && x.5 < 0 && x.2 == w).collect();
        let c = |lo: f64, hi: f64| v.iter().filter(|x| x.3 >= lo && x.3 < hi).count();
        println!("{name} {}\t{}\t{}\t{}\t{}\t{}\t{}", v.len(), c(0.0, 0.01), c(0.01, 0.02), c(0.02, 0.05), c(0.05, 0.1), c(0.1, 2.0), v.iter().filter(|x| x.4 < 16).count());
    }
    }
}
