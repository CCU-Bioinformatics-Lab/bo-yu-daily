//! ghost <set:arm,…> <first N>：只有一個子代的非空父群，和子代的 CCF 差（＝只屬於父群的細胞）有多小；答錯集中在哪裡。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
/// (只有一個看得到的子代的父子對中最小的 CCF 差, 其他任兩群最小差, 最少的 SNV 數)；只算看得到 ≥ 5 個 SNV 的群
fn hard(d: &str) -> (f64, f64, usize) {
    let full = parents(&format!("{d}/in/truth_tree.tsv")).unwrap();
    let ccf: HashMap<String, f64> = table(&format!("{d}/in/truth_tree.tsv")).unwrap().into_iter().map(|r| (r["clone"].clone(), r["true_ccf"].parse().unwrap())).collect();
    let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let mut n: HashMap<String, usize> = HashMap::new();
    table(&format!("{d}/in/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1);
    let t = prune(&full, &n, 5);
    let (mut a, mut b) = (1.0f64, 1.0f64);
    let v: Vec<&String> = t.keys().collect();
    for (i, x) in v.iter().enumerate() {
        for y in &v[i + 1..] {
            let g = (ccf[*x] - ccf[*y]).abs();
            let kids = |p: &str| t.values().filter(|q| q.as_str() == p).count();
            let single = (t[*x] == **y && kids(y) == 1) || (t[*y] == **x && kids(x) == 1);
            if single { a = a.min(g) } else { b = b.min(g) }
        }
    }
    (a, b, t.keys().map(|c| n[c]).min().unwrap())
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let first: usize = a[1].parse().unwrap();
    for sa in a[0].split(',') {
        let (set, arm) = sa.split_once(':').unwrap();
        let s: Vec<u64> = seeds("dev.pe4").unwrap().into_iter().take(first).collect();
        let r = parallel(&s, 4, |seed| {
            let d = dir(set, *seed);
            let h = hard(&d);
            let ok = answer(&format!("{d}/{arm}")).ok().map(|ans| {
                let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
                let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
                let g = grade(&clone, &parents(&format!("{d}/in/truth_tree.tsv")).unwrap(), &seen, &ans);
                (g.k_ok, g.k as i64 - g.k5 as i64)
            });
            (*seed, h, ok)
        });
        let done: Vec<_> = r.iter().filter(|x| x.2.is_some()).collect();
        println!("== {set} {arm}: {} trees, {} answered, K right {}", r.len(), done.len(), done.iter().filter(|x| x.2.unwrap().0).count());
        for (lo, hi) in [(0.0, 0.002), (0.002, 0.005), (0.005, 0.01), (0.01, 0.02), (0.02, 0.05), (0.05, 1.01)] {
            let q: Vec<_> = r.iter().filter(|x| x.1 .0 >= lo && x.1 .0 < hi).collect();
            println!("  only-child gap {lo}-{hi}: {} trees, K right {}", q.len(), q.iter().filter(|x| x.2.is_some_and(|y| y.0)).count());
        }
        for x in done.iter().filter(|x| !x.2.unwrap().0) {
            println!("    wrong {} K-true {}\tonly-child gap {:.4}\tother gap {:.4}\tfewest SNVs {}", x.0, x.2.unwrap().1, x.1 .0, x.1 .1, x.1 .2);
        }
    }
}
