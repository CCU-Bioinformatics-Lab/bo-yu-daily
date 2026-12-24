//! truthfit <set> <arm> [同時幾個] [只看前 N 棵] [--joint-seen]：把真值參數代進同一個似然，和方法選的答案比。
//! 真值的對數似然遠高於答案（差 > 每多一群約 10 的代價），表示抽樣沒找到，不是資料不夠。只供診斷，會讀真值。
use exp::mix::*;
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

/// 由 (clone, 親代, CCF) 與每群 SNV 數組成參數。
fn theta(rows: &[(String, String, f64)], n: &HashMap<String, f64>, rho: f64) -> Theta {
    let at: HashMap<&str, usize> = rows.iter().enumerate().map(|(i, r)| (r.0.as_str(), i)).collect();
    let par: Vec<usize> = rows.iter().map(|r| at.get(r.1.as_str()).copied().unwrap_or(ROOT)).collect();
    let mut pi: Vec<f64> = (0..rows.len()).map(|j| (rows[j].2 - (0..rows.len()).filter(|&c| par[c] == j).map(|c| rows[c].2).sum::<f64>()).max(1e-6)).collect();
    let s: f64 = pi.iter().sum();
    pi.iter_mut().for_each(|x| *x /= s);
    let w: Vec<f64> = rows.iter().map(|r| n.get(&r.0).copied().unwrap_or(0.0).max(1e-3)).collect();
    let s: f64 = w.iter().sum();
    Theta { pi, w: w.iter().map(|x| x / s).collect(), par, rho }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let joint = a.iter().any(|x| x == "--joint-seen");
    let (set, arm) = (&a[0], &a[1]);
    let jobs = a.get(2).map_or(8, |x| x.parse().unwrap());
    let first = a.get(3).map_or(usize::MAX, |x| x.parse().unwrap());
    let mut l = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    l.truncate(first);
    let l: Vec<Rec> = l.into_iter().filter(|r| std::path::Path::new(&format!("{}/{arm}/clusters.tsv", dir(set, r["seed"].parse().unwrap()))).exists()).collect();
    let r: Vec<(String, bool, f64, usize, usize)> = parallel(&l, jobs, |r| {
        let d = dir(set, r["seed"].parse().unwrap());
        let mut x = load(&format!("{d}/in"), false, 1e-6, false).unwrap();
        x.joint = joint;
        let mut n: HashMap<String, f64> = HashMap::new();
        for t in table(&format!("{d}/in/truth.tsv")).unwrap() {
            if x.names.contains(&t["mutation_id"]) {
                *n.entry(t["clone"].clone()).or_default() += 1.0;
            }
        }
        let rows: Vec<(String, String, f64)> = table(&format!("{d}/in/truth_tree.tsv")).unwrap().iter().map(|t| (t["clone"].clone(), t["parent"].clone(), t["true_ccf"].parse().unwrap())).collect();
        let truth = theta(&rows, &n, r["purity"].parse::<f64>().unwrap().min(1.0 - 1e-9));
        let rows: Vec<(String, String, f64)> = table(&format!("{d}/{arm}/tree.tsv")).unwrap().iter().map(|t| (t["clone"].clone(), t["parent"].clone(), t["ccf"].parse().unwrap())).collect();
        let share: HashMap<String, f64> = table(&format!("{d}/{arm}/tree.tsv")).unwrap().iter().map(|t| (t["clone"].clone(), t["share"].parse::<f64>().unwrap())).collect();
        let post = std::fs::read_to_string(format!("{d}/{arm}/post.tsv")).unwrap();
        let rho: f64 = post.lines().find_map(|l| l.strip_prefix("# purity\t")).unwrap().split('\t').nth(1).unwrap().parse().unwrap();
        let mine = theta(&rows, &share, rho.min(1.0 - 1e-9));
        let (kt, ka) = (n.values().filter(|x| **x >= 5.0).count(), rows.len());
        let (lt, lm) = (x.fast(&truth), x.fast(&mine));
        (format!("{}\ttrue {kt}\tanswer {ka}\tlnL true {lt:.1}\tlnL answer {lm:.1}\tdiff {:.1}", r["seed"], lt - lm), kt == ka, lt - lm, kt, ka)
    });
    let mut wrong: Vec<_> = r.iter().filter(|x| !x.1).collect();
    wrong.sort_by(|a, b| b.2.total_cmp(&a.2));
    wrong.iter().for_each(|x| println!("{}", x.0));
    // 每多一群大約要付的代價：樹、比例、群大小各一個參數，取 10
    let miss = |x: &&(String, bool, f64, usize, usize)| x.2 > 10.0 * (x.3 as f64 - x.4 as f64).max(0.5);
    println!("{} trees, wrong {}; truth is clearly better than the answer (the sampler missed it) in {}; among right trees {}", r.len(), wrong.len(), r.iter().filter(|x| !x.1).filter(miss).count(), r.iter().filter(|x| x.1).filter(miss).count());
}
