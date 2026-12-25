//! collapse <set:arm,…> <first N>：不重跑，只把已有答案的樹與真值樹用同一條規則收合（只有一個子代、專屬細胞 < δ 的父群併進子代），再比群數。
//! 對照：真值改成「隨機挑一樣多的非根 clone 併進親代」，答案照樣收合。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
const ROOT: usize = usize::MAX;
fn count(par: &[usize], ccf: &[f64], d: f64) -> usize {
    let k = par.len();
    k - (0..k).filter(|&p| { let c: Vec<usize> = (0..k).filter(|&c| par[c] == p).collect(); c.len() == 1 && ccf[p] - ccf[c[0]] < d }).count()
}
fn arr(t: &Parents, ccf: &HashMap<String, f64>) -> (Vec<usize>, Vec<f64>) {
    let id: Vec<&String> = t.keys().collect();
    (id.iter().map(|c| id.iter().position(|y| **y == t[*c]).unwrap_or(ROOT)).collect(), id.iter().map(|c| ccf[*c]).collect())
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    for sa in a[0].split(',') {
        let (set, arm) = sa.split_once(':').unwrap();
        let s: Vec<u64> = seeds("dev.pe4").unwrap().into_iter().take(a[1].parse().unwrap()).collect();
        let cut = [0.0, 0.01, 0.02, 0.05, 0.1];
        let r: Vec<Vec<(bool, bool, bool)>> = parallel(&s, 4, |seed| {
            let d = dir(set, *seed);
            let ccfs = |p: &str, id: &str, c: &str| -> HashMap<String, f64> { table(p).unwrap().into_iter().map(|r| (r[id].clone(), r[c].parse().unwrap())).collect() };
            let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
            let mut n: HashMap<String, usize> = HashMap::new();
            table(&format!("{d}/in/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1);
            let full = parents(&format!("{d}/in/truth_tree.tsv")).unwrap();
            let tc = ccfs(&format!("{d}/in/truth_tree.tsv"), "clone", "true_ccf");
            let (t5, t1) = (arr(&prune(&full, &n, 5), &tc), arr(&prune(&full, &n, 1), &tc));
            let ans = answer(&format!("{d}/{arm}")).unwrap();
            let mut used: HashMap<String, usize> = HashMap::new();
            ans.cluster.values().for_each(|c| *used.entry(c.clone()).or_default() += 1);
            let q = arr(&prune(&ans.tree, &used, 1), &ccfs(&format!("{d}/{arm}/tree.tsv"), "clone", "ccf"));
            cut.iter().map(|e| {
                let (k, a, b) = (count(&q.0, &q.1, *e), count(&t5.0, &t5.1, *e), count(&t1.0, &t1.1, *e));
                (k == a || k == b, k.abs_diff(a).min(k.abs_diff(b)) <= 1, a < t5.0.len())
            }).collect()
        });
        println!("== {set} {arm} ({} trees)", r.len());
        for (i, e) in cut.iter().enumerate() {
            let c = |f: &dyn Fn(&(bool, bool, bool)) -> bool| r.iter().filter(|x| f(&x[i])).count();
            println!("  min living cells {e}: right {}  off<=1 {}  (trees whose true number changed {}, right among them {})", c(&|x| x.0), c(&|x| x.1), c(&|x| x.2), c(&|x| x.2 && x.0));
        }
    }
}
