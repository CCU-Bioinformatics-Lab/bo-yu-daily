//! living <set> <first N> <threads>：把問題改成「有幾個 clone 各自有 ≥ δ 的活細胞」。
//! 只有一個子代、而且專屬細胞 < δ 的父群，和子代算同一群（真值與每個後驗粒子用同一條規則）；後驗在這個定義下重新加總。
use exp::mix::*;
use exp::sets::*;
use exp::smc::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};
fn count(par: &[usize], ccf: &[f64], d: f64) -> usize {
    // 有幾個「只有一個子代、專屬細胞 < δ」的父群就少幾群
    let k = par.len();
    k - (0..k).filter(|&p| { let c: Vec<usize> = (0..k).filter(|&c| par[c] == p).collect(); c.len() == 1 && ccf[p] - ccf[c[0]] < d }).count()
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let cut = [0.0, 0.02, 0.05, 0.1];
    let s: Vec<u64> = seeds(&a[0]).unwrap().into_iter().take(a[1].parse().unwrap()).collect();
    let r = parallel(&s, a[2].parse().unwrap(), |&seed| {
        let x = format!("{}/in", dir(&a[0], seed));
        let mut d = load(&x, false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        if let Some(q) = d.pre.as_mut() { q.purity_sd = PURITY_SD; }
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
        let mut g = Rng::new(seed ^ 0x5EED);
        let mut m = vec![BTreeMap::<usize, f64>::new(); cut.len()];
        for (p, q) in f.posterior().iter().zip(&f.particles) {
            if *p < 1e-6 { continue; }
            for z in q {
                let t = z.t.reduce(&visible(&d, &z.t, 5, &mut g));
                let c = t.ccf();
                cut.iter().zip(&mut m).for_each(|(e, m)| *m.entry(count(&t.par, &c, *e)).or_default() += p / q.len() as f64);
            }
        }
        let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let ccf: HashMap<String, f64> = table(&format!("{x}/truth_tree.tsv")).unwrap().into_iter().map(|r| (r["clone"].clone(), r["true_ccf"].parse().unwrap())).collect();
        let mut n: HashMap<String, usize> = HashMap::new();
        d.names.iter().for_each(|i| *n.entry(clone[i].clone()).or_default() += 1);
        let full = parents(&format!("{x}/truth_tree.tsv")).unwrap();
        let t: Vec<(Vec<usize>, Vec<f64>)> = [5, 1].iter().map(|&w| {
            let t = prune(&full, &n, w);
            let id: Vec<&String> = t.keys().collect();
            (id.iter().map(|c| id.iter().position(|y| **y == t[*c]).unwrap_or(ROOT)).collect(), id.iter().map(|c| ccf[*c]).collect())
        }).collect();
        cut.iter().zip(&m).map(|(e, m)| {
            let (k, p) = m.iter().max_by(|x, y| x.1.total_cmp(y.1)).unwrap();
            let map0 = *m0(&m_first(&m)).0;
            (count(&t[0].0, &t[0].1, *e), count(&t[1].0, &t[1].1, *e), *k, *p, map0)
        }).collect::<Vec<_>>()
    });
    for (i, e) in cut.iter().enumerate() {
        let v: Vec<_> = r.iter().map(|x| x[i]).collect();
        let base: Vec<usize> = r.iter().map(|x| x[0].2).collect();
        let ok = v.iter().filter(|x| x.2 == x.0 || x.2 == x.1).count();
        let near = v.iter().filter(|x| x.2.abs_diff(x.0).min(x.2.abs_diff(x.1)) <= 1).count();
        let same = v.iter().zip(&base).filter(|(x, b)| **b == x.0 || **b == x.1).count();
        let guess = (1..8).map(|g| v.iter().filter(|x| g == x.0 || g == x.1).count()).max().unwrap();
        let sure = v.iter().filter(|x| x.3 >= 0.8).count();
        println!("min living cells {e}: right {ok} of {}  off<=1 {near}  (T1 answer unchanged, scored the same way: {same}; best constant answer {guess}; post >= 0.8: {} right of {sure}; too many {}, too few {})", v.len(), v.iter().filter(|x| x.3 >= 0.8 && (x.2 == x.0 || x.2 == x.1)).count(), v.iter().filter(|x| x.2 > x.0.max(x.1)).count(), v.iter().filter(|x| x.2 < x.0.min(x.1)).count());
    }
}
fn m_first(m: &BTreeMap<usize, f64>) -> Vec<(usize, f64)> { m.iter().map(|x| (*x.0, *x.1)).collect() }
fn m0(v: &[(usize, f64)]) -> (&usize, &f64) { let x = v.iter().max_by(|x, y| x.1.total_cmp(&y.1)).unwrap(); (&x.0, &x.1) }
