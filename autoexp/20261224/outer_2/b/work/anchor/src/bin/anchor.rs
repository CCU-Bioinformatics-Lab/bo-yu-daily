//! anchor <set> <first N> <threads> <p> <sd>：每個非主幹 clone 以機率 p 自己丟一大段（HP 深度比量到 CCF×purity，誤差 sd），
//! 放進 T1 的似然，重算群數。p = 0 就是 T1。真值只用來產生這個觀測和評分。
use exp::mix::*;
use exp::sets::*;
use exp::smc::*;
use exp::*;
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (set, p, sd): (&str, f64, f64) = (&a[0], a[3].parse().unwrap(), a[4].parse().unwrap());
    let mut list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    list.truncate(a[1].parse().unwrap());
    let r = parallel(&list, a[2].parse().unwrap(), |i| {
        let seed: u64 = i["seed"].parse().unwrap();
        let w = dir(set, seed);
        let mut d = load(&format!("{w}/in"), false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        let full = parents(&format!("{w}/in/truth_tree.tsv")).unwrap();
        let rho: f64 = i["purity"].parse().unwrap();
        let mut t: Vec<(String, String, f64)> = table(&format!("{w}/in/truth_tree.tsv")).unwrap().into_iter().map(|r| (r["clone"].clone(), r["parent"].clone(), r["true_ccf"].parse().unwrap())).collect();
        t.sort_by(|x, y| x.0.cmp(&y.0));
        let mut g = Rng::new(seed ^ 0x5EED);
        for (_, up, c) in &t {
            let (u, e) = (g.unit(), g.normal());
            if up != "root" && u < p {
                d.anchor.push(((c * rho + sd * e).max(0.0), sd));
            }
        }
        let n = d.anchor.len();
        let copy = d.anchor.clone();
        if let Some(q) = d.pre.as_mut() {
            q.purity_sd = PURITY_SD;
            q.anchor = copy;
        }
        let o = Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 };
        let f = fit(&d, &o);
        let seen = f.seen(&d, 5, seed);
        let (k, conf, _) = seen.iter().max_by(|x, y| x.1.total_cmp(&y.1)).unwrap().clone();
        let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let names: Vec<String> = table(&format!("{w}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        let base = grade(&clone, &full, &names, &answer(&format!("{w}/T1")).unwrap());
        let (up, down) = (k.abs_diff(base.k5).min(k.abs_diff(base.k1)), base.off);
        (seed, n, base.k5, k, conf, up, base.k, down, i["min_gap"].parse::<f64>().unwrap())
    });
    println!("seed\tevents\ttrue_k\tk\tpost\toff\tT1_k\tT1_off\tmin_gap");
    r.iter().for_each(|x| println!("{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{:.4}", x.0, x.1, x.2, x.3, x.4, x.5, x.6, x.7, x.8));
    let n = |f: &dyn Fn(&(u64, usize, usize, usize, f64, usize, usize, usize, f64)) -> bool| r.iter().filter(|x| f(x)).count();
    let (b, c) = (n(&|x| x.5 == 0 && x.7 > 0), n(&|x| x.5 > 0 && x.7 == 0));
    println!("## p {p} sd {sd}: K right T1 {} -> {} of {} (better {b} worse {c}, p {:.3}); off <= 1: {} -> {}; too many {} -> {}; trees with an event {}", n(&|x| x.7 == 0), n(&|x| x.5 == 0), r.len(), sign(b, c), n(&|x| x.7 <= 1), n(&|x| x.5 <= 1), n(&|x| x.6 > x.2), n(&|x| x.3 > x.2), n(&|x| x.1 > 0));
    for (lo, hi) in [(0.0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 1.0)] {
        println!("##   min CCF gap {lo}-{hi}: {} -> {} of {}", n(&|x| x.8 >= lo && x.8 < hi && x.7 == 0), n(&|x| x.8 >= lo && x.8 < hi && x.5 == 0), n(&|x| x.8 >= lo && x.8 < hi));
    }
}
