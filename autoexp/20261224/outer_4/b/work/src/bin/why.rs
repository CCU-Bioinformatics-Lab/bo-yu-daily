//! why <工作資料夾> <arm> <seed,…>：anchor 答錯的樹：抽樣漏掉（真值似然明顯較高、或重複差大）還是資料沒差別；計群規則（≥ 5 個 SNV／≥ 1 個）差多少。只供診斷，會讀真值。
use exp::{mix::*, sets::*, smc::*, *};
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let t0 = std::time::Instant::now();
    let seeds: Vec<u64> = a[2].split(',').map(|x| x.parse().unwrap()).collect();
    let info: HashMap<String, Rec> = table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap().into_iter().map(|r| (r["seed"].clone(), r)).collect();
    let r = parallel(&seeds, 4, |&seed| {
        if t0.elapsed().as_secs() > 95 { return format!("{seed}\tskipped") }
        let mut d = load(&format!("{}/{}/s{seed}/in", a[0], a[1]), false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        d.joint = true;
        if let Some(p) = d.pre.as_mut() { p.purity_sd = PURITY_SD }
        let src = format!("{}/in", dir("dev.pe4", seed));
        let clone: HashMap<String, String> = table(&format!("{src}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let rows: Vec<(String, String, f64)> = table(&format!("{src}/truth_tree.tsv")).unwrap().iter().map(|t| (t["clone"].clone(), t["parent"].clone(), t["true_ccf"].parse().unwrap())).collect();
        let count = |c: &str| d.names.iter().filter(|m| clone.get(*m).is_some_and(|x| x == c)).count();
        let par: Vec<usize> = rows.iter().map(|x| rows.iter().position(|y| y.0 == x.1).unwrap_or(ROOT)).collect();
        let mut pi: Vec<f64> = (0..rows.len()).map(|j| (rows[j].2 - (0..rows.len()).filter(|&c| par[c] == j).map(|c| rows[c].2).sum::<f64>()).max(1e-6)).collect();
        let s: f64 = pi.iter().sum();
        pi.iter_mut().for_each(|x| *x /= s);
        let n: Vec<f64> = rows.iter().map(|x| count(&x.0) as f64 + (x.1 != "root") as u8 as f64).collect();
        let m: f64 = n.iter().sum();
        let truth = Theta { pi, w: n.iter().map(|x| x / m).collect(), par, rho: info[&seed.to_string()]["purity"].parse::<f64>().unwrap().min(1.0 - 1e-9) };
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
        let top = |min| { let v = f.seen(&d, min, seed); let x = v.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap(); (x.0, x.1) };
        let best = f.particles.iter().flatten().map(|p| d.fast(&p.t)).fold(f64::NEG_INFINITY, f64::max);
        let k = (0..f.z.len()).max_by(|&x, &y| f.z[x].1.total_cmp(&f.z[y].1)).unwrap();
        let cl: Vec<String> = rows.iter().zip(&n).map(|(x, n)| format!("{:.3}({n})", x.2)).collect();
        let ans: Vec<String> = f.best(f.z[k].0).0.ccf().iter().zip(&f.best(f.z[k].0).0.w).map(|(c, w)| format!("{c:.3}({:.0})", w * d.len() as f64)).collect();
        let z: Vec<String> = f.z.iter().skip(1).map(|x| format!("{}:{:.1}±{:.1}", x.0, x.1 - f.z[k].1, x.2)).collect();
        format!("{seed}\ttrue K5 {}\tK(min5) {:?}\tK(min1) {:?}\tlnL true-best {:.1}\tlnZ {}\ttruth {}\tanswer {}", rows.iter().filter(|x| count(&x.0) >= 5).count(), top(5), top(1), d.fast(&truth) - best, z.join(" "), cl.join(" "), ans.join(" "))
    });
    r.iter().for_each(|x| println!("{x}"));
    println!("secs {:.0}", t0.elapsed().as_secs_f64());
}
