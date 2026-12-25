//! anchor <set> <前 N 棵> <執行緒> <輸出.tsv>：理想測試。大片段拷貝數事件的 HP 深度比＝某個非主幹 clone 的 CCF 的一次直接量測（誤差 σ）。
//! 先照 M2 的設定算後驗粒子，再用量測值重新加權（量測值來自哪一群未知，全部加總；5% 機會是無關的假事件）。
//! 情境：all＝每個非主幹 clone 都有一個事件；p40＝各 40% 機會；one＝剛好一個；fake＝一個和任何 clone 無關的均勻隨機值；none＝沒有。
//! 每個情境重抽 40 次事件與誤差，報平均答對棵數。真值只用來產生事件與評分。
use exp::mix::*;
use exp::sets::*;
use exp::smc::*;
use exp::*;
use std::collections::HashMap;

const SIG: [f64; 4] = [0.005, 0.01, 0.02, 0.05];
const CASE: [&str; 5] = ["none", "one", "p40", "all", "fake"];
const REP: usize = 40;

fn visible(d: &Data, t: &Theta, r: &mut Rng) -> usize {
    let (k, v) = (t.pi.len(), t.vaf());
    let mut n = vec![0; k];
    let mut p = vec![0.0; k];
    for i in 0..d.len() {
        (0..k).for_each(|j| p[j] = t.w[j] * d.fits(i, v[j]));
        let mut u = r.unit() * p.iter().sum::<f64>();
        let j = (0..k - 1).find(|&j| { u -= p[j]; u < 0.0 }).unwrap_or(k - 1);
        n[j] += 1;
    }
    1 + n[1..].iter().filter(|x| **x >= 5).count()
}

fn one(set: &str, seed: u64) -> Res<Vec<[f64; 3]>> {
    let w = dir(set, seed);
    let mut d = load(&format!("{w}/in"), false, 1e-6, false)?;
    d.purity_sd = PURITY_SD;
    d.joint = true;
    if let Some(p) = d.pre.as_mut() { p.purity_sd = PURITY_SD; }
    let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 2, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
    let mut r = Rng::new(seed ^ 0xA11C);
    // 每個粒子：權重、看得到的群數、非主幹 CCF
    let mut ps: Vec<(f64, usize, Vec<f64>)> = vec![];
    for (p, q) in f.posterior().iter().zip(&f.particles) {
        if *p < 1e-9 { continue }
        for x in q { ps.push((p / q.len() as f64, visible(&d, &x.t, &mut r), x.t.ccf()[1..].to_vec())); }
    }
    // 真值：看得到 ≥5、≥1 個 SNV 的 clone 數，與非主幹 CCF
    let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let mut n: HashMap<&String, usize> = HashMap::new();
    d.names.iter().for_each(|m| *n.entry(&clone[m]).or_default() += 1);
    let (k5, k1) = (n.values().filter(|x| **x >= 5).count(), n.len());
    let tree = table(&format!("{w}/in/truth_tree.tsv"))?;
    let ccf: Vec<f64> = tree.iter().filter(|r| r["parent"] != "root").map(|r| r["true_ccf"].parse().unwrap()).collect();
    let mut out = vec![];
    for case in CASE {
        for sig in SIG {
            let mut o = [0.0; 3];
            for _ in 0..REP {
                let c: Vec<f64> = match case {
                    "none" => vec![],
                    "one" => vec![ccf[r.below(ccf.len())]],
                    "p40" => ccf.iter().copied().filter(|_| r.unit() < 0.4).collect(),
                    "all" => ccf.clone(),
                    _ => vec![r.unit()],
                };
                let x: Vec<f64> = c.iter().map(|c| if case == "fake" { *c } else { c + sig * r.normal() }).collect();
                let mut h = [0.0; 9];
                for (w, k, v) in &ps {
                    let a: f64 = x.iter().map(|x| 0.05 + 0.95 * v.iter().map(|c| (-0.5 * ((x - c) / sig).powi(2)).exp() / (sig * 2.5066)).sum::<f64>() / v.len() as f64).product();
                    h[*k] += w * a;
                }
                let k = (1..9).max_by(|&a, &b| h[a].total_cmp(&h[b])).unwrap();
                o[if k == k5 || k == k1 { 0 } else if k < k5 { 1 } else { 2 }] += 1.0 / REP as f64;
            }
            out.push(o);
        }
    }
    Ok(out)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let list = table(&format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    let list = &list[..a[1].parse::<usize>().unwrap().min(list.len())];
    let t = std::time::Instant::now();
    let r = parallel(list, a[2].parse().unwrap(), |i| one(&a[0], i["seed"].parse().unwrap()));
    let mut s = String::from("seed\tgap\tcase\tsigma\tright\tunder\tover\n");
    let bin = |g: f64| if g < 0.02 { 0 } else if g < 0.05 { 1 } else if g < 0.1 { 2 } else { 3 };
    let mut sum = vec![[[0.0; 3]; 5]; CASE.len() * SIG.len()];
    let mut cnt = [0; 5];
    for (i, x) in list.iter().zip(&r) {
        let g: f64 = i["min_gap"].parse().unwrap();
        cnt[bin(g)] += 1;
        cnt[4] += 1;
        for (j, o) in x.as_ref().unwrap().iter().enumerate() {
            s += &format!("{}\t{g}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\n", i["seed"], CASE[j / 4], SIG[j % 4], o[0], o[1], o[2]);
            for b in [bin(g), 4] { (0..3).for_each(|q| sum[j][b][q] += o[q]); }
        }
    }
    std::fs::write(&a[3], s).unwrap();
    println!("{} trees, {:.0} s; right/under/over; gap bins 0-.02-.05-.1-1 have {:?} trees", list.len(), t.elapsed().as_secs_f64(), &cnt[..4]);
    for (j, x) in sum.iter().enumerate() {
        println!("{}\tsigma {}\tall {:.1}/{:.1}/{:.1}\tright by gap {}", CASE[j / 4], SIG[j % 4], x[4][0], x[4][1], x[4][2], (0..4).map(|b| format!("{:.1}", x[b][0])).collect::<Vec<_>>().join(" "));
    }
}
