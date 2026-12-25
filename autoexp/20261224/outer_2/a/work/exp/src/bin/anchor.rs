//! anchor <棵數> <跳過> <jobs>：dev.pe4 跑一次現有積分後驗，再用「大片段 HP 深度比＝某個 clone 的 CCF × purity」的觀測重新加權。
//! 觀測由真值加常態誤差產生（真值只用來造資料與評分）。每個條件重抽 20 次觀測，印平均。
use exp::{mix::*, sets::*, smc::*, *};
use std::collections::HashMap;

/// 看得到 ≥ 5 個 SNV 的群數、對數權重、各節點 rho × CCF
struct P {
    k: usize,
    lw: f64,
    x: Vec<f64>,
}

/// 一個錨點：等機率屬於任何一個節點（含主幹），5% 是壞的。
fn lnp(a: f64, se: f64, x: &[f64]) -> f64 {
    let c = 0.95 / x.len() as f64 / (se * (2.0 * std::f64::consts::PI).sqrt());
    (0.05 + x.iter().map(|m| c * (-0.5 * ((a - m) / se).powi(2)).exp()).sum::<f64>()).ln()
}

/// (群數, 有效粒子數)
fn pick(p: &[P], a: &[f64], se: f64) -> (usize, f64) {
    let w: Vec<f64> = p.iter().map(|q| q.lw + a.iter().map(|&y| lnp(y, se, &q.x)).sum::<f64>()).collect();
    let s = logsum(&w);
    let mut m = [0.0; 12];
    let mut e = 0.0;
    p.iter().zip(&w).for_each(|(q, v)| {
        let z = (v - s).exp();
        m[q.k] += z;
        e += z * z;
    });
    ((0..12).max_by(|&i, &j| m[i].total_cmp(&m[j])).unwrap(), 1.0 / e)
}

fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let list = table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap();
    let list = &list[a[1]..(a[0] + a[1]).min(list.len())];
    // 名稱, 每個非主幹 clone 自己帶大片段拷貝數變化的機率, 量測誤差, 假錨點
    let cond: [(&str, f64, f64, bool); 9] = [
        ("none", 0.0, 0.01, false),
        ("30% se.005", 0.3, 0.005, false),
        ("30% se.01", 0.3, 0.01, false),
        ("30% se.02", 0.3, 0.02, false),
        ("30% se.05", 0.3, 0.05, false),
        ("all se.01", 1.0, 0.01, false),
        ("all se.02", 1.0, 0.02, false),
        ("all se.05", 1.0, 0.05, false),
        ("one false se.01", 0.0, 0.01, true),
    ];
    const REP: usize = 20;
    let r = parallel(list, a[2], |i| {
        let seed: u64 = i["seed"].parse().unwrap();
        let w = dir("dev.pe4", seed);
        let mut d = load(&format!("{w}/in"), false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        d.joint = true;
        if let Some(p) = d.pre.as_mut() {
            p.purity_sd = PURITY_SD;
        }
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 2, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
        let mut r = Rng::new(seed ^ 0x5EED);
        let mut p = vec![];
        for (q, ps) in f.posterior().iter().zip(&f.particles) {
            for x in ps {
                let v = visible(&d, &x.t, 5, &mut r);
                p.push(P { k: v.iter().filter(|y| **y).count(), lw: (q / ps.len() as f64).max(1e-300).ln(), x: x.t.ccf().iter().map(|c| c * x.t.rho).collect() });
            }
        }
        let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let mut n: HashMap<String, usize> = HashMap::new();
        for r in table(&format!("{w}/in/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA") {
            *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1;
        }
        let full = parents(&format!("{w}/in/truth_tree.tsv")).unwrap();
        let (k5, k1) = (prune(&full, &n, 5).len(), prune(&full, &n, 1).len());
        let rho: f64 = i["purity"].parse().unwrap();
        let ccf: Vec<f64> = table(&format!("{w}/in/truth_tree.tsv")).unwrap().iter().filter(|r| r["parent"] != "root").map(|r| r["true_ccf"].parse().unwrap()).collect();
        let mut o = vec![];
        for (_, fr, se, fake) in cond {
            let mut z = [0.0; 5];
            let mut r = Rng::new(seed ^ 0xA7C);
            for _ in 0..REP {
                let mut y: Vec<f64> = vec![];
                for c in &ccf {
                    let (u, e) = (r.unit(), r.normal());
                    if u < fr {
                        y.push(rho * c + se * e);
                    }
                }
                if fake {
                    y = vec![rho * r.unit()];
                }
                let (k, ess) = pick(&p, &y, se);
                let hit = |b: bool| b as u8 as f64 / REP as f64;
                z[0] += hit(k == k5 || k == k1);
                z[1] += hit(k.abs_diff(k5).min(k.abs_diff(k1)) <= 1);
                z[2] += hit(k > k5.max(k1));
                z[3] += hit(!y.is_empty());
                z[4] += hit(ess < 20.0);
            }
            o.push(z);
        }
        println!("{seed}\t{}\t{}\t{}", i["clones"], i["min_gap"], o.iter().map(|x| format!("{:.2}", x[0])).collect::<Vec<_>>().join("\t"));
        o
    });
    println!("\ncondition\tK_right\twithin_one\tover\thas_anchor\tess<20\tof {}", r.len());
    for (c, x) in cond.iter().enumerate() {
        let s = |j: usize| r.iter().map(|o| o[c][j]).sum::<f64>();
        println!("{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}", x.0, s(0), s(1), s(2), s(3), s(4));
    }
}
