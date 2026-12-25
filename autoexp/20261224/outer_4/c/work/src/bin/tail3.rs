//! tail3（同 tail，但尾巴 SNV 要 ≥ 3 條突變 read 才收，像真實 caller）<輸出資料夾> <棵數> <秒數上限>：在 dev.pe4（40×）的樹加入 clone 內部的中性尾巴，比較原模型與多一個尾巴成分的模型。
//! θ＝每 1000 個 SNV 的尾巴強度：CCF > x 的尾巴 SNV 期望有 θ·Σπ_k/x 個（x < π_k）。真值只用來產生尾巴與評分。
use std::collections::HashMap;
use std::fs;
use tailtest::{mix::*, sets::*, smc::*, *};

fn poisson(m: f64, r: &mut Rng) -> usize {
    let (l, mut p, mut k) = ((-m).exp(), 1.0, 0);
    loop {
        p *= r.unit();
        if p <= l {
            return k;
        }
        k += 1;
    }
}

/// 複製 in/，加上尾巴 SNV（都不和別的 SNV 在同一條 read 上）。回傳 (加了幾個, 其中 CCF > 0.05 的)。
fn inject(src: &str, out: &str, theta: f64, info: &Rec, seed: u64) -> (usize, usize) {
    fs::create_dir_all(out).unwrap();
    let t = table(&format!("{src}/truth_tree.tsv")).unwrap();
    let ccf: HashMap<String, f64> = t.iter().map(|r| (r["clone"].clone(), r["true_ccf"].trim().parse().unwrap())).collect();
    let mut pi = ccf.clone();
    for r in &t {
        if let Some(p) = pi.get_mut(&r["parent"]) {
            *p -= ccf[&r["clone"]];
        }
    }
    let rho: f64 = info["purity"].parse().unwrap();
    let th = theta * info["snvs"].parse::<f64>().unwrap() / 1000.0;
    let rows = table(&format!("{src}/data_hp.tsv")).unwrap();
    let n = |r: &Rec, c: &str| r[c].parse::<usize>().unwrap();
    let depth: Vec<(usize, usize)> = rows.iter().map(|r| (n(r, "ref_hp1") + n(r, "alt_hp1"), n(r, "ref_hp2") + n(r, "alt_hp2"))).collect();
    let mut hp = fs::read_to_string(format!("{src}/data_hp.tsv")).unwrap();
    let mut pos = fs::read_to_string(format!("{src}/pos.tsv")).unwrap();
    let mut r = Rng::new(seed ^ 0x7A11);
    let (mut add, mut big, mut log) = (0, 0, String::from("mutation_id\tclone\tccf\talt\tdepth\n"));
    let mut names: Vec<&String> = pi.keys().collect();
    names.sort();
    const LOW: f64 = 0.001;
    for c in names {
        let p = pi[c];
        if p <= LOW {
            continue;
        }
        for _ in 0..poisson(th * p * (1.0 / LOW - 1.0 / p), &mut r) {
            let x = 1.0 / (1.0 / LOW - r.unit() * (1.0 / LOW - 1.0 / p));
            let (d1, d2) = depth[r.below(depth.len())];
            let one = r.unit() < 0.5;
            let d = if one { d1 } else { d2 };
            let a = (0..d).filter(|_| r.unit() < x * rho).count();
            if a < 3 {
                continue;
            }
            let (h, q) = if one { ("HP1", [d1 - a, a, d2, 0]) } else { ("HP2", [d1, 0, d2 - a, a]) };
            hp += &format!("t{add}\tS1\t{}\t{a}\t1\t1\t2\t{}\t{h}\t1\t1\t{}\t{}\t{}\t{}\t0\t0\ts1\n", d1 + d2 - a, rows[0]["tumour_content"], q[0], q[1], q[2], q[3]);
            pos += &format!("t{add}\ttail\t{}\n", 1 + add * 1_000_000);
            log += &format!("t{add}\t{c}\t{x:.5}\t{a}\t{d}\n");
            add += 1;
            big += (x > 0.05) as usize;
        }
    }
    fs::write(format!("{out}/data_hp.tsv"), hp).unwrap();
    fs::write(format!("{out}/pos.tsv"), pos).unwrap();
    fs::write(format!("{out}/tail.tsv"), log).unwrap();
    fs::copy(format!("{src}/reads.tsv"), format!("{out}/reads.tsv")).unwrap();
    (add, big)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (n, limit): (usize, f64) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let set = "dev.pe4";
    let list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    // (θ, 模型有沒有尾巴)；θ = 0 而且沒有尾巴就是已有的 M2 答案，不重跑
    let arms = [(1.0, false), (5.0, false)];
    let jobs: Vec<(usize, usize)> = (0..n).flat_map(|i| (0..arms.len()).map(move |j| (i, j))).collect();
    let t0 = std::time::Instant::now();
    let out = parallel(&jobs, 4, |&(i, j)| {
        if t0.elapsed().as_secs_f64() > limit {
            return None;
        }
        let info = &list[i];
        let seed: u64 = info["seed"].parse().unwrap();
        let src = format!("{}/in", dir(set, seed));
        let (theta, model) = arms[j];
        let w = format!("{}/s{seed}/arm{j}", a[0]);
        let (add, big) = inject(&src, &w, theta, info, seed);
        let mut d = load(&w, false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        d.joint = true;
        d.pre.as_mut().unwrap().purity_sd = PURITY_SD;
        if model {
            d.set_tail();
        }
        if i == 0 && model {
            // 尾巴比例 0 時要和原模型相同
            let mut t = Theta { pi: vec![0.6, 0.4], w: vec![0.7, 0.3], par: vec![ROOT, 0], rho: 0.95 };
            let x = d.fast(&t);
            t.w.push(0.0);
            assert!((d.fast(&t) - x).abs() < 1e-9);
        }
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0, tail: model });
        let s = f.seen(&d, 5, seed);
        let (k, p, t) = s.iter().max_by(|x, y| x.1.total_cmp(&y.1)).unwrap();
        // 真群數：看得到 ≥ 5 個（或 ≥ 1 個）SNV 的真 clone；尾巴不算
        let clone: HashMap<String, String> = table(&format!("{src}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let mut c: HashMap<&str, usize> = HashMap::new();
        table(&format!("{src}/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *c.entry(&clone[&r["mutation_id"]]).or_default() += 1);
        let (k5, k1) = (c.values().filter(|x| **x >= 5).count(), c.len());
        let tail = if model { *t.w.last().unwrap() } else { 0.0 };
        let line = format!("{seed}\t{theta}\t{}\t{k5}\t{k1}\t{k}\t{p:.3}\t{add}\t{big}\t{tail:.3}\t{:.0}", if model { "tail" } else { "plain" }, t0.elapsed().as_secs_f64());
        println!("{line}");
        Some((i, j, *k as i64 - if *k >= k5 { k1.min(*k).max(k5) } else { k5 } as i64))
    });
    println!("arm\ttrees\tright\tover\tunder\twithin one");
    let done: Vec<(usize, usize, i64)> = out.into_iter().flatten().collect();
    let full: Vec<usize> = (0..n).filter(|i| done.iter().filter(|x| x.0 == *i).count() == arms.len()).collect();
    for (j, (theta, model)) in arms.iter().enumerate() {
        let v: Vec<i64> = done.iter().filter(|x| x.1 == j && full.contains(&x.0)).map(|x| x.2).collect();
        let c = |f: &dyn Fn(i64) -> bool| v.iter().filter(|x| f(**x)).count();
        println!("theta {theta} {}\t{}\t{}\t{}\t{}\t{}", if *model { "tail" } else { "plain" }, v.len(), c(&|x| x == 0), c(&|x| x > 0), c(&|x| x < 0), c(&|x| x.abs() <= 1));
    }
}
