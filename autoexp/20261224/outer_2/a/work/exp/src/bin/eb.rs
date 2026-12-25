//! eb：不看真值，只用一批腫瘤的邊際似然學「群數的先驗」與挑先驗種類；分兩半交叉（一半學、另一半用），最後才用真值評分。
use exp::{sets::*, smc::logsum, *};
use std::collections::HashMap;

/// (每個群數的對數邊際似然, 「≥5 個 SNV 的群數」後驗)
fn read(p: &str) -> Option<(Vec<f64>, Vec<f64>)> {
    let t = std::fs::read_to_string(p).ok()?;
    let mut z = read_z(&t);
    z.resize(9, f64::NEG_INFINITY);
    let mut s = vec![0.0; 9];
    for l in t.lines().filter(|l| l.starts_with("# seen")) {
        let f: Vec<&str> = l.split('\t').collect();
        s[f[1].parse::<usize>().unwrap()] = f[2].parse().unwrap();
    }
    Some((z, s))
}
fn read_z(t: &str) -> Vec<f64> {
    exp::smc::read_post(t)
}

/// EM：各群數的先驗，讓整批的邊際似然最大。
fn em(l: &[Vec<f64>]) -> Vec<f64> {
    let n = l[0].len();
    let mut p = vec![1.0 / n as f64; n];
    for _ in 0..500 {
        let mut c = vec![0.0; n];
        for x in l {
            let w: Vec<f64> = x.iter().zip(&p).map(|(a, b)| a + b.max(1e-12).ln()).collect();
            let s = logsum(&w);
            c.iter_mut().zip(&w).for_each(|(a, b)| *a += (b - s).exp());
        }
        p = c.iter().map(|x| x / l.len() as f64).collect();
    }
    p
}
fn best(x: &[f64]) -> usize {
    (0..x.len()).max_by(|&i, &j| x[i].total_cmp(&x[j])).unwrap()
}

fn main() {
    let list = table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap();
    let mut truth: HashMap<u64, (usize, usize)> = HashMap::new();
    let seeds: Vec<u64> = list.iter().map(|i| i["seed"].parse().unwrap()).collect();
    for &s in &seeds {
        let w = dir("dev.pe4", s);
        let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let mut n: HashMap<String, usize> = HashMap::new();
        table(&format!("{w}/in/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1);
        let full = parents(&format!("{w}/in/truth_tree.tsv")).unwrap();
        truth.insert(s, (prune(&full, &n, 5).len(), prune(&full, &n, 1).len()));
    }
    println!("arm\ttrees\tsum_lnZ_flatK\tsum_lnZ_learnedK\tright_flat\tright_learned(2-fold)\tbetter/worse\toff<=1 flat/learned\tlearned prior K1..K7 (all)");
    let arms = ["T1", "M2", "t2", "bound", "xraw"];
    let all: Vec<HashMap<u64, (Vec<f64>, Vec<f64>)>> = arms.iter().map(|a| seeds.iter().filter_map(|&s| Some((s, read(&format!("{}/{a}/post.tsv", dir("dev.pe4", s)))?))).collect()).collect();
    let common: Vec<u64> = seeds.iter().copied().filter(|s| all.iter().all(|m| m.contains_key(s))).collect();
    for (a, m) in arms.iter().zip(&all) {
        let z: Vec<Vec<f64>> = common.iter().map(|s| m[s].0[..7].to_vec()).collect();
        let tot = |p: &[f64]| z.iter().map(|x| logsum(&x.iter().zip(p).map(|(a, b)| a + b.max(1e-12).ln()).collect::<Vec<_>>())).sum::<f64>();
        let p = em(&z);
        // 答案用「≥5 個 SNV 的群數」後驗；bound 沒有這一列就用群數本身
        let ev: Vec<Vec<f64>> = common.iter().map(|s| { let q = &m[s]; if q.1.iter().sum::<f64>() > 0.0 { q.1.iter().map(|x| x.max(1e-9).ln()).collect() } else { let mut v = vec![-1e3; 9]; for k in 0..7 { v[k + 1] = q.0[k].max(-1e9) } v } }).collect();
        let n = common.len();
        let mut ans = vec![(0, 0); n];
        for fold in 0..2 {
            let train: Vec<Vec<f64>> = (0..n).filter(|i| i % 2 != fold).map(|i| ev[i].clone()).collect();
            let q = em(&train);
            for i in (0..n).filter(|i| i % 2 == fold) {
                ans[i] = (best(&ev[i]), best(&ev[i].iter().zip(&q).map(|(a, b)| a + b.max(1e-12).ln()).collect::<Vec<_>>()));
            }
        }
        let ok = |s: u64, k: usize| k == truth[&s].0 || k == truth[&s].1;
        let near = |s: u64, k: usize| k.abs_diff(truth[&s].0).min(k.abs_diff(truth[&s].1)) <= 1;
        let c = |f: &dyn Fn(u64, (usize, usize)) -> bool| common.iter().zip(&ans).filter(|(s, a)| f(**s, **a)).count();
        println!("{a}\t{n}\t{:.0}\t{:.0}\t{}\t{}\t{}/{}\t{}/{}\t{}", tot(&vec![1.0 / 7.0; 7]), tot(&p), c(&|s, a| ok(s, a.0)), c(&|s, a| ok(s, a.1)), c(&|s, a| !ok(s, a.0) && ok(s, a.1)), c(&|s, a| ok(s, a.0) && !ok(s, a.1)), c(&|s, a| near(s, a.0)), c(&|s, a| near(s, a.1)), p.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(" "));
    }
}
