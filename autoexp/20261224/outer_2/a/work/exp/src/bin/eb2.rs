//! eb2 <組:做法>…：群數先驗三種（1–7 均勻、3–5 均勻、從另一半樣本的邊際似然用 EM 學，不看真值），配對比較群數對的棵數。
use exp::{sets::*, smc::*, *};
use std::collections::HashMap;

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
fn best(x: &[f64], p: &[f64]) -> usize {
    (0..x.len()).max_by(|&i, &j| (x[i] + p[i].max(1e-12).ln()).total_cmp(&(x[j] + p[j].max(1e-12).ln()))).unwrap()
}

fn main() {
    println!("set:arm\ttrees\tright 1-7\tright 3-5\tright learned\tlearned vs 1-7 (+/-, p)\tlearned vs 3-5 (+/-, p)\toff<=1 (1-7, 3-5, learned)\tby true K 3,4,5: 1-7 | 3-5 | learned\tlearned prior K=1..7");
    for x in std::env::args().skip(1) {
        let (set, arm) = x.split_once(':').unwrap();
        // (看得到的真群數 k5, k1, 群數的對數證據 index＝群數)
        let mut v: Vec<((usize, usize), Vec<f64>)> = vec![];
        for s in seeds(set).unwrap() {
            let w = dir(set, s);
            let Ok(t) = std::fs::read_to_string(format!("{w}/{arm}/post.tsv")) else { continue };
            let mut e = vec![-1e9; 9];
            let seen: Vec<(usize, f64)> = t.lines().filter(|l| l.starts_with("# seen")).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1].parse().unwrap(), f[2].parse().unwrap()) }).collect();
            if seen.is_empty() {
                read_post(&t).iter().enumerate().for_each(|(i, z)| e[i + 1] = z.max(-1e9));
            } else {
                (1..8).for_each(|i| e[i] = 1e-5f64.ln());
                seen.iter().for_each(|(k, p)| e[*k] = p.max(1e-5).ln());
            }
            let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
            let mut n: HashMap<String, usize> = HashMap::new();
            table(&format!("{w}/in/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1);
            let full = parents(&format!("{w}/in/truth_tree.tsv")).unwrap();
            v.push(((prune(&full, &n, 5).len(), prune(&full, &n, 1).len()), e));
        }
        let n = v.len();
        let flat = vec![1.0; 9];
        let some: Vec<f64> = (0..9).map(|k| if (3..=5).contains(&k) { 1.0 } else { 0.0 }).collect();
        // 五折：用其他四折學先驗
        let q: Vec<Vec<f64>> = (0..5).map(|f| em(&(0..n).filter(|i| i % 5 != f).map(|i| v[i].1.clone()).collect::<Vec<_>>())).collect();
        let a: Vec<[usize; 3]> = (0..n).map(|i| [best(&v[i].1, &flat), best(&v[i].1, &some), best(&v[i].1, &q[i % 5])]).collect();
        let ok = |i: usize, j: usize| a[i][j] == v[i].0 .0 || a[i][j] == v[i].0 .1;
        let near = |i: usize, j: usize| a[i][j].abs_diff(v[i].0 .0).min(a[i][j].abs_diff(v[i].0 .1)) <= 1;
        let c = |f: &dyn Fn(usize) -> bool| (0..n).filter(|&i| f(i)).count();
        let vs = |x: usize, y: usize| { let (b, w) = (c(&|i| ok(i, x) && !ok(i, y)), c(&|i| !ok(i, x) && ok(i, y))); format!("+{b}/-{w} p {:.1e}", sign(b, w)) };
        let by = |j: usize| (3..6).map(|k| format!("{}", c(&|i| v[i].0 .1 == k && ok(i, j)))).collect::<Vec<_>>().join(",");
        let tot = (3..6).map(|k| format!("{}", c(&|i| v[i].0 .1 == k))).collect::<Vec<_>>().join(",");
        let p = em(&v.iter().map(|x| x.1.clone()).collect::<Vec<_>>());
        println!("{x}\t{n}\t{}\t{}\t{}\t{}\t{}\t{},{},{}\tof {tot}: {} | {} | {}\t{}", c(&|i| ok(i, 0)), c(&|i| ok(i, 1)), c(&|i| ok(i, 2)), vs(2, 0), vs(2, 1), c(&|i| near(i, 0)), c(&|i| near(i, 1)), c(&|i| near(i, 2)), by(0), by(1), by(2), p[1..8].iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(" "));
    }
}
