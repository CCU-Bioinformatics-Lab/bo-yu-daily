//! ranges <組> <arm> <名目機率,…> [最寬]
//! 答「哪幾段 CCF 範圍裡各至少有一個子群（主幹以外的 clone）」，不答總共幾群。讀 `bayes --draws` 寫的 `draws.tsv`。
//! 挑幾段互不重疊的範圍，讓「每一段都至少有一個子群」的後驗機率 ≥ 名目機率；段數最多優先，其次總寬度最小。
//! 評分單位是一棵樹：每一段裡都真的有 clone（真值檔裡 ≥ 1 個 SNV 的 clone）才算成立。一段都報不出來的樹另外列，不算成立。
//! 對照：同樣的範圍配到下一棵樹的真值；不看 read、固定報 0.25 與 0.60 ±（最寬的一半）。
use exp::sets::*;
use exp::*;
use std::{collections::HashMap, fs};

type Draws = Vec<(f64, Vec<f64>)>;
const STEP: f64 = 0.01;

/// 每一段都至少有一個子群的機率。
fn joint(d: &Draws, v: &[(f64, f64)]) -> f64 {
    d.iter().filter(|x| v.iter().all(|r| x.1.iter().any(|c| *c >= r.0 && *c <= r.1))).map(|x| x.0).sum()
}

/// 固定寬度，從機率最高的一段開始加，加到機率不夠為止；再把每一段兩邊往內縮。
fn pick(d: &Draws, q: f64, wide: f64) -> Vec<(f64, f64)> {
    let mut best: Vec<(f64, f64)> = vec![];
    let total = |v: &[(f64, f64)]| v.iter().map(|x| x.1 - x.0).sum::<f64>();
    let n = (wide / 0.05).round() as usize;
    for w in (1..=n).map(|i| i as f64 * 0.05) {
        let mut v: Vec<(f64, f64)> = vec![];
        loop {
            let cand = (0..=((1.0 - w) / STEP).round() as usize).map(|i| (i as f64 * STEP, i as f64 * STEP + w)).filter(|c| v.iter().all(|x| c.1 < x.0 || c.0 > x.1));
            let top = cand.map(|c| { let mut u = v.clone(); u.push(c); (joint(d, &u), c) }).fold((0.0, (0.0, 0.0)), |a, b| if b.0 > a.0 + 1e-12 { b } else { a });
            if top.0 < q {
                break;
            }
            v.push(top.1);
        }
        loop {
            // 每次縮掉機率損失最小的一格
            let mut top = (0.0, 0, (0.0, 0.0));
            for i in 0..v.len() {
                for s in [(v[i].0 + STEP, v[i].1), (v[i].0, v[i].1 - STEP)] {
                    if s.1 - s.0 < STEP / 2.0 {
                        continue;
                    }
                    let mut u = v.clone();
                    u[i] = s;
                    let p = joint(d, &u);
                    if p > top.0 {
                        top = (p, i, s);
                    }
                }
            }
            if top.0 < q || top.0 == 0.0 {
                break;
            }
            v[top.1] = top.2;
        }
        if v.len() > best.len() || (v.len() == best.len() && total(&v) < total(&best)) {
            best = v;
        }
    }
    best.sort_by(|a, b| a.0.total_cmp(&b.0));
    best
}

fn holds(v: &[(f64, f64)], truth: &[f64]) -> bool {
    v.iter().all(|r| truth.iter().any(|c| *c >= r.0 - 1e-9 && *c <= r.1 + 1e-9))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let wide: f64 = a.get(3).map_or(0.30, |x| x.parse().unwrap());
    let known = seeds(&a[0]).unwrap();
    let s: Vec<u64> = known.into_iter().filter(|s| std::path::Path::new(&format!("{}/{}/draws.tsv", dir(&a[0], *s), a[1])).exists()).collect();
    let truth: Vec<Vec<f64>> = s
        .iter()
        .map(|x| {
            let d = dir(&a[0], *x);
            let mut c: HashMap<String, usize> = HashMap::new();
            table(&format!("{d}/in/truth.tsv")).unwrap().iter().for_each(|r| *c.entry(r["clone"].clone()).or_default() += 1);
            table(&format!("{d}/in/truth_tree.tsv")).unwrap().iter().filter(|r| r["parent"].trim() != "root" && c.contains_key(&r["clone"])).map(|r| r["true_ccf"].trim().parse().unwrap()).collect()
        })
        .collect();
    println!("nominal\ttrees\tall ranges hold\tno range\tranges per tree\tmean width\tsingle ranges hold\tranges below 0.3 hold\tmatched to the next tree\tfixed ranges");
    let fixed = [(0.25 - wide / 2.0, 0.25 + wide / 2.0), (0.6 - wide / 2.0, 0.6 + wide / 2.0)];
    let fixed_ok = truth.iter().filter(|t| holds(&fixed, t)).count();
    for q in a[2].split(',').map(|x| x.parse::<f64>().unwrap()) {
        let v = parallel(&s, 4, |x| {
            let t = fs::read_to_string(format!("{}/{}/draws.tsv", dir(&a[0], *x), a[1])).unwrap();
            let d: Draws = t.lines().skip(1).map(|l| { let (w, c) = l.split_once('\t').unwrap(); (w.parse().unwrap(), c.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect()) }).collect();
            pick(&d, q, wide)
        });
        let n = v.len();
        let none = v.iter().filter(|x| x.is_empty()).count();
        let ok = (0..n).filter(|i| !v[*i].is_empty() && holds(&v[*i], &truth[*i])).count();
        let next = (0..n).filter(|i| !v[*i].is_empty() && holds(&v[*i], &truth[(i + 1) % n])).count();
        let each: Vec<((f64, f64), bool)> = (0..n).flat_map(|i| v[i].iter().map(|r| (*r, holds(&[*r], &truth[i]))).collect::<Vec<_>>()).collect();
        let c = |f: &dyn Fn(&((f64, f64), bool)) -> bool| each.iter().filter(|x| f(x)).count();
        println!("{q}\t{n}\t{ok}\t{none}\t{:.2}\t{:.3}\t{}/{}\t{}/{}\t{next}\t{fixed_ok}", each.len() as f64 / n as f64, each.iter().map(|x| x.0 .1 - x.0 .0).sum::<f64>() / each.len().max(1) as f64, c(&|x| x.1), each.len(), c(&|x| x.1 && x.0 .1 <= 0.3), c(&|x| x.0 .1 <= 0.3));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn picks_by_hand() {
        // 兩個樣本都有 0.2 和 0.6 附近的群；第三個群只有一半的樣本有
        let d = vec![(0.5, vec![0.2, 0.6]), (0.5, vec![0.22, 0.6, 0.9])];
        let v = pick(&d, 0.95, 0.30);
        assert_eq!(v.len(), 2);
        assert!(v[0].0 <= 0.2 && v[0].1 >= 0.22 && v[0].1 - v[0].0 < 0.05 && v[1].0 <= 0.6 && v[1].1 >= 0.6, "{v:?}");
        assert!((joint(&d, &[(0.85, 0.95)]) - 0.5).abs() < 1e-12);
        assert!(holds(&v, &[0.21, 0.6]) && !holds(&v, &[0.21]) && pick(&d, 0.4, 0.30).len() == 3);
    }
}
