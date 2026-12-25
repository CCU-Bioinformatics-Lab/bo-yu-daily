//! lost <全部 SNV 的組> <方法用的組,組,…>
//! 模擬的 clone 為什麼沒進真值群數（≥ 5 個看得到的 SNV）：模擬時自己就不到 5 個 SNV，或有 ≥ 5 個但第一段沒找到。
//! 全部 SNV 的組＝還沒過第一段的同一批樹（它的 truth.tsv 列出所有模擬 SNV）。
use exp::sets::{dir, seeds};
use exp::*;
use std::collections::HashMap;

/// 0 = 進了真值；1 = 自己的 SNV 就不到 5 個；2 = 有 ≥ 5 個但找到的不到 5 個
fn why(all: usize, found: usize) -> usize {
    if found >= 5 { 0 } else if all < 5 { 1 } else { 2 }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    println!("set\ttrees\tall clones counted\ttrees with a clone simulated < 5 SNVs\ttrees with only first-pass losses\tclones lost: < 5 simulated\tclones lost: first pass\tCCF of first-pass losses (quartiles)");
    for set in a[1].split(',') {
        let s: Vec<u64> = seeds(set).unwrap();
        let known = seeds(&a[0]).unwrap();
        let (mut n, mut t, mut c, mut ccf) = (0, [0; 3], [0; 3], vec![]);
        for s in s.into_iter().filter(|s| known.contains(s)) {
            let count = |set: &str| {
                let mut m: HashMap<String, usize> = HashMap::new();
                table(&format!("{}/in/truth.tsv", dir(set, s))).unwrap().iter().for_each(|r| *m.entry(r["clone"].clone()).or_default() += 1);
                m
            };
            let (all, found) = (count(&a[0]), count(set));
            let w: Vec<usize> = table(&format!("{}/in/truth_tree.tsv", dir(set, s))).unwrap().iter().map(|r| {
                let k = &r["clone"];
                let w = why(all.get(k).copied().unwrap_or(0), found.get(k).copied().unwrap_or(0));
                if w == 2 { ccf.push(r["true_ccf"].parse::<f64>().unwrap()) }
                w
            }).collect();
            w.iter().for_each(|x| c[*x] += 1);
            t[if w.contains(&1) { 1 } else if w.contains(&2) { 2 } else { 0 }] += 1;
            n += 1;
        }
        ccf.sort_by(f64::total_cmp);
        let q = |f: f64| ccf.get((f * ccf.len() as f64) as usize).copied().unwrap_or(f64::NAN);
        println!("{set}\t{n}\t{}\t{}\t{}\t{}\t{}\t{:.3} {:.3} {:.3}", t[0], t[1], t[2], c[1], c[2], q(0.25), q(0.5), q(0.75));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn why_by_hand() {
        assert_eq!((super::why(3, 3), super::why(9, 4), super::why(9, 5)), (1, 2, 0));
    }
}
