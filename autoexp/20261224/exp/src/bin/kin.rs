//! kin <結果表 1> [<結果表 2> …]：依「CCF 最接近的那對子群是什麼關係」分組報群數對（I18）。
//! 結果表是 score 寫的（檔名＝組名）；真樹在該組的 in/truth_tree.tsv。關係：親子、祖孫、不同支。同一批樹也依 CCF 差分成三段。
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};

/// p 是 c 的第幾代祖先；不是祖先就回 0。
fn above<'a>(up: &HashMap<&'a str, &'a str>, mut c: &'a str, p: &str) -> usize {
    let mut n = 0;
    while let Some(&q) = up.get(c) {
        n += 1;
        if q == p {
            return n;
        }
        c = q;
    }
    0
}

/// 最接近的一對。回傳 (CCF 差, 關係)。
fn closest(tree: &[(String, String, f64)]) -> (f64, &'static str) {
    let up: HashMap<&str, &str> = tree.iter().map(|x| (x.0.as_str(), x.1.as_str())).collect();
    let mut best = (f64::INFINITY, "");
    for (i, a) in tree.iter().enumerate() {
        for b in &tree[..i] {
            let d = (a.2 - b.2).abs();
            if d < best.0 {
                let n = above(&up, &a.0, &b.0).max(above(&up, &b.0, &a.0));
                best = (d, if n == 1 { "parent-child" } else if n > 1 { "ancestor" } else { "different branches" });
            }
        }
    }
    best
}

fn main() {
    println!("set\trelation\tgap\ttrees\tright\tpercent");
    for f in std::env::args().skip(1) {
        let set = f.rsplit('/').next().unwrap().trim_end_matches(".tsv").to_string();
        let mut n: BTreeMap<(&str, &str), (usize, usize)> = BTreeMap::new();
        for r in table(&f).unwrap() {
            let seed: u64 = r["unit"][1..].parse().unwrap();
            let t: Vec<(String, String, f64)> = table(&format!("{}/in/truth_tree.tsv", dir(&set, seed)))
                .unwrap()
                .iter()
                .map(|r| (r["clone"].clone(), r["parent"].clone(), r["true_ccf"].trim().parse().unwrap()))
                .collect();
            let (gap, kin) = closest(&t);
            for g in ["all", if gap < 0.02 { "< 0.02" } else if gap < 0.05 { "0.02-0.05" } else { ">= 0.05" }] {
                let e = n.entry((kin, g)).or_default();
                e.0 += 1;
                e.1 += (r["outcome"] == "ok") as usize;
            }
        }
        n.iter().for_each(|((k, g), (a, b))| println!("{set}\t{k}\t{g}\t{a}\t{b}\t{:.0}", 100.0 * *b as f64 / *a as f64));
    }
}

#[test]
fn by_hand() {
    let t = |v: &[(&str, &str, f64)]| v.iter().map(|x| (x.0.to_string(), x.1.to_string(), x.2)).collect::<Vec<_>>();
    assert_eq!(closest(&t(&[("1", "root", 1.0), ("2", "1", 0.5), ("3", "1", 0.45)])).1, "different branches");
    let (d, k) = closest(&t(&[("1", "root", 1.0), ("2", "1", 0.5), ("3", "2", 0.48), ("4", "1", 0.2)]));
    assert!((d - 0.02).abs() < 1e-9 && k == "parent-child");
    // 3 是 1 的孫，CCF 差 0.05 是最小的一對
    assert_eq!(closest(&t(&[("1", "root", 1.0), ("2", "1", 0.6), ("3", "2", 0.95)])).1, "ancestor");
}
