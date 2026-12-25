//! ghost <組> <arm> [對照 arm] [對照組] [all]
//! 有幾棵樹的答案含 CCF < 0.003 的群（似然以「至少 N 條」為條件時會多出來的假群），以及扣掉這種群之後群數對幾棵。
//! 真值：看得到的 clone（≥ 5 個或 ≥ 1 個 SNV 都接受，不算尾巴 SNV）；最後寫 all 時改用模擬的全部 clone。
use exp::sets::{dir, seeds};
use exp::*;
use std::collections::HashMap;

const NEAR_ZERO: f64 = 0.003;

/// 現有做法的輸出沒有 ccf 欄，當成沒有這種群。(群數, CCF 接近 0 的群數)
fn count(ccf: &[f64]) -> (usize, usize) {
    (ccf.len(), ccf.iter().filter(|x| **x < NEAR_ZERO).count())
}

fn answer(set: &str, arm: &str, s: u64) -> Option<(usize, usize)> {
    let t = table(&format!("{}/{arm}/tree.tsv", dir(set, s))).ok()?;
    Some(count(&t.iter().map(|r| r.get("ccf").map_or(1.0, |x| x.trim().parse().unwrap())).collect::<Vec<f64>>()))
}

fn main() {
    let mut a: Vec<String> = std::env::args().skip(1).collect();
    let all = a.last().is_some_and(|x| x == "all");
    if all {
        a.pop();
    }
    let (mut n, mut with, mut keep, mut drop, mut with_ok, mut base) = (0, 0, 0, 0, 0, 0);
    let (mut up, mut up2) = ((0, 0), (0, 0));
    for s in seeds(&a[0]).unwrap() {
        let Some((k, g)) = answer(&a[0], &a[1], s) else { continue };
        let ok: Vec<usize> = if all {
            vec![table(&format!("{}/in/truth_tree.tsv", dir(&a[0], s))).unwrap().len()]
        } else {
            let mut c: HashMap<String, usize> = HashMap::new();
            table(&format!("{}/in/truth.tsv", dir(&a[0], s))).unwrap().iter().filter(|r| r.get("tail").is_none_or(|t| t.trim() != "1")).for_each(|r| *c.entry(r["clone"].clone()).or_default() += 1);
            vec![c.values().filter(|x| **x >= 5).count(), c.len()]
        };
        let (x, y) = (ok.contains(&k), ok.contains(&(k - g)));
        n += 1;
        with += (g > 0) as usize;
        with_ok += (g > 0 && x) as usize;
        keep += x as usize;
        drop += y as usize;
        if let Some((b, _)) = a.get(2).and_then(|b| answer(a.get(3).unwrap_or(&a[0]), b, s)) {
            let b = ok.contains(&b);
            base += b as usize;
            up.0 += (x && !b) as usize;
            up.1 += (!x && b) as usize;
            up2.0 += (y && !b) as usize;
            up2.1 += (!y && b) as usize;
        }
    }
    println!("{} {}: trees {n}; with a near-zero clone {with} (counted right {with_ok}); right {keep}, near-zero clones removed {drop}", a[0], a[1]);
    if a.len() > 2 {
        println!("  against {}: {base}; as is +{} -{} p {:.4}; removed +{} -{} p {:.4}", a[2], up.0, up.1, sign(up.0, up.1), up2.0, up2.1, sign(up2.0, up2.1));
    }
}

#[test]
fn count_by_hand() {
    assert_eq!(count(&[1.0, 0.3, 0.001, 0.003]), (4, 1));
}
