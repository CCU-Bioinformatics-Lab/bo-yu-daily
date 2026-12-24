//! gapbins <set>:<逐單位結果表> …：把最小 CCF 差切細，看群數對的比例（`score` 只切到 0.02）。
//! 最小 CCF 差在 list.tsv 的 `min_gap`（真值產生時算的，不看讀數）。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

const EDGE: [f64; 8] = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 1.1];

/// 落在第幾格（左閉右開）
fn bin(g: f64) -> usize {
    EDGE.iter().rposition(|e| g >= *e).unwrap().min(EDGE.len() - 2)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    println!("set\ttrees\tK right\t{}", EDGE.windows(2).map(|e| format!("{}-{}", e[0], e[1])).collect::<Vec<_>>().join("\t"));
    for x in &a {
        let (set, trace) = x.split_once(':').unwrap();
        let gap: HashMap<String, f64> = table(&format!("{DATA}/{set}/list.tsv")).unwrap().into_iter().map(|r| (format!("s{}", r["seed"]), r["min_gap"].parse().unwrap())).collect();
        let mut n = [(0, 0); EDGE.len() - 1];
        for r in table(trace).unwrap() {
            let b = &mut n[bin(gap[&r["unit"]])];
            b.0 += (r["outcome"] == "ok") as usize;
            b.1 += 1;
        }
        let t = n.iter().fold((0, 0), |s, x| (s.0 + x.0, s.1 + x.1));
        println!("{set}\t{}\t{}\t{}", t.1, t.0, n.iter().map(|x| format!("{}/{}", x.0, x.1)).collect::<Vec<_>>().join("\t"));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn edges() {
        assert_eq!([0.0, 0.0019, 0.002, 0.02, 0.5, 1.1].map(super::bin), [0, 0, 1, 4, 6, 6]);
    }
}
