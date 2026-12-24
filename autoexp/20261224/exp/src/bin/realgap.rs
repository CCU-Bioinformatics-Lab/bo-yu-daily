//! realgap <TRACERx 資料夾>：真實腫瘤單一區域、樹上有 3–5 個 clone 時，最小 CCF 差落在各區間的比例。
//! 主幹一定算、其他 clone 在該區 CCF ≥ 0.05 才算，CCF 上限 1。接近主幹的 clone 有三種算法：
//! 全部分開算；CCF ≥ 0.995（在這一區已占滿，主幹沒有自己的細胞）併進主幹；CCF ≥ 0.95 併進主幹。
use std::collections::{BTreeMap, HashMap, HashSet};

const CUT: [f64; 4] = [0.02, 0.05, 0.10, 1.01];

/// 排序後相鄰兩個 CCF 的最小差。
fn min_gap(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min)
}

fn main() {
    let d = std::env::args().nth(1).unwrap();
    // 三個表的欄名沒有統一，只用欄位順序
    let rows = |f: &str| -> Vec<Vec<String>> { std::fs::read_to_string(format!("{d}/{f}")).unwrap().lines().skip(1).map(|l| l.split('\t').map(String::from).collect()).collect() };
    let mut node: HashSet<(String, String)> = HashSet::new();
    for r in rows("tree_edges.tsv") {
        node.insert((r[0].clone(), r[1].clone()));
        node.insert((r[0].clone(), r[2].clone()));
    }
    let trunk: HashMap<String, String> = rows("tree_meta.tsv").into_iter().map(|r| (r[0].clone(), r[1].clone())).collect();
    let mut by: BTreeMap<(String, String), Vec<(f64, bool)>> = BTreeMap::new();
    for r in rows("cluster_ccf_region.tsv") {
        let Ok(c) = r[2].parse::<f64>() else { continue };
        let c = (c / 100.0).min(1.0);
        let main = trunk.get(&r[3]) == Some(&r[0]);
        if node.contains(&(r[3].clone(), r[0].clone())) && (c >= 0.05 || main) {
            by.entry((r[3].clone(), r[1].clone())).or_default().push((c, main));
        }
    }
    println!("fold CCF >=\tK\tregions\ttumours\t<0.02\t0.02-0.05\t0.05-0.10\t>=0.10");
    for fold in [9.0, 0.995, 0.95] {
    for ks in [3..=3, 4..=4, 5..=5, 3..=5] {
        let v: Vec<(&str, f64)> = by.iter().map(|x| (x.0 .0.as_str(), x.1.iter().filter(|c| c.1 || c.0 < fold).map(|c| c.0).collect::<Vec<_>>())).filter(|x| ks.contains(&x.1.len())).map(|x| (x.0, min_gap(x.1))).collect();
        let tumours: HashSet<&str> = v.iter().map(|x| x.0).collect();
        let mut n = [0usize; 4];
        v.iter().for_each(|x| n[CUT.iter().position(|c| x.1 < c - 1e-9).unwrap()] += 1);
        let p: Vec<String> = n.iter().map(|x| format!("{:.3}", *x as f64 / v.len() as f64)).collect();
        println!("{}\t{}-{}\t{}\t{}\t{}", if fold > 1.0 { "none".into() } else { fold.to_string() }, ks.start(), ks.end(), v.len(), tumours.len(), p.join("\t"));
    }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn smallest_neighbour_gap() {
        assert!((super::min_gap(vec![1.0, 0.3, 0.42]) - 0.12).abs() < 1e-12);
    }
}
