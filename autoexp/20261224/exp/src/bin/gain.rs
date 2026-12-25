//! gain <組 A> <arm A> <組 B> <arm B> [字首]
//! 真值固定用模擬的全部 clone（truth_tree.tsv），比 A 和 B 的群數；只算兩邊都跑完的樹。
//! 依「清單裡有沒有至少 5 個它的 SNV」分組：A 原本就全部看得到／B 補回一部分／兩邊一樣缺。有字首時寫 <字首>_a.tsv、<字首>_b.tsv。
use exp::sets::{dir, seeds};
use exp::*;
use std::collections::HashMap;

/// 清單裡有 ≥ 5 個 SNV 的 clone 數
fn visible(set: &str, s: u64) -> usize {
    let mut c: HashMap<String, usize> = HashMap::new();
    table(&format!("{}/in/truth.tsv", dir(set, s))).unwrap().iter().for_each(|r| *c.entry(r["clone"].clone()).or_default() += 1);
    c.values().filter(|x| **x >= 5).count()
}

/// (A 對, B 對, 變好, 變壞, A 差一群內, B 差一群內, A 多報, B 多報)；每列 (真值, A 答, B 答)
fn tally(v: &[(usize, usize, usize)]) -> [usize; 8] {
    let n = |f: &dyn Fn(&(usize, usize, usize)) -> bool| v.iter().filter(|x| f(x)).count();
    [
        n(&|x| x.1 == x.0), n(&|x| x.2 == x.0), n(&|x| x.1 != x.0 && x.2 == x.0), n(&|x| x.1 == x.0 && x.2 != x.0),
        n(&|x| x.1.abs_diff(x.0) <= 1), n(&|x| x.2.abs_diff(x.0) <= 1), n(&|x| x.1 > x.0), n(&|x| x.2 > x.0),
    ]
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let k = |set: &str, arm: &str, s: u64| table(&format!("{}/{arm}/tree.tsv", dir(set, s))).ok().filter(|_| std::path::Path::new(&format!("{}/{arm}/clusters.tsv", dir(set, s))).exists()).map(|t| t.len());
    let (mut group, mut left): (Vec<Vec<(usize, usize, usize)>>, Vec<u64>) = (vec![vec![]; 3], vec![]);
    let mut out = [vec![], vec![]];
    for s in seeds(&a[0]).unwrap() {
        let (Some(x), Some(y)) = (k(&a[0], &a[1], s), k(&a[2], &a[3], s)) else {
            left.push(s);
            continue;
        };
        let all = table(&format!("{}/in/truth_tree.tsv", dir(&a[0], s))).unwrap().len();
        let v = [visible(&a[0], s), visible(&a[2], s)];
        let g = if v[1] > v[0] { 1 } else if v[0] == all { 0 } else { 2 };
        group[g].push((all, x, y));
        for (i, ans) in [x, y].into_iter().enumerate() {
            out[i].push(Row { unit: format!("s{s}"), group: s.to_string(), ok: ans == all, mid: v[i] as f64 / all as f64, evidence: v[i] as u64, place: format!("真 {all} 看得到 {} 答 {ans}", v[i]) });
        }
    }
    println!("trees\tcount\tA right\tB right\tbetter\tworse\tp\tA within 1\tB within 1\tA too many\tB too many");
    let every: Vec<_> = group.concat();
    for (n, v) in [("all", &every), ("every clone already listed", &group[0]), ("more clones listed in B", &group[1]), ("still missing, same number", &group[2])] {
        let t = tally(v);
        println!("{n}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}", v.len(), t[0], t[1], t[2], t[3], sign(t[2], t[3]), t[4], t[5], t[6], t[7]);
    }
    println!("not finished in both: {} {left:?}", left.len());
    if let Some(p) = a.get(4) {
        write_trace(format!("{p}_a.tsv"), &out[0]).unwrap();
        write_trace(format!("{p}_b.tsv"), &out[1]).unwrap();
    }
}

#[test]
fn tally_by_hand() {
    // 真 4：A 答 3 B 答 4（變好）；真 3：A 對 B 答 5（變壞、多報、差兩群）；真 5：都答 5
    assert_eq!(tally(&[(4, 3, 4), (3, 3, 5), (5, 5, 5)]), [2, 2, 1, 1, 3, 2, 0, 1]);
}
