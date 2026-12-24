//! blend <set> <armA> <armB> <輸出 arm>：兩個模型（例如沒有、有中性尾巴）依對數證據加權平均「看得到幾群」的機率，
//! 在兩個模型各自的答案裡選平均後機率較高的，照抄那個模型的分群與樹（同票選證據較高的）。
//! 兩個 arm 必須用同一份讀數、同一組群數先驗，對數證據才能相比。
use exp::sets::*;
use exp::smc::logsum;

use std::{collections::BTreeMap, fs};

/// (各群數平均後的對數證據, 看得到幾群的機率)
fn read(text: &str) -> (f64, BTreeMap<usize, f64>) {
    let mut z = vec![];
    let mut seen = BTreeMap::new();
    for l in text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == "# seen" {
            seen.insert(f[1].parse().unwrap(), f[2].parse().unwrap());
        } else if !l.starts_with('#') {
            z.push(f[1].parse().unwrap());
        }
    }
    (logsum(&z), seen)
}

/// 選 0（A）或 1（B）；第二個值是 B 的權重。
fn pick(m: &[(f64, BTreeMap<usize, f64>); 2]) -> (usize, f64) {
    let w = 1.0 / (1.0 + (m[0].0 - m[1].0).exp());
    let at = |k: usize| (1.0 - w) * m[0].1.get(&k).unwrap_or(&0.0) + w * m[1].1.get(&k).unwrap_or(&0.0);
    let own = |x: &BTreeMap<usize, f64>| *x.iter().max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
    let (a, b) = (own(&m[0].1), own(&m[1].1));
    let i = if a == b { w >= 0.5 } else { at(b) > at(a) };
    (i as usize, w)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mut nb, mut diff, mut ws) = (0, 0, vec![]);
    let s = seeds(&a[0]).unwrap();
    for &x in &s {
        let d = dir(&a[0], x);
        let m = [&a[1], &a[2]].map(|r| read(&fs::read_to_string(format!("{d}/{r}/post.tsv")).unwrap()));
        let (i, w) = pick(&m);
        nb += i;
        ws.push(w);
        let rows = |r: &str| fs::read_to_string(format!("{d}/{r}/tree.tsv")).unwrap().lines().count();
        diff += (rows(&a[1]) != rows(&a[2])) as usize;
        let o = format!("{d}/{}", a[3]);
        fs::create_dir_all(&o).unwrap();
        for f in ["clusters.tsv", "tree.tsv", "post.tsv"] {
            fs::write(format!("{o}/{f}"), fs::read(format!("{d}/{}/{f}", a[1 + i])).unwrap()).unwrap();
        }
    }
    ws.sort_by(f64::total_cmp);
    println!("{}: {} trees, group counts differ in {diff}; took {} {nb} times; weight of {} median {:.3}, above one half in {}", a[0], s.len(), a[2], a[2], ws[ws.len() / 2], ws.iter().filter(|x| **x > 0.5).count());
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn heavier_model_wins_unless_the_other_is_much_surer() {
        let m = |z: f64, a: f64| (z, BTreeMap::from([(3, a), (4, 1.0 - a)]));
        // 權重各半：3 群 0.6 對 4 群 0.9，平均 3 群 0.35
        let (i, w) = pick(&[m(-10.0, 0.6), m(-10.0, 0.1)]);
        assert!(i == 1 && (w - 0.5).abs() < 1e-12);
        // A 的證據大 5：照 A
        assert_eq!(pick(&[m(-10.0, 0.6), m(-15.0, 0.1)]).0, 0);
        let (z, s) = read("k\tlnz\tspread\n1\t-2.0\t0\n2\t-2.0\t0\n# seen\t2\t0.7\n# tail\t0.1\t3\n");
        assert!((z - (-2.0 + 2f64.ln())).abs() < 1e-12 && s[&2] == 0.7);
    }
}
