//! hpnorm <視窗 Mb> <腫瘤 A> <正常 A> <腫瘤 B> <正常 B>（hgdrop 的 germ.tsv）：HP2/HP1 read 數比，腫瘤除以正常；誤差用 1 Mb 區塊的 jackknife。
use exp::*;
use std::collections::{BTreeMap, HashMap};
type W = (String, usize);

fn get(f: &str, mb: f64) -> BTreeMap<W, HashMap<usize, [f64; 2]>> {
    let mut m: BTreeMap<W, HashMap<usize, [f64; 2]>> = BTreeMap::new();
    for l in std::fs::read_to_string(f).unwrap().lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        let p: f64 = c[1].parse::<f64>().unwrap() / 1e6;
        m.entry((c[0].into(), (p / mb) as usize)).or_default().entry(p as usize).or_default()[(c[2] == "2") as usize] += c[5].parse::<f64>().unwrap();
    }
    m
}
/// (ln 比, 標準誤)
fn ratio(b: &HashMap<usize, [f64; 2]>) -> (f64, f64) {
    let s = b.values().fold([0.0, 0.0], |a, x| [a[0] + x[0], a[1] + x[1]]);
    let n = b.len() as f64;
    let l = |a: f64, b: f64| (b / a).ln();
    let v: Vec<f64> = b.values().map(|x| l(s[0] - x[0], s[1] - x[1])).collect();
    let m = v.iter().sum::<f64>() / n;
    (l(s[0], s[1]), ((n - 1.0) / n * v.iter().map(|x| (x - m).powi(2)).sum::<f64>()).sqrt())
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mb: f64 = a[0].parse().unwrap();
    let t: Vec<_> = a[1..].iter().map(|f| get(f, mb)).collect();
    println!("chr\twindow\tblocks\ttumour A (se)\tnormal A (se)\ttumour B (se)\tnormal B (se)\tA corrected (se)\tB corrected (se)");
    let mut z = vec![];
    for (k, b) in &t[0] {
        if b.len() < 10 || t[1..].iter().any(|m| m.get(k).is_none_or(|x| x.len() < 10)) { continue }
        let r: Vec<(f64, f64)> = t.iter().map(|m| ratio(&m[k])).collect();
        let (x, y) = ((r[0].0 - r[1].0, r[0].1.hypot(r[1].1)), (r[2].0 - r[3].0, r[2].1.hypot(r[3].1)));
        println!("{}\t{}\t{}\t{}\t{:.3} ({:.3})\t{:.3} ({:.3})", k.0, k.1, b.len(), r.iter().map(|x| format!("{:.3} ({:.3})", x.0.exp(), x.1)).collect::<Vec<_>>().join("\t"), x.0.exp(), x.1, y.0.exp(), y.1);
        z.push((r, x, y));
    }
    let sd = |v: Vec<(f64, f64)>| {
        let n = v.len() as f64;
        let mut s: Vec<f64> = v.iter().map(|x| x.0).collect();
        s.sort_by(f64::total_cmp);
        let m = s[s.len() / 2];
        let mut d: Vec<f64> = s.iter().map(|x| (x - m).abs()).collect();
        d.sort_by(f64::total_cmp);
        format!("n {n}, median {:.3}, SD {:.3}, robust SD {:.3}, mean jackknife SE {:.3}", m, (s.iter().map(|x| (x - m).powi(2)).sum::<f64>() / n).sqrt(), 1.4826 * d[d.len() / 2], (v.iter().map(|x| x.1 * x.1).sum::<f64>() / n).sqrt())
    };
    for (i, n) in ["tumour A", "normal A", "tumour B", "normal B"].iter().enumerate() { println!("{n}: {}", sd(z.iter().map(|x| x.0[i]).collect())); }
    println!("A corrected: {}", sd(z.iter().map(|x| x.1).collect()));
    println!("B corrected: {}", sd(z.iter().map(|x| x.2).collect()));
    println!("A - B, normals: {}", sd(z.iter().map(|x| (x.0[1].0 - x.0[3].0, x.0[1].1.hypot(x.0[3].1))).collect()));
    println!("A - B, corrected: {}", sd(z.iter().map(|x| (x.1 .0 - x.2 .0, x.1 .1.hypot(x.2 .1))).collect()));
}
