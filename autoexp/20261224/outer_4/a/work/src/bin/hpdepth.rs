//! hpdepth <視窗 Mb> <data_hp.tsv A> <data_hp.tsv B>：同一批 1+1 位點的 HP1、HP2 read 數，每個視窗加總，看 HP2/HP1 的誤差是不是只有抽樣。
//! 兩個檔案是同一個 bulk 的兩種定序；真的拷貝數差異兩邊都會有，技術偏差不一定。
use exp::*;
use std::collections::BTreeMap;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mb: f64 = a[0].parse().unwrap();
    let get = |f: &str| {
        let mut m: BTreeMap<(String, usize), [f64; 3]> = BTreeMap::new();
        for r in table(f).unwrap() {
            let id: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
            let p: f64 = id[2].parse().unwrap();
            let q = |c: &str| r[c].trim().parse::<f64>().unwrap();
            let e = m.entry((id[3].to_string(), (p / 1e6 / mb) as usize)).or_default();
            e[0] += q("ref_hp1") + q("alt_hp1");
            e[1] += q("ref_hp2") + q("alt_hp2");
            e[2] += 1.0;
        }
        m
    };
    let (x, y) = (get(&a[1]), get(&a[2]));
    // 兩條 HP 的對數比與它的抽樣變異（卜瓦松；同一條 read 只算一個位點附近，位點間隔遠大於 read）
    let l = |v: &[f64; 3]| ((v[1] / v[0]).ln(), 1.0 / v[0] + 1.0 / v[1]);
    println!("chr\twindow\tsites\tHP2/HP1 A\tSE\tHP2/HP1 B\tSE");
    let mut z = vec![];
    for (k, v) in &x {
        let Some(w) = y.get(k) else { continue };
        if v[2] < 20.0 { continue }
        let (p, q) = (l(v), l(w));
        println!("{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}", k.0, k.1, v[2], p.0.exp(), p.0.exp() * p.1.sqrt(), q.0.exp(), q.0.exp() * q.1.sqrt());
        z.push((p, q));
    }
    let n = z.len() as f64;
    let med = |f: &dyn Fn(&((f64, f64), (f64, f64))) -> f64| { let mut v: Vec<f64> = z.iter().map(f).collect(); v.sort_by(f64::total_cmp); v[v.len() / 2] };
    for (name, f) in [("A", 0), ("B", 1)] {
        let g = |t: &((f64, f64), (f64, f64))| if f == 0 { t.0 } else { t.1 };
        let m = med(&|t| g(t).0);
        let mad = 1.4826 * med(&|t| (g(t).0 - m).abs());
        let s = (z.iter().map(|t| (g(t).0 - m).powi(2)).sum::<f64>() / n).sqrt();
        let e = (z.iter().map(|t| g(t).1).sum::<f64>() / n).sqrt();
        println!("{name}: windows {n}, median ln ratio {m:.4}, SD {s:.4}, robust SD {mad:.4}, expected sampling SD {e:.4}");
    }
    let d = med(&|t| t.0 .0 - t.1 .0);
    let mad = 1.4826 * med(&|t| (t.0 .0 - t.1 .0 - d).abs());
    let s = (z.iter().map(|t| (t.0 .0 - t.1 .0 - d).powi(2)).sum::<f64>() / n).sqrt();
    let e = (z.iter().map(|t| t.0 .1 + t.1 .1).sum::<f64>() / n).sqrt();
    println!("A - B: median {d:.4}, SD {s:.4}, robust SD {mad:.4}, expected sampling SD {e:.4}");
}
