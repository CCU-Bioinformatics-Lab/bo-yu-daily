//! hpcn <window Mb>：1+1 區每個視窗的 HP1／HP2 深度比（各自除以正常樣本），看視窗之間的離散程度。
//! 奇偶格各算一次：兩者的差＝視窗內的雜訊；視窗之間多出來的＝系統誤差（或真的子群拷貝數）。
use std::collections::BTreeMap;
const D: &str = "/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted";
type Bins = BTreeMap<(String, i64), Vec<(f64, f64, f64, usize)>>; // (tumour, normal, seg CN, parity)
fn load(line: &str, h: usize, w: f64) -> Bins {
    let seg: Vec<(String, f64, f64, f64)> = std::fs::read_to_string(format!("{D}/{line}/copynumber/{line}.hap{h}.cbs.split.txt")).unwrap().lines().skip(1)
        .map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1].trim_start_matches("chr").to_string(), f[2].parse().unwrap(), f[3].parse().unwrap(), f[5].parse().unwrap()) }).collect();
    let mut m: Bins = BTreeMap::new();
    for (i, l) in std::fs::read_to_string(format!("{D}/{line}/copynumber/{line}.hap{h}.copynumber.txt")).unwrap().lines().skip(1).enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        let c = f[0].trim_start_matches("chr").to_string();
        let (x, t, n): (f64, f64, f64) = (f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap());
        let Some(s) = seg.iter().find(|s| s.0 == c && x >= s.1 - 0.5 && x <= s.2 + 0.5) else { continue };
        if n < 1.0 { continue }
        m.entry((c, (x * 0.05 / w) as i64)).or_default().push((t, n, s.3, i % 2));
    }
    m
}
fn main() {
    let w: f64 = std::env::args().nth(1).unwrap().parse().unwrap();
    for line in ["HG008", "COLO829", "H209", "H1437", "H2009", "H2126", "HCC1937", "HCC1954"] {
        let (a, b) = (load(line, 1, w), load(line, 2, w));
        let ok = |v: &Vec<(f64, f64, f64, usize)>| v.len() as f64 > w / 0.05 * 0.6 && v.iter().filter(|x| x.2 > 0.8 && x.2 < 1.25).count() as f64 > 0.9 * v.len() as f64;
        let r = |v: &Vec<(f64, f64, f64, usize)>, p: usize| { let s: Vec<_> = v.iter().filter(|x| x.2 > 0.8 && x.2 < 1.25 && (p == 2 || x.3 == p)).collect(); s.iter().map(|x| x.0).sum::<f64>() / s.iter().map(|x| x.1).sum::<f64>() };
        let mut q = vec![];
        for (k, v) in &a {
            if let Some(u) = b.get(k) {
                if ok(v) && ok(u) {
                    let bases: f64 = v.iter().map(|x| x.0).sum();
                    q.push((k.clone(), r(v, 2) / r(u, 2), r(v, 0) / r(u, 0), r(v, 1) / r(u, 1), r(v, 2), r(u, 2), bases));
                }
            }
        }
        if q.len() < 4 { println!("{line}\twindows {}", q.len()); continue }
        let med = |mut v: Vec<f64>| { v.sort_by(f64::total_cmp); v[v.len() / 2] };
        let m = med(q.iter().map(|x| x.1).collect());
        let sd = |v: Vec<f64>| { let n = v.len() as f64; let c = v.iter().sum::<f64>() / n; (v.iter().map(|x| (x - c).powi(2)).sum::<f64>() / (n - 1.0)).sqrt() };
        let mad = 1.4826 * med(q.iter().map(|x| (x.1 / m - 1.0).abs()).collect());
        let half = 1.4826 * med(q.iter().map(|x| ((x.2 - x.3) / m).abs()).collect()) / 2.0;
        let h1 = med(q.iter().map(|x| x.4).collect());
        println!("{line}\twindows {}\tmedian HP1/HP2 {m:.3}\tSD {:.4}\tMAD-SD {mad:.4}\twithin-window error {half:.4}\tone HP alone SD {:.4}", q.len(), sd(q.iter().map(|x| x.1 / m).collect()), sd(q.iter().map(|x| x.4 / h1).collect()));
        for x in &q { print!("{}:{}={:.3} ", x.0 .0, x.0 .1, x.1 / m) }
        println!();
    }
}
