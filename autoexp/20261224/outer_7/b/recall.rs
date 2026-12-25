// 第一段找到的 SNV 所在的第二段 read，順便看得到多少第一段漏掉的 SNV 與 clone。
// 用法：recall <第一段篩過的組> <第二段全部 SNV 的組> <同一條 HP 至少幾條突變 read>
use std::collections::{HashMap, HashSet};
use std::fs;
const D: &str = "/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224";
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let min: usize = a[2].parse().unwrap();
    let mut seeds: Vec<String> = fs::read_dir(format!("{D}/{}", a[0])).unwrap().map(|x| x.unwrap().file_name().into_string().unwrap()).filter(|x| x.starts_with('s') && x[1..].parse::<u64>().is_ok()).collect();
    seeds.sort();
    let parts: Vec<Vec<String>> = (0..4).map(|k| seeds.iter().skip(k).step_by(4).cloned().collect()).collect();
    let hs: Vec<_> = parts.into_iter().map(|p| { let a = a.clone(); std::thread::spawn(move || p.iter().filter_map(|s| one(&a, s, min)).collect::<Vec<_>>()) }).collect();
    let r: Vec<_> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect();
    let n = r.len();
    let sum = |i: usize| r.iter().map(|x| x.0[i]).sum::<usize>();
    println!("trees {n}  first-pass SNVs {}  missed SNVs {} (true, in second-pass group)  regained SNVs {}", sum(0), sum(1), sum(2));
    println!("clones with >=5 SNVs simulated but <5 found: {} in {} trees; regained (>=5): {}; trees with none left: {}", sum(3), r.iter().filter(|x| x.0[3] > 0).count(), sum(4), r.iter().filter(|x| x.0[3] > 0 && x.0[4] == x.0[3]).count());
    let mut c: Vec<(f64, bool)> = r.iter().flat_map(|x| x.1.clone()).collect();
    c.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (lo, hi) in [(0.0, 0.002), (0.002, 0.005), (0.005, 0.01), (0.01, 0.02), (0.02, 0.05), (0.05, 1.1)] {
        let v: Vec<_> = c.iter().filter(|x| x.0 >= lo && x.0 < hi).collect();
        println!("lost clone CCF {lo}-{hi}: {} regained {}", v.len(), v.iter().filter(|x| x.1).count());
    }
}
fn rows(p: &str) -> Vec<Vec<String>> { fs::read_to_string(p).unwrap().lines().skip(1).map(|l| l.split('\t').map(String::from).collect()).collect() }
fn one(a: &[String], s: &str, min: usize) -> Option<([usize; 5], Vec<(f64, bool)>)> {
    let (x, y) = (format!("{D}/{}/{s}/in", a[0]), format!("{D}/{}/{s}/in", a[1]));
    if fs::metadata(format!("{y}/reads.tsv")).is_err() || fs::metadata(format!("{x}/data_hp.tsv")).is_err() { return None; }
    let found: HashSet<String> = rows(&format!("{x}/data_hp.tsv")).into_iter().map(|r| r[0].clone()).collect();
    let truth = rows(&format!("{y}/truth.tsv"));
    let ccf: HashMap<String, f64> = rows(&format!("{y}/truth_tree.tsv")).into_iter().map(|r| (r[0].clone(), r[2].parse().unwrap())).collect();
    let mut alt: HashMap<String, usize> = HashMap::new();
    for r in rows(&format!("{y}/reads.tsv")) {
        let v: Vec<(&str, &str)> = r[2].split(',').map(|z| z.split_once(':').unwrap()).collect();
        if !v.iter().any(|z| found.contains(z.0)) { continue; }
        for z in &v { if z.1 == "1" && !found.contains(z.0) { *alt.entry(z.0.to_string()).or_default() += 1; } }
    }
    let back: HashSet<&String> = alt.iter().filter(|x| *x.1 >= min).map(|x| x.0).collect();
    let mut k: HashMap<&String, [usize; 3]> = HashMap::new();
    for t in &truth { let e = k.entry(&t[1]).or_default(); e[0] += 1; if found.contains(&t[0]) { e[1] += 1 } else if back.contains(&t[0]) { e[2] += 1 } }
    let lost: Vec<(f64, bool)> = k.iter().filter(|x| x.1[0] >= 5 && x.1[1] < 5).map(|x| (ccf[*x.0], x.1[1] + x.1[2] >= 5)).collect();
    if std::env::var("EACH").is_ok() { let ans = rows(&format!("{x}/../F/tree.tsv")).len(); let small = k.values().filter(|v| v[0] >= 5).count(); let vis = k.values().filter(|v| v[1] >= 5).count(); println!("EACH\t{s}\t{}\t{small}\t{vis}\t{ans}\t{}\t{}", ccf.len(), lost.len(), lost.iter().filter(|z| z.1).count()); }
    Some(([found.len(), truth.iter().filter(|t| !found.contains(&t[0])).count(), back.len(), lost.len(), lost.iter().filter(|x| x.1).count()], lost))
}
