// Block jackknife (1 Mb) of var/binomial of the het VAF, away from indels, per chromosome and per depth half.
use std::collections::{BTreeMap, HashMap};
use std::fs;
fn main() {
    let rd = |p: String| -> Vec<Vec<String>> { fs::read_to_string(p).unwrap().lines().map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect() };
    let mut all: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
    for c in ["chr20", "chr22"] {
        let bed: Vec<(i64, i64)> = rd(format!("bench_{c}.bed")).iter().map(|r| (r[1].parse().unwrap(), r[2].parse().unwrap())).collect();
        let inb = |p: i64| { let i = bed.partition_point(|x| x.1 < p); i < bed.len() && bed[i].0 < p };
        let mut t: HashMap<i64, String> = HashMap::new(); let mut ind = vec![];
        for r in rd(format!("truth_{c}.tsv")) { let p: i64 = r[1].parse().unwrap();
            if r[3].len() == 1 && r[4].len() == 1 && r[4] != "*" { let g = &r[8][..3]; if g == "0|1" || g == "1|0" { t.insert(p, r[4].clone()); } } else { ind.push(p); } }
        ind.sort();
        for r in rd(format!("ont_{c}.tsv")) { let p: i64 = r[1].parse().unwrap();
            if !inb(p) || t.get(&p) != Some(&r[4]) { continue; }
            let i = ind.partition_point(|x| *x < p - 50); if i < ind.len() && ind[i] <= p + 50 { continue; }
            let k: Vec<&str> = r[7].split(':').collect(); let v: Vec<&str> = r[8].split(':').collect();
            let ad: Vec<f64> = v[k.iter().position(|x| *x == "AD").unwrap()].split(',').map(|x| x.parse().unwrap()).collect();
            let n = ad[0] + ad[1]; if n < 20.0 || n > 80.0 { continue; }
            all.entry(format!("{c}:{:03}", p / 1_000_000)).or_default().push((ad[1], n)); }
    }
    let st = |skip: Option<&String>, lo: f64, hi: f64| { let (mut s, mut c) = (0.0, 0.0);
        for (k, v) in &all { if Some(k) == skip { continue; } for x in v { if x.1 >= lo && x.1 < hi { s += (x.0 - 0.4965 * x.1).powi(2) / (0.25 * x.1); c += 1.0; } } } s / c };
    for (nm, lo, hi) in [("all", 0.0, 99.0), ("n<45", 0.0, 45.0), ("n>=45", 45.0, 99.0), ("n>=55", 55.0, 99.0)] {
        let f = st(None, lo, hi); let b = all.len() as f64;
        let j: Vec<f64> = all.keys().map(|k| st(Some(k), lo, hi)).collect(); let m = j.iter().sum::<f64>() / b;
        println!("{nm}: var/binomial {:.3} SE {:.3} ({} blocks)", f, ((b - 1.0) / b * j.iter().map(|x| (x - m).powi(2)).sum::<f64>()).sqrt(), b);
    }
}
