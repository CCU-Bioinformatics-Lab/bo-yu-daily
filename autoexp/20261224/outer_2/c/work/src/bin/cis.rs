//! cis <最小距離> <in 資料夾…>：HG008 同一條 read 上兩個 SNV 的 11/10/01/00，依兩個 SNV 自己 HP 的 VAF 分組。
//! 每個 SNV 的 VAF 用「不蓋到另一個 SNV 的讀數」算，避免同一批 read 又分組又計數。
use exp::*;
use std::collections::HashMap;
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let min: i64 = a[0].parse().unwrap();
    for d in &a[1..] {
    let mut own: HashMap<String, (f64, f64)> = HashMap::new();
    for r in table(&format!("{d}/data_hp.tsv")).unwrap() {
        let (x, y) = match r["snv_hp"].as_str() { "HP1" => ("ref_hp1", "alt_hp1"), "HP2" => ("ref_hp2", "alt_hp2"), _ => continue };
        own.insert(r["mutation_id"].clone(), (r[x].parse().unwrap(), r[y].parse().unwrap()));
    }
    let pos: HashMap<String, i64> = table(&format!("{d}/pos.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["pos"].parse().unwrap())).collect();
    let mut pair: HashMap<(String, String), [f64; 4]> = HashMap::new();
    for r in table(&format!("{d}/reads.tsv")).unwrap() {
        let mut v: Vec<(&str, bool)> = r["snvs"].split(',').map(|x| x.rsplit_once(':').unwrap()).map(|(m, z)| (m, z == "1")).filter(|x| own.contains_key(x.0)).collect();
        v.sort_by_key(|x| pos[x.0]);
        for i in 0..v.len() { for j in i + 1..v.len() {
            if pos[v[j].0] - pos[v[i].0] >= min {
                pair.entry((v[i].0.into(), v[j].0.into())).or_default()[(v[i].1 as usize) * 2 + v[j].1 as usize] += 1.0;
            }
        } }
    }
    let bin = |x: f64| if x >= 0.995 { 3 } else if x >= 0.95 { 2 } else if x >= 0.85 { 1 } else { 0 };
    let name = ["<0.85", "0.85-0.95", "0.95-0.995", "1.00"];
    let mut t: HashMap<(usize, usize), ([f64; 4], usize, f64, usize)> = HashMap::new();
    for ((i, j), n) in &pair {
        let s: f64 = n.iter().sum();
        let f = |m: &str, rf: f64| { let (r, al) = own[m]; let (r, al) = (r - rf, al - (s - rf)); (r + al >= 10.0).then(|| al / (r + al)) };
        let (Some(x), Some(y)) = (f(i, n[0] + n[1]), f(j, n[0] + n[2])) else { continue };
        let e = t.entry((bin(x).min(bin(y)), bin(x).max(bin(y)))).or_default();
        for k in 0..4 { e.0[k] += n[k]; }
        e.1 += 1;
        e.2 += (n[0] + n[1]) * (n[0] + n[2]) / s;
        e.3 += (n[0] > 0.0) as usize;
    }
    println!("== {d}\nVAF bins (outside the pair)\tpairs\tn11\tn10\tn01\tn00\tn00 expected if independent\tpairs with any 00");
    let mut k: Vec<_> = t.keys().copied().collect();
    k.sort();
    for q in k { let e = &t[&q]; println!("{} x {}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}", name[q.0], name[q.1], e.1, e.0[3], e.0[2], e.0[1], e.0[0], e.2, e.3); }
    }
}
