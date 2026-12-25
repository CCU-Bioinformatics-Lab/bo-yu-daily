// bulkccf <bulk_hp.tsv> <genome_share.tsv> <site_groups.tsv> : own-haplotype VAF by clone label and region, with dispersion against one shared CCF
use scout5::*; use std::collections::{BTreeMap, HashMap}; use std::io::BufRead;
fn main() { let a: Vec<String> = std::env::args().collect();
    let mut sh: HashMap<(String, usize), [f64; 2]> = HashMap::new();
    for l in gz(&a[2]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); if f[0] != "PacBio" { continue } let (x, y): (f64, f64) = (f[5].parse().unwrap(), f[6].parse().unwrap()); if x + y < 50.0 { continue } let e = sh.entry((f[1].into(), f[2].parse::<usize>().unwrap() / 3_000_000)).or_default(); e[0] += x; e[1] += y }
    let mut cells: HashMap<String, Vec<u32>> = HashMap::new(); for l in gz(&a[3]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); cells.insert(format!("{}:{}", f[0], f[1]), f[5..].iter().map(|x| x.parse().unwrap()).collect()); }
    let mut g: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
    for l in gz(&a[1]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); let pos: usize = f[1].parse().unwrap(); let n: Vec<f64> = f[5..11].iter().map(|x| x.parse().unwrap()).collect(); let c = &cells[&format!("{}:{}", f[0], f[1])];
        let s = match sh.get(&(f[0].to_string(), pos / 3_000_000)) { Some(e) => e[1] / (e[0] + e[1]), None => continue };
        let h = if n[0] >= n[2] { 1 } else { 2 }; let (x, m) = if h == 1 { (n[0], n[0] + n[1]) } else { (n[2], n[2] + n[3]) }; if n[0] + n[2] < 1.0 { continue }
        let q2 = f[0] == "chr2" && pos > 90_000_000 && pos < 242_000_000; let reg = if q2 { format!("chr2q_h{h}") } else if f[0] == "chr10" { if pos < 39_000_000 { format!("chr10a_h{h}") } else { format!("chr10b_h{h}") } } else if s > 0.47 && s < 0.53 && f[0] != "chrX" { "1+1".into() } else { continue };
        let mut lab = f[4].to_string(); if lab == "EF" { lab = if c[3] >= 24 { "EF_all".into() } else if c[3] >= 10 { "EF_part".into() } else { "EF_few".into() } } if lab == "CD" && c[4] < 8 { lab = "CD_few".into() } if lab == "G4" && c[1] < 25 { lab = "G4_part".into() }
        if m < 10.0 { continue } g.entry(format!("{reg}\t{lab}")).or_default().push((x, m)); }
    println!("region\tlabel\tSNVs\treads_per_HP\tpooled_HP_VAF\tse\tchi2/df\tp10\tmedian\tp90");
    for (k, v) in g { if v.len() < 3 { continue } let (x, m) = v.iter().fold((0.0, 0.0), |s, e| (s.0 + e.0, s.1 + e.1)); let p = x / m; let c: f64 = v.iter().map(|e| (e.0 - e.1 * p).powi(2) / (e.1 * p * (1.0 - p)).max(1e-9)).sum::<f64>() / (v.len() - 1) as f64; let mut r: Vec<f64> = v.iter().map(|e| e.0 / e.1).collect();
        println!("{k}\t{}\t{:.0}\t{p:.3}\t{:.3}\t{c:.2}\t{:.2}\t{:.2}\t{:.2}", v.len(), m / v.len() as f64, (p * (1.0 - p) / m * c.max(1.0)).sqrt(), quant(&mut r, 0.1), quant(&mut r, 0.5), quant(&mut r, 0.9)); } }
