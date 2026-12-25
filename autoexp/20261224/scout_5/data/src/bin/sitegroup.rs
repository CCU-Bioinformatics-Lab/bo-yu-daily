// sitegroup <cells_sites.tsv> <cell_by_branch.tsv> <planA branches tsv> <sites.tsv> <out> : cells calling each SNV (alt >= 2), by group
use scout5::*; use std::collections::{HashMap, HashSet}; use std::io::{BufRead, Write};
fn main() { let a: Vec<String> = std::env::args().collect(); let mut grp: HashMap<String, usize> = HashMap::new();
    let mut g4: HashSet<String> = HashSet::new(); for l in gz(&a[3]).lines() { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); if f[0] == "G4" { g4 = f[9].split(',').map(|s| s.into()).collect() } }
    for l in gz(&a[2]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); let x = |i: usize| f[i].parse::<f64>().unwrap() >= 0.5; let g = if !x(3) { 0 } else if !x(4) { if g4.contains(f[0]) { 1 } else { 2 } } else if x(5) { 4 } else { 3 }; grp.insert(f[0].into(), g); }
    let mut n: HashMap<String, [u32; 5]> = HashMap::new();
    for l in gz(&a[1]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); if f[6].parse::<u32>().unwrap() < 2 { continue } n.entry(format!("{}\t{}\t{}\t{}", f[0], f[1], f[2], f[3])).or_default()[grp[f[5]]] += 1; }
    let mut o = std::io::BufWriter::new(std::fs::File::create(&a[5]).unwrap()); writeln!(o, "chrom\tpos\tref\talt\tlabel\tH8\tG4_45\tGABo_18\tEF32\tCD16").unwrap();
    for l in gz(&a[4]).lines().skip(1) { let l = l.unwrap(); let k = l.rsplitn(2, '\t').nth(1).unwrap(); let e = n.get(k).copied().unwrap_or_default(); writeln!(o, "{l}\t{}", e.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t")).unwrap(); } println!("sites {}", n.len()); }
