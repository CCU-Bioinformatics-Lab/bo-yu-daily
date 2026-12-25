// cellloss <cells_bins.tsv> <cell_by_branch.tsv> <planA branches tsv> <genome_share.tsv> <window Mb>
use scout5::*; use std::collections::{BTreeMap, HashMap, HashSet}; use std::io::BufRead;
fn main() {
    let a: Vec<String> = std::env::args().collect(); let w: usize = a[5].parse().unwrap();
    let mut grp: HashMap<String, &str> = HashMap::new();
    for l in gz(&a[2]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); let x = |i: usize| f[i].parse::<f64>().unwrap() >= 0.5; grp.insert(f[0].into(), if !x(3) { "H" } else if !x(4) { "GAB" } else if x(5) { "CD" } else { "EF" }); }
    let mut g4: HashSet<String> = HashSet::new(); for l in gz(&a[3]).lines() { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); if f[0] == "G4" { g4 = f[9].split(',').map(|s| s.into()).collect() } }
    let gof = |c: &str| -> String { let g = grp[c]; if g == "GAB" { if g4.contains(c) { "G4".into() } else { "GAB'".into() } } else { g.into() } };
    let mut tot: BTreeMap<String, usize> = BTreeMap::new(); for c in grp.keys() { *tot.entry(gof(c)).or_default() += 1 } println!("groups {:?}", tot);
    let mut v: HashMap<(String, usize), HashMap<String, [f64; 6]>> = HashMap::new();
    for l in gz(&a[1]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); let n = |i: usize| f[i].parse::<f64>().unwrap(); let e = v.entry((f[1].into(), f[2].parse::<usize>().unwrap() / w)).or_default().entry(f[0].into()).or_insert([0.0; 6]); for (k, i) in [3, 4, 5, 6, 7, 8].iter().enumerate() { e[k] += n(*i) } }
    let mut bulk: HashMap<(String, usize), [f64; 2]> = HashMap::new();
    for l in gz(&a[4]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); if f[0] != "PacBio" { continue } let (x, y): (f64, f64) = (f[5].parse().unwrap(), f[6].parse().unwrap()); if x + y < 50.0 { continue } let e = bulk.entry((f[1].into(), f[2].parse::<usize>().unwrap() / 1_000_000 / w)).or_default(); e[0] += x; e[1] += y }
    let mut keys: Vec<_> = v.keys().cloned().collect(); keys.sort_by_key(|k| (k.0[3..].parse::<usize>().unwrap_or(99), k.1));
    println!("window\tcells_ok\tlost_h1\tlost_h2\tmixed(0.15-0.3/0.7-0.85)\tbulk_h2share\texp_h2share_if_1+1\tlost_h1_by_group\tlost_h2_by_group");
    for k in keys { let (mut ok, mut l1, mut l2, mut mix) = (0, 0, 0, 0); let (mut b1, mut b2): (BTreeMap<String, usize>, BTreeMap<String, usize>) = Default::default();
        for (c, e) in &v[&k] { if e[0] < 300.0 || e[3] < 300.0 { continue } let (d1, d2) = (e[1] / e[0], e[4] / e[3]); if d1 + d2 < 0.6 { continue } ok += 1; let r = d1 / (d1 + d2); if r < 0.15 { l1 += 1; *b1.entry(gof(c)).or_default() += 1 } else if r > 0.85 { l2 += 1; *b2.entry(gof(c)).or_default() += 1 } else if r < 0.3 || r > 0.7 { mix += 1 } }
        if ok < 60 { continue } let bs = bulk.get(&k).map(|x| x[1] / (x[0] + x[1])).unwrap_or(f64::NAN); let n = ok as f64; let ex = (n - l2 as f64) / (2.0 * n - l1 as f64 - l2 as f64);
        if (l1 + l2 >= 3 && l1.max(l2) < ok - 2) || (bs - ex).abs() > 0.04 { println!("{}:{}-{}\t{ok}\t{l1}\t{l2}\t{mix}\t{bs:.3}\t{ex:.3}\t{:?}\t{:?}", k.0, k.1 * w, (k.1 + 1) * w, b1, b2) } }
}
