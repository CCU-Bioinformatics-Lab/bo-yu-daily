// mk <src set> <out dir> <n trees>: from 240x trees, write three depth layouts (keep 1/6 = 40x):
//   focus: SNVs sharing a read with another SNV stay at 240x, lone SNVs go to 40x
//   rev:   the opposite;  uni: everything to 40x
use std::collections::{HashMap, HashSet};
use std::fs::*;
struct R(u64);
impl R { fn f(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 }
  fn keep(&mut self, n: usize, p: f64) -> usize { (0..n).filter(|_| self.f() < p).count() } }
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (src, out, want): (&str, &str, usize) = (&a[1], &a[2], a[3].parse().unwrap());
    let mut got = 0;
    for l in read_to_string(format!("{src}/list.tsv")).unwrap().lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        let (seed, gap): (&str, f64) = (c[0], c[6].parse().unwrap());
        let d = format!("{src}/s{seed}");
        let Ok(cl) = read_to_string(format!("{d}/t1/clusters.tsv")) else { continue };
        let ka = cl.lines().skip(1).map(|x| x.split('\t').nth(1).unwrap()).collect::<HashSet<_>>().len();
        let k: usize = c[1].parse().unwrap();
        if ka != k || gap >= 0.05 || got >= want { continue; }
        got += 1;
        let hp = read_to_string(format!("{d}/in/data_hp.tsv")).unwrap();
        let h: Vec<&str> = hp.lines().next().unwrap().split('\t').collect();
        let ix: HashMap<&str, usize> = h.iter().enumerate().map(|(i, x)| (*x, i)).collect();
        let rd = read_to_string(format!("{d}/in/reads.tsv")).unwrap();
        let split = |x: &str| -> Vec<(String, usize)> { x.split('\t').nth(2).unwrap().split(',').map(|y| { let (m, v) = y.split_once(':').unwrap(); (m.to_string(), (v == "1") as usize) }).collect() };
        let mut multi: HashMap<String, (usize, usize)> = HashMap::new();
        for r in rd.lines().skip(1) { for (m, v) in split(r) { let e = multi.entry(m).or_default(); e.0 += v; e.1 += 1; } }
        for arm in ["focus", "rev", "uni"] {
            let mut g = R(seed.parse::<u64>().unwrap() * 7919 + arm.len() as u64 * 104729 + 1);
            for _ in 0..20 { g.f(); }
            let (pl, ps) = match arm { "focus" => (1.0, 1.0 / 6.0), "rev" => (1.0 / 6.0, 1.0), _ => (1.0 / 6.0, 1.0 / 6.0) };
            let o = format!("{out}/s{seed}.{arm}/in");
            create_dir_all(&o).unwrap();
            let mut km: HashMap<String, (usize, usize)> = HashMap::new();
            let mut t = String::from("read_id\thap\tsnvs\n");
            for r in rd.lines().skip(1) { if g.f() < pl { t += r; t.push('\n'); for (m, v) in split(r) { let e = km.entry(m).or_default(); e.0 += v; e.1 += 1; } } }
            write(format!("{o}/reads.tsv"), t).unwrap();
            let mut t = format!("{}\n", h.join("\t"));
            for r in hp.lines().skip(1) {
                let mut x: Vec<String> = r.split('\t').map(|s| s.to_string()).collect();
                let (ca, cr) = match x[ix["snv_hp"]].as_str() { "HP1" => ("alt_hp1", "ref_hp1"), "HP2" => ("alt_hp2", "ref_hp2"), _ => { continue } };
                let (al, re): (usize, usize) = (x[ix[ca]].parse().unwrap(), x[ix[cr]].parse().unwrap());
                let (ma, mn) = multi.get(&x[0]).copied().unwrap_or((0, 0));
                let p = if mn > 0 { pl } else { ps };
                let (qa, qn) = km.get(&x[0]).copied().unwrap_or((0, 0));
                x[ix[ca]] = (qa + g.keep(al - ma, p)).to_string();
                x[ix[cr]] = (qn - qa + g.keep(re - (mn - ma), p)).to_string();
                t += &x.join("\t"); t.push('\n');
            }
            write(format!("{o}/data_hp.tsv"), t).unwrap();
            copy(format!("{d}/in/pos.tsv"), format!("{o}/pos.tsv")).unwrap();
        }
        println!("s{seed}\t{k}\t{gap}\t{}", multi.len());
    }
}
