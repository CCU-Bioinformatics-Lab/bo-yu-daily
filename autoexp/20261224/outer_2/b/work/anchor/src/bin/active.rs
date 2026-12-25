//! active <first N> <threads> <most loci> <out dir>：第二段只加深「能分辨前兩名群數答案」的 SNV。
//! 第一段 40×（dev.pe4）→ T1 → 前兩名群數答案不同的地方：被拆成兩群的那一群。只對那群的 SNV（最多 N 個）換成 1000× 的讀數，其他維持 40×。
//! 對照：隨機挑一樣多的 SNV 換成 1000×。全部都換＝dev.t1000.pe4 的 t1。選點不看真值。
use exp::mix::*;
use exp::sets::*;
use exp::smc::*;
use exp::*;
use std::collections::{HashMap, HashSet};
use std::fs;
fn opt(seed: u64) -> Opt {
    Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 }
}
fn get(p: &str) -> Data {
    let mut d = load(p, false, 1e-6, false).unwrap();
    d.purity_sd = PURITY_SD;
    if let Some(q) = d.pre.as_mut() {
        q.purity_sd = PURITY_SD;
    }
    d
}
fn mixed(shallow: &str, deep: &str, z: &str, s: &HashSet<String>) {
    fs::create_dir_all(z).unwrap();
    let rd = |d: &str, f: &str| fs::read_to_string(format!("{d}/{f}")).unwrap();
    let body = |t: String| t.split_once('\n').unwrap().1.to_string();
    let (yes, no) = (|m: &str| s.contains(m), |m: &str| !s.contains(m));
    for f in ["data_hp.tsv", "pos.tsv", "truth.tsv", "found.tsv"] {
        let (a, b) = if f == "found.tsv" { (rd(deep, f), String::from("mutation_id\tdepth\n")) } else { (rd(deep, f), rd(shallow, f)) };
        let col = a.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
        // 沒加深的 SNV：發現深度就是自己的深度
        let rest = if f == "found.tsv" {
            table(&format!("{shallow}/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"] != "NA" && !s.contains(&r["mutation_id"])).map(|r| { let h = r["snv_hp"].to_lowercase(); format!("{}\t{}\n", r["mutation_id"], r[&format!("ref_{h}")].parse::<f64>().unwrap() as usize + r[&format!("alt_{h}")].parse::<f64>().unwrap() as usize) }).collect()
        } else { body(keep(&b, col, &no)) };
        fs::write(format!("{z}/{f}"), keep(&a, col, &yes) + &rest).unwrap();
    }
    let sh: String = body(trim_reads(&rd(shallow, "reads.tsv"), &no)).lines().map(|l| format!("s{l}\n")).collect();
    fs::write(format!("{z}/reads.tsv"), trim_reads(&rd(deep, "reads.tsv"), &yes) + &sh).unwrap();
    fs::write(format!("{z}/truth_tree.tsv"), rd(shallow, "truth_tree.tsv")).unwrap();
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let most: usize = a[2].parse().unwrap();
    let s: Vec<u64> = seeds("dev.pe4").unwrap().into_iter().take(a[0].parse().unwrap()).collect();
    let r = parallel(&s, a[1].parse().unwrap(), |&seed| {
        let (x, y) = (format!("{}/in", dir("dev.pe4", seed)), format!("{}/in", dir("dev.t1000.pe4", seed)));
        let d = get(&x);
        let mut v = fit(&d, &opt(seed)).seen(&d, 5, seed);
        v.sort_by(|p, q| q.1.total_cmp(&p.1));
        let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let full = parents(&format!("{x}/truth_tree.tsv")).unwrap();
        let g0 = grade(&clone, &full, &d.names, &answer(&format!("{}/T1", dir("dev.pe4", seed))).unwrap());
        let g3 = grade(&clone, &full, &d.names, &answer(&format!("{}/t1", dir("dev.t1000.pe4", seed))).unwrap());
        let off = |k: usize| k.abs_diff(g0.k5).min(k.abs_diff(g0.k1));
        // 少的那個答案裡，被多的答案切得最開的一群
        let (few, many) = if v[0].0 < v[1].0 { (&v[0].2, &v[1].2) } else { (&v[1].2, &v[0].2) };
        let (p, q) = (d.labels(few), d.labels(many));
        let split = |c: usize| { let mut n = vec![0; many.pi.len()]; p.iter().zip(&q).filter(|z| *z.0 == c).for_each(|z| n[*z.1] += 1); n.sort(); if n.len() > 1 { n[n.len() - 2] } else { 0 } };
        let c = (0..few.pi.len()).max_by_key(|c| split(*c)).unwrap();
        let mut g = Rng::new(seed ^ 0xAC71);
        let mut draw = |mut m: Vec<usize>, n: usize| -> HashSet<String> { (0..n.min(m.len())).map(|_| { let i = g.below(m.len()); d.names[m.swap_remove(i)].clone() }).collect() };
        let pick = draw((0..d.len()).filter(|i| p[*i] == c).collect(), most);
        let rand = draw((0..d.len()).collect(), pick.len());
        let mut out = vec![];
        for (n, s) in [("pick", &pick), ("rand", &rand)] {
            let z = format!("{}/{n}/s{seed}/in", a[3]);
            mixed(&x, &y, &z, s);
            let e = get(&z);
            let k = fit(&e, &opt(seed)).seen(&e, 5, seed).into_iter().max_by(|p, q| p.1.total_cmp(&q.1)).unwrap().0;
            out.push(k);
        }
        let l = format!("{seed}\t{}\t{}\t{}\t{:.2}/{:.2}\tk {} | {} {} | {}\toff {} {} {} {}", g0.k5, d.len(), pick.len(), v[0].1, v[1].1, g0.k, out[0], out[1], g3.k, g0.off, off(out[0]), off(out[1]), g3.off);
        println!("{l}");
        (g0.off, off(out[0]), off(out[1]), g3.off, pick.len(), d.len())
    });
    let n = r.len() as f64;
    let c = |f: &dyn Fn(&(usize, usize, usize, usize, usize, usize)) -> bool| r.iter().filter(|x| f(x)).count();
    println!("## {} trees; loci deepened {:.0} of {:.0}", r.len(), r.iter().map(|x| x.4).sum::<usize>() as f64 / n, r.iter().map(|x| x.5).sum::<usize>() as f64 / n);
    println!("## K right: 40x {}  picked loci {}  random loci {}  all loci {}", c(&|x| x.0 == 0), c(&|x| x.1 == 0), c(&|x| x.2 == 0), c(&|x| x.3 == 0));
    println!("## off <= 1: 40x {}  picked {}  random {}  all {}", c(&|x| x.0 <= 1), c(&|x| x.1 <= 1), c(&|x| x.2 <= 1), c(&|x| x.3 <= 1));
    println!("## picked vs random: better {} worse {}", c(&|x| x.1 == 0 && x.2 > 0), c(&|x| x.1 > 0 && x.2 == 0));
}
