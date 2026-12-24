//! usage: place <data dir of the set> <set.tsv> <cond> <arm1> <arm2>
//! Per condition, by tree and in all trees (right or wrong): the subclones' SNVs on the KEPT haplotype of the LOH segments that are put into the
//! trunk's cluster, and all subclonal SNVs in the right cluster (best matching of the two non-trunk clusters; only trees where both arms have 3 clusters).
//! Then a two-sided sign test between the arms.
use std::collections::HashMap;
use std::fs::read_to_string as read;

fn cols(p: &str, want: &[&str]) -> Vec<Vec<String>> {
    let t = read(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let h: Vec<&str> = t.lines().next().unwrap().split('\t').collect();
    let i: Vec<usize> = want.iter().map(|w| h.iter().position(|x| x == w).unwrap_or_else(|| panic!("{p}: no {w}"))).collect();
    t.lines().skip(1).map(|l| { let f: Vec<&str> = l.split('\t').collect(); i.iter().map(|&k| f[k].to_string()).collect() }).collect()
}
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n == 0 { f64::NAN } else if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
}
/// Two-sided sign test.
fn sign(up: u32, down: u32) -> f64 {
    let n = up + down;
    let (mut c, mut s) = (1f64, 0.0);
    for k in 0..=up.min(down) { if k > 0 { c = c * (n - k + 1) as f64 / k as f64; } s += c; }
    (2.0 * s / 2f64.powi(n as i32)).min(1.0)
}
#[derive(Clone, Copy)]
struct Tree { in_trunk: usize, kept: usize, good: Option<f64> }

fn tree(w: &str, arm: &str, hp: &str) -> Tree {
    let clone: HashMap<String, String> = cols(&format!("{w}/in/truth.tsv"), &["mutation_id", "clone"]).into_iter().map(|r| (r[0].clone(), r[1].clone())).collect();
    let (h, other) = if hp == "A" { ("1", "HP2") } else { ("2", "HP1") };
    let lost: Vec<String> = cols(&format!("{w}/in/segments.tsv"), &["segment_id", &format!("a_hp{h}"), &format!("b_hp{h}")]).into_iter().filter(|r| r[1] != r[2]).map(|r| r[0].clone()).collect();
    let on: HashMap<String, bool> = cols(&format!("{w}/in/data_hp.tsv"), &["mutation_id", "segment_id", "snv_hp"]).into_iter().map(|r| (r[0].clone(), lost.contains(&r[1]) && r[2] == other)).collect();
    let j = cols(&format!("{w}/{arm}/run.joint_tree.tsv"), &["cluster_id", "parent_id"]);
    let trunk = j.iter().find(|r| r[1] == "root").unwrap()[0].clone();
    let sub: Vec<&String> = j.iter().filter(|r| r[1] != "root").map(|r| &r[0]).collect();
    let (mut t, mut n, mut all) = (Tree { in_trunk: 0, kept: 0, good: None }, [[0usize; 2]; 2], 0);
    for r in cols(&format!("{w}/{arm}/run.precluster_joint.tsv"), &["mutation_id", "cluster_id"]) {
        let x = match clone[&r[0]].as_str() { "2" => 0, "3" => 1, _ => continue };
        all += 1;
        if on[&r[0]] { t.kept += 1; t.in_trunk += (r[1] == trunk) as usize; }
        if let Some(y) = sub.iter().position(|s| **s == r[1]).filter(|_| sub.len() == 2) { n[x][y] += 1; }
    }
    if sub.len() == 2 { t.good = Some((n[0][0] + n[1][1]).max(n[0][1] + n[1][0]) as f64 / all as f64); }
    t
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (c, arms) = (&a[3], [&a[4], &a[5]]);
    let v: Vec<[Tree; 2]> = cols(&a[2], &["seed", "hp"]).iter().map(|t| arms.map(|m| tree(&format!("{}/{c}/s{}", a[1], t[0]), m, &t[1]))).collect();
    let share = |t: &Tree| t.in_trunk as f64 / t.kept as f64;
    let test = |x: Vec<(f64, f64)>| { let (u, d) = (x.iter().filter(|p| p.1 > p.0).count() as u32, x.iter().filter(|p| p.1 < p.0).count() as u32); format!("trees higher {u}, lower {d}, p {:.1e}", sign(u, d)) };
    let has: Vec<&[Tree; 2]> = v.iter().filter(|t| t[0].kept > 0).collect();
    let sum = |i: usize| (v.iter().map(|t| t[i].in_trunk).sum::<usize>(), v.iter().map(|t| t[i].kept).sum::<usize>());
    println!("{c}: subclonal SNVs on the kept HP put into the trunk's cluster: {} {}/{}, {} {}/{}; {}", arms[0], sum(0).0, sum(0).1, arms[1], sum(1).0, sum(1).1, test(has.iter().map(|t| (share(&t[0]), share(&t[1]))).collect()));
    let g: Vec<(f64, f64)> = v.iter().filter_map(|t| Some((t[0].good?, t[1].good?))).collect();
    if !g.is_empty() && !c.starts_with('N') && !c.starts_with('M') { println!("{c}: subclonal SNVs in the right cluster ({} trees with 3 clusters in both): median {} {:.2}, {} {:.2}; {}", g.len(), arms[0], median(&mut g.iter().map(|x| x.0).collect::<Vec<_>>()), arms[1], median(&mut g.iter().map(|x| x.1).collect::<Vec<_>>()), test(g)); }
}

#[test]
fn numbers() {
    assert_eq!(median(&mut [4.0, 1.0, 2.0, 3.0]), 2.5);
    assert!((sign(6, 0) - 0.03125).abs() < 1e-12 && (sign(1, 5) - 0.21875).abs() < 1e-12 && sign(3, 3) == 1.0);
}
