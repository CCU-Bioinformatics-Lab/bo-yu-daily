//! usage: place <set dir> <set.tsv> <score.txt> <cond:arm,...>   (description only)
//! Per tree: is it right, the CCF sum of the two siblings, and the SNVs of the sibling WITHOUT the LOH that are seen on the lost haplotype
//! (count, and their expected alt fraction c / (1 - c_carrier): near 1 they look like trunk SNVs). Then per condition, in the right trees:
//! sibling SNVs in the right cluster (the better of the two ways to match the clusters) against all of them in the bigger clone.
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
/// Scored rows of one condition and arm: seed -> right.
fn right(score: &str, c: &str, a: &str) -> HashMap<String, bool> {
    score.lines().skip_while(|l| !l.starts_with(&format!("{c}\t{a}\t"))).skip(1).take_while(|l| l.starts_with("    ")).map(|l| (l.split_whitespace().next().unwrap().to_string(), l.ends_with("RIGHT"))).collect()
}
/// n[true sibling][cluster]: share in the right cluster under the better matching.
fn matched(n: [[usize; 2]; 2], all: usize) -> f64 { (n[0][0] + n[1][1]).max(n[0][1] + n[1][0]) as f64 / all as f64 }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let score = read(&a[3]).unwrap();
    let mut out = String::from("cond\tarm\tright\tsibling SNVs placed right (median)\tall in the bigger clone (median)\n");
    println!("cond\tarm\tseed\tright\tccf_a + ccf_b\tcarrier\tother sibling's SNVs seen on the lost HP\ttheir expected alt fraction");
    for q in a[4].split(',') {
        let (c, arm) = q.split_once(':').unwrap();
        let ok = right(&score, c, arm);
        let (mut good, mut base) = (vec![], vec![]);
        for t in cols(&a[2], &["seed", "hp", "who", "ccf_a", "ccf_b"]) {
            let w = format!("{}/{c}/s{}", a[1], t[0]);
            let (ca, cb): (f64, f64) = (t[3].parse().unwrap(), t[4].parse().unwrap());
            let clone: HashMap<String, String> = cols(&format!("{w}/in/truth.tsv"), &["mutation_id", "clone"]).into_iter().map(|r| (r[0].clone(), r[1].clone())).collect();
            if c != "L0" {
                let h = if t[1] == "A" { "1" } else { "2" };
                let (other, x) = if t[2] == "A" { ("3", cb / (1.0 - ca)) } else { ("2", ca / (1.0 - cb)) };
                let lost: Vec<String> = cols(&format!("{w}/in/segments.tsv"), &["segment_id", &format!("a_hp{h}"), &format!("b_hp{h}")]).into_iter().filter(|r| r[1] != r[2]).map(|r| r[0].clone()).collect();
                let n = cols(&format!("{w}/in/data_hp.tsv"), &["mutation_id", "segment_id", "snv_hp", &format!("alt_hp{h}")]).iter().filter(|r| clone[&r[0]] == other && lost.contains(&r[1]) && r[2] == format!("HP{h}") && r[3].parse::<f64>().unwrap() >= 1.0).count();
                println!("{c}\t{arm}\t{}\t{}\t{:.3}\t{}\t{n}\t{x:.2}", t[0], ok[&t[0]], ca + cb, t[2]);
            }
            if !ok[&t[0]] { continue; }
            let j = cols(&format!("{w}/{arm}/run.joint_tree.tsv"), &["cluster_id", "parent_id"]);
            let sub: Vec<&String> = j.iter().filter(|r| r[1] != "root").map(|r| &r[0]).collect();
            let (mut n, mut all) = ([[0usize; 2]; 2], [0usize; 2]);
            for r in cols(&format!("{w}/{arm}/run.precluster_joint.tsv"), &["mutation_id", "cluster_id"]) {
                let x = match clone[&r[0]].as_str() { "2" => 0, "3" => 1, _ => continue };
                all[x] += 1;
                if let Some(y) = sub.iter().position(|s| **s == r[1]) { n[x][y] += 1; }
            }
            good.push(matched(n, all[0] + all[1]));
            base.push(all[0].max(all[1]) as f64 / (all[0] + all[1]) as f64);
        }
        out += &format!("{c}\t{arm}\t{}\t{:.2}\t{:.2}\n", good.len(), median(&mut good), median(&mut base));
    }
    println!("\n{out}");
}

#[test]
fn numbers() {
    assert_eq!(median(&mut [4.0, 1.0, 2.0, 3.0]), 2.5);
    assert_eq!(matched([[1, 8], [5, 2]], 20), 0.65);
}
