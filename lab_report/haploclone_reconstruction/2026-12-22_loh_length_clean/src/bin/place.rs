//! usage: place <test dir> <test.tsv> <test_score.txt> <cond:arm,...>   (added after the test; description only)
//! In the trees scored right: are the parent's and the child's SNVs in the right cluster, and how many parent SNVs were seen on the haplotype the child lost?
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

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let score = read(&a[3]).unwrap();
    println!("cond\tarm\tright\tright with a clone given < 5 SNVs\tparent SNVs placed right (median)\tchild SNVs placed right (median)\tboth (median)\tall in the bigger clone (median)\tparent SNVs seen on the lost HP (median, min; all trees)");
    for q in a[4].split(',') {
        let (c, arm) = q.split_once(':').unwrap();
        let ok = right(&score, c, arm);
        let (mut small, mut pp, mut pc, mut pb, mut base, mut seen) = (0, vec![], vec![], vec![], vec![], vec![]);
        for t in cols(&a[2], &["seed", "hp"]) {
            let w = format!("{}/{c}/s{}", a[1], t[0]);
            let clone: HashMap<String, String> = cols(&format!("{w}/in/truth.tsv"), &["mutation_id", "clone"]).into_iter().map(|r| (r[0].clone(), r[1].clone())).collect();
            if c != "L0" {
                let h = if t[1] == "A" { "1" } else { "2" };
                let lost: Vec<String> = cols(&format!("{w}/in/segments.tsv"), &["segment_id", &format!("a_hp{h}"), &format!("b_hp{h}")]).into_iter().filter(|r| r[1] != r[2]).map(|r| r[0].clone()).collect();
                seen.push(cols(&format!("{w}/in/data_hp.tsv"), &["mutation_id", "segment_id", "snv_hp", &format!("alt_hp{h}")]).iter().filter(|r| clone[&r[0]] == "2" && lost.contains(&r[1]) && r[2] == format!("HP{h}") && r[3].parse::<f64>().unwrap() >= 1.0).count() as f64);
            }
            if !ok[&t[0]] { continue; }
            // Right trees are chains, so the subclone directly under the trunk is the parent.
            let j = cols(&format!("{w}/{arm}/run.joint_tree.tsv"), &["cluster_id", "parent_id"]);
            let id = |up: &str| j.iter().find(|r| r[1] == up).unwrap()[0].clone();
            let (p, k) = (id(&id("root")), id(&id(&id("root"))));
            let (mut n, mut good, mut size) = ([0usize; 2], [0usize; 2], [0usize; 2]);
            for r in cols(&format!("{w}/{arm}/run.precluster_joint.tsv"), &["mutation_id", "cluster_id"]) {
                for (x, cl) in [&p, &k].into_iter().enumerate() { size[x] += (r[1] == *cl) as usize; }
                let x = match clone[&r[0]].as_str() { "2" => 0, "3" => 1, _ => continue };
                n[x] += 1;
                good[x] += (r[1] == *[&p, &k][x]) as usize;
            }
            small += (size[0].min(size[1]) < 5) as usize;
            pp.push(good[0] as f64 / n[0] as f64);
            pc.push(good[1] as f64 / n[1] as f64);
            pb.push((good[0] + good[1]) as f64 / (n[0] + n[1]) as f64);
            base.push(n[0].max(n[1]) as f64 / (n[0] + n[1]) as f64);
        }
        let min = seen.iter().copied().fold(f64::INFINITY, f64::min);
        println!("{c}\t{arm}\t{}\t{small}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}, {min}", pp.len(), median(&mut pp), median(&mut pc), median(&mut pb), median(&mut base), median(&mut seen));
    }
}

#[test]
fn medians() {
    assert_eq!(median(&mut [3.0, 1.0, 2.0]), 2.0);
    assert_eq!(median(&mut [4.0, 1.0, 2.0, 3.0]), 2.5);
}
