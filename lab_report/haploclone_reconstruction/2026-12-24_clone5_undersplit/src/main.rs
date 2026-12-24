//! Why does the joint clustering find too few clusters on 5-clone trees? Rules: README.md.
//! usage: clone5_undersplit run <first seed> <trees> <jobs>   simulate, cluster with the diagnostic binary
//!        clone5_undersplit sum <first seed> <trees>          classify, write trees.tsv and pairs.tsv
use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::Mutex;

const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/clone5_diag_20261224";
const CONVERT: &str = "/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py";
type Rec = HashMap<String, String>;

fn sh(cmd: &str) -> Result<(), String> {
    let o = Command::new("bash").args(["-c", &format!("ulimit -v 8000000; {cmd}")]).env("RAYON_NUM_THREADS", "1").output().map_err(|e| e.to_string())?;
    if o.status.success() { Ok(()) } else { Err(format!("{} {}", o.status, String::from_utf8_lossy(&o.stderr).chars().take(300).collect::<String>())) }
}
/// Same simulation as the validation set `clone5`: no read errors, no fake SNVs, no HP mis-tags.
fn one(seed: u64) -> Result<(), String> {
    let w = format!("{DATA}/s{seed}");
    if Path::new(&format!("{w}/ok")).exists() { return Ok(()); }
    fs::create_dir_all(&w).map_err(|e| e.to_string())?;
    if !Path::new(&format!("{w}/in/truth_tree.tsv")).exists() {
        sh(&format!("{DATA}/bin/diplosim_rs --n-clones 5 --n-snv 1000 --seed {seed} --read-seed {} --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --clone-alpha 1 --read-length 20000 --snvs-per-mb 5 \
            --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {w}/sim > {w}/sim.log 2>&1 && python3 -I {CONVERT} {w}/sim {w}/in --legacy-cn > {w}/conv.log 2>&1", 95000 + seed))?;
    }
    sh(&format!("HC_TRUTH={w}/in {DATA}/bin/haploclone_clone5 --pairs {w}/in/pairs.tsv --hp-data {w}/in/data_hp.tsv --segments {w}/in/segments.tsv run -i {w}/in/data_hp.tsv -o {w}/run \
        --precluster-joint --own-hp-counts -d binomial -b 1 -n 2 --num-chains 1 --seed 1 > {w}/diag.txt 2> {w}/run.log"))?;
    fs::write(format!("{w}/ok"), "ok\n").map_err(|e| e.to_string())
}
fn parallel(jobs: &[u64], n: usize, f: impl Fn(u64) + Sync) {
    let next = Mutex::new(0);
    std::thread::scope(|s| { for _ in 0..n { s.spawn(|| loop {
        let i = { let mut x = next.lock().unwrap(); *x += 1; *x - 1 };
        if i >= jobs.len() { break; }
        f(jobs[i]);
    }); } });
}
fn records(seed: u64, tag: &str) -> Vec<Rec> {
    let t = fs::read_to_string(format!("{DATA}/s{seed}/diag.txt")).unwrap_or_default();
    t.lines().filter(|l| l.split('\t').next() == Some(tag)).map(|l| {
        let f: Vec<&str> = l.split('\t').skip(1).collect();
        f.chunks(2).map(|c| (c[0].to_string(), c[1].to_string())).collect()
    }).collect()
}
fn num(r: &Rec, k: &str) -> f64 { r[k].parse().unwrap_or(f64::NAN) }

/// The four causes of the README; `wide` = the wider search without the truth already passes the test.
fn class(r: &Rec) -> (&'static str, bool) {
    let (k, k5) = (num(r, "k") as usize, num(r, "k5") as usize);
    if k > k5 { return ("too many", false); }
    if k == k5 { return ("right", false); }
    let (found, wide, tru, need1) = (num(r, "lr_found"), num(r, "lr_wide"), num(r, "lr_truth_next"), num(r, "need1"));
    let best = found.max(wide).max(tru);
    if found < need1 && best >= need1 { return ("search", wide >= need1); }
    if k5 >= k + 2 && num(r, "lr_truth_k5") >= num(r, "need1_two") { return ("one at a time", false); }
    if best >= num(r, "need10") { ("threshold", false) } else { ("no evidence", false) }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (first, n): (u64, u64) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let seeds: Vec<u64> = (first..first + n).collect();
    if a[0] == "run" {
        let bad = Mutex::new(vec![]);
        parallel(&seeds, a[3].parse().unwrap(), |s| if let Err(e) = one(s) { bad.lock().unwrap().push(format!("{s}: {e}")); });
        let bad = bad.into_inner().unwrap();
        println!("{} trees, {} failed {bad:?}", seeds.len(), bad.len());
        return;
    }
    let mut t = String::from("seed\tcause\twide_search_passes\tk\tk5\tlr_found\tlr_wide\tlr_truth_next\tlr_truth_k5\tneed1\tneed5\tneed10\tneed1_two\tfit_c\ttrue_c\ttrue_par\ttrue_n\n");
    let mut p = String::from("seed\tcause\tk\tk5\tkind\tccf_a\tccf_b\tn_a\tn_b\tpairs\treads\tonly_a\tonly_b\tmerged_truthlike\tmerged_program\n");
    let mut count: HashMap<String, usize> = HashMap::new();
    let mut missing = vec![];
    for &s in &seeds {
        let d = records(s, "DIAG");
        let Some(r) = d.first() else { missing.push(s); continue };
        let (c, w) = class(r);
        *count.entry(format!("{c}{}", if w { " (wide search finds it)" } else { "" })).or_default() += 1;
        let f = |r: &Rec, k: &[&str]| k.iter().map(|x| r[*x].clone()).collect::<Vec<_>>().join("\t");
        t += &format!("{s}\t{c}\t{w}\t{}\n", f(r, &["k", "k5", "lr_found", "lr_wide", "lr_truth_next", "lr_truth_k5", "need1", "need5", "need10", "need1_two", "fit_c", "true_c", "true_par", "true_n"]));
        for q in records(s, "PAIR") {
            p += &format!("{s}\t{c}\t{}\t{}\n", f(r, &["k", "k5"]), f(&q, &["kind", "ccf_a", "ccf_b", "n_a", "n_b", "pairs", "reads", "only_a", "only_b", "merged_truthlike", "merged_program"]));
        }
    }
    fs::write("trees.tsv", t).unwrap();
    fs::write("pairs.tsv", p).unwrap();
    let mut c: Vec<_> = count.into_iter().collect();
    c.sort();
    println!("{} trees, missing {missing:?}", seeds.len());
    c.iter().for_each(|(k, n)| println!("{n}\t{k}"));
}

#[cfg(test)]
mod tests {
    use super::*;
    fn r(v: &[(&str, &str)]) -> Rec { v.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect() }
    #[test]
    fn causes() {
        let base = [("k", "4"), ("k5", "5"), ("lr_found", "3"), ("lr_wide", "3"), ("lr_truth_next", "3"), ("lr_truth_k5", "3"), ("need1", "8"), ("need10", "4"), ("need1_two", "NaN")];
        let with = |x: &[(&str, &str)]| { let mut b = r(&base); b.extend(r(x)); class(&b) };
        assert_eq!(with(&[]).0, "no evidence");
        assert_eq!(with(&[("lr_wide", "5")]).0, "threshold");
        assert_eq!(with(&[("lr_wide", "9")]), ("search", true));
        assert_eq!(with(&[("lr_truth_next", "9")]), ("search", false));
        assert_eq!(with(&[("k", "3"), ("lr_truth_k5", "20"), ("need1_two", "12")]).0, "one at a time");
        assert_eq!(with(&[("k", "5")]).0, "right");
        assert_eq!(with(&[("k", "6")]).0, "too many");
    }
}
