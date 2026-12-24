//! How much data separates five clones? Same 100 trees, more depth / longer reads / more SNVs. Rules: README.md, second step.
//! usage: levels run <level,...> <first seed> <trees> <jobs>
//!        levels gaps <level,...> <first seed> <trees>         merged clone pairs by CCF gap
//!        levels sum <level,...> <first seed> <trees>          -> levels.tsv and a summary
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::Mutex;
include!("../score.rs");

const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/clone5_diag_20261224";
const HAP: &str = "/bip8_disk/boyu114/autoexp_runs/data/validation_20261223/bin/haploclone_joint_purity";
const CONVERT: &str = "/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py";
/// Sampling traces go here (temporary); trees and clusters are kept in DATA.
const TMP: &str = "/tmp/claude-1024/s/014075007456/scratchpad/c5/runs";

/// depth, read length, SNVs
fn level(l: &str) -> (u32, u32, u32) {
    match l {
        "base" => (40, 20000, 1000), "d80" => (80, 20000, 1000), "d160" => (160, 20000, 1000), "r50" => (40, 50000, 1000), "r100" => (40, 100000, 1000),
        "s2000" => (40, 20000, 2000), "d80r50" => (80, 50000, 1000), "all" => (80, 50000, 2000), x => panic!("level {x}"),
    }
}
fn sh(cmd: &str) -> Res<()> {
    let o = Command::new("bash").args(["-c", &format!("ulimit -v 12000000; {cmd}")]).env("RAYON_NUM_THREADS", "1").output().map_err(|e| e.to_string())?;
    if o.status.success() { Ok(()) } else { Err(format!("{} {}", o.status, String::from_utf8_lossy(&o.stderr).chars().take(300).collect::<String>())) }
}
/// Design file with the drawn tree's topology and CCFs and `times` as many SNVs per clone.
fn design(edges: &[Row], props: &[Row], times: u32) -> String {
    let normal = props.iter().find(|r| r["Is_Normal"] == "Yes").expect("normal")["Clone"].clone();
    let own: HashMap<&str, f64> = props.iter().map(|r| (r["Clone"].as_str(), r["Proportion"].parse().unwrap())).collect();
    let kids = |c: &str| edges.iter().filter(|r| r["Parent"] == c).map(|r| r["Child"].clone()).collect::<Vec<_>>();
    fn ccf(c: &str, own: &HashMap<&str, f64>, kids: &dyn Fn(&str) -> Vec<String>) -> f64 { own[c] + kids(c).iter().map(|k| ccf(k, own, kids)).sum::<f64>() }
    let (mut out, mut open) = (String::new(), kids(&normal));
    while let Some(c) = open.pop() {
        let e = edges.iter().find(|r| r["Child"] == c).unwrap();
        let (p, x) = if e["Parent"] == normal { ("root".to_string(), 1.0) } else { (e["Parent"].clone(), ccf(&c, &own, &kids)) };
        // floor keeps the children's sum below the parent
        let x = if x == 1.0 { "1".to_string() } else { format!("{:.6}", (x * 1e6).floor() / 1e6) };
        out += &format!("clone {c} {p} {x} {}\n", e["SNVs"].parse::<u32>().unwrap() * times);
        open.extend(kids(&c));
    }
    out
}
fn one(l: &str, seed: u64) -> Res<()> {
    let (w, tmp, (cov, len, snv)) = (format!("{DATA}/levels/{l}/s{seed}"), format!("{TMP}/{l}/s{seed}"), level(l));
    if Path::new(&format!("{w}/ok")).exists() { return Ok(()); }
    fs::create_dir_all(&w).and_then(|_| fs::create_dir_all(&tmp)).map_err(|e| e.to_string())?;
    let tree = if snv == 1000 { "--n-clones 5 --n-snv 1000 --clone-alpha 1".to_string() } else {
        let s = format!("{DATA}/s{seed}/sim/diplosim_");
        fs::write(format!("{w}/design.txt"), design(&table(&format!("{s}treeedges.tsv"))?, &table(&format!("{s}cloneprops.tsv"))?, snv / 1000)).map_err(|e| e.to_string())?;
        format!("--design {w}/design.txt")
    };
    let sim = |seed: u64| sh(&format!("{DATA}/bin/diplosim_rs {tree} --seed {seed} --read-seed {} --coverage {cov} --min-tumour-purity 1 --max-tumour-purity 1 --read-length {len} --snvs-per-mb 5 \
        --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {tmp}/sim > {w}/sim.log 2>&1 && python3 -I {CONVERT} {tmp}/sim {w}/in --legacy-cn > {w}/conv.log 2>&1", 95000 + seed));
    // A design fixes the tree, so SNV positions may be drawn again when the simulator refuses a seed (two SNVs at one position).
    sim(seed).or_else(|e| if snv == 1000 { Err(e) } else { sim(seed + 1_000_000) })?;
    let t = std::time::Instant::now();
    sh(&format!("{HAP} --pairs {w}/in/pairs.tsv --hp-data {w}/in/data_hp.tsv --segments {w}/in/segments.tsv run -i {w}/in/data_hp.tsv -o {tmp}/run --precluster-joint --own-hp-counts \
        -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > {w}/run.log 2>&1 && {HAP} map -i {tmp}/run -o {w}/tree.tsv -t {w}/tree.nwk > {w}/map.log 2>&1 && cp {tmp}/run.precluster_joint.tsv {w}/clusters.tsv"))?;
    fs::write(format!("{w}/ok"), format!("{:.0}\n", t.elapsed().as_secs_f64())).map_err(|e| e.to_string())
}
/// `--design` numbers the clones 1..n in file order; put the drawn names back.
fn original_names(tree: &mut [Row], design: &str) {
    let name: Vec<&str> = design.lines().map(|l| l.split(' ').nth(1).unwrap()).collect();
    for r in tree { for k in ["clone", "parent"] { if let Ok(i) = r[k].parse::<usize>() { r.insert(k.into(), name[i - 1].to_string()); } } }
}
/// clusters found, clones in the tree, whole tree right (all five clones), the drawn tree is unchanged
fn score(l: &str, seed: u64) -> Res<(usize, usize, bool)> {
    let w = format!("{DATA}/levels/{l}/s{seed}");
    let mut full = table(&format!("{w}/in/truth_tree.tsv"))?;
    let drawn = table(&format!("{DATA}/s{seed}/in/truth_tree.tsv"))?;
    if let Ok(d) = fs::read_to_string(format!("{w}/design.txt")) { original_names(&mut full, &d); }
    let key = |t: &[Row], ccf: bool| { let mut v: Vec<String> = t.iter().map(|r| format!("{}<{} {}", r["clone"], r["parent"], if ccf { &r["true_ccf"] } else { "" })).collect(); v.sort(); v };
    let near = full.iter().all(|r| drawn.iter().any(|q| q["clone"] == r["clone"] && (q["true_ccf"].parse::<f64>().unwrap() - r["true_ccf"].parse::<f64>().unwrap()).abs() < 2e-4));
    if key(&full, false) != key(&drawn, false) || !near { return Err("not the same tree".into()); }
    let distinct = |p: &str, c: &str| -> Res<HashSet<String>> { Ok(table(p)?.into_iter().map(|r| r[c].clone()).collect()) };
    let used = distinct(&format!("{w}/tree.tsv"), "clone_id")?;
    let all = newick(&fs::read_to_string(format!("{w}/tree.nwk")).map_err(|e| e.to_string())?);
    let got: Parents = all.iter().filter(|(c, _)| used.contains(*c)).map(|(c, p)| {
        let mut p = p;
        while let (Some(q), false) = (all.get(p), used.contains(p)) { p = q; }
        (c.clone(), p.clone())
    }).collect();
    Ok((distinct(&format!("{w}/clusters.tsv"), "cluster_id")?.len(), got.len(), shape(&got) == shape(&parents(&format!("{w}/in/truth_tree.tsv"))?)))
}

/// Adjacent true clones (parent-child or siblings, both with >= 5 SNVs): CCF gap, and whether most of their SNVs are in the same cluster.
fn gaps(l: &str, seed: u64) -> Res<Vec<(f64, bool)>> {
    let w = format!("{DATA}/levels/{l}/s{seed}");
    let cl: HashMap<String, String> = table(&format!("{w}/clusters.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["cluster_id"].clone())).collect();
    let mut n: HashMap<String, BTreeMap<String, usize>> = HashMap::new();
    for r in table(&format!("{w}/in/truth.tsv"))? { if let Some(c) = cl.get(&r["mutation_id"]) { *n.entry(r["clone"].clone()).or_default().entry(c.clone()).or_default() += 1; } }
    let major = |c: &str| n.get(c).filter(|m| m.values().sum::<usize>() >= 5).and_then(|m| m.iter().max_by_key(|x| x.1).map(|x| x.0.clone()));
    let t = table(&format!("{w}/in/truth_tree.tsv"))?;
    let ccf = |r: &Row| r["true_ccf"].parse::<f64>().unwrap();
    let mut out = vec![];
    for (i, a) in t.iter().enumerate() { for (j, b) in t.iter().enumerate() {
        let near = b["parent"] == a["clone"] || (i < j && a["parent"] != "root" && a["parent"] == b["parent"]);
        if let (true, Some(x), Some(y)) = (near, major(&a["clone"]), major(&b["clone"])) { out.push(((ccf(a) - ccf(b)).abs(), x == y)); }
    } }
    Ok(out)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let levels: Vec<&str> = a[1].split(',').collect();
    let (first, n): (u64, u64) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    if a[0] == "run" {
        let jobs: Vec<(&str, u64)> = (first..first + n).flat_map(|s| levels.iter().map(move |l| (*l, s))).collect();
        let (next, bad) = (Mutex::new(0), Mutex::new(vec![]));
        std::thread::scope(|s| { for _ in 0..a[4].parse::<usize>().unwrap() { s.spawn(|| loop {
            let i = { let mut x = next.lock().unwrap(); *x += 1; *x - 1 };
            let Some(&(l, seed)) = jobs.get(i) else { break };
            if let Err(e) = one(l, seed) { bad.lock().unwrap().push(format!("{l} {seed}: {e}")); }
        }); } });
        let bad = bad.into_inner().unwrap();
        println!("{} runs, {} failed {bad:?}", jobs.len(), bad.len());
        return;
    }
    if a[0] == "gaps" {
        println!("level\tmerged pairs by CCF gap: <0.05\t0.05-0.10\t0.10-0.20\t>=0.20");
        for l in &levels {
            let v: Vec<(f64, bool)> = (first..first + n).flat_map(|s| gaps(l, s).expect("finished run")).collect();
            let bin = |lo: f64, hi: f64| { let q: Vec<_> = v.iter().filter(|x| x.0 >= lo && x.0 < hi).collect(); let m = q.iter().filter(|x| x.1).count(); format!("{m}/{} ({:.0}%)", q.len(), 100.0 * m as f64 / q.len() as f64) };
            println!("{l}\t{}\t{}\t{}\t{}", bin(0.0, 0.05), bin(0.05, 0.10), bin(0.10, 0.20), bin(0.20, 2.0));
        }
        return;
    }
    let mut t = String::from("level\tseed\tclusters\tclones\ttree_right\n");
    let r: Vec<Vec<Res<(usize, usize, bool)>>> = levels.iter().map(|l| (first..first + n).map(|s| score(l, s)).collect()).collect();
    for (l, v) in levels.iter().zip(&r) { for (s, x) in (first..).zip(v) { match x { Ok(x) => t += &format!("{l}\t{s}\t{}\t{}\t{}\n", x.0, x.1, x.2 as u8), Err(e) => println!("{l} {s} {e}") } } }
    fs::write("levels.tsv", t).unwrap();
    println!("level\tfive clusters\tfewer\tmore\ttree right\tclusters found");
    type Key = fn(&(usize, usize, bool)) -> bool;
    let ok = |x: &Res<(usize, usize, bool)>, f: Key| x.as_ref().is_ok_and(f);
    for (l, v) in levels.iter().zip(&r) {
        let c = |f: Key| v.iter().filter(|x| ok(x, f)).count();
        let mut h: BTreeMap<usize, usize> = BTreeMap::new();
        v.iter().flatten().for_each(|x| *h.entry(x.0).or_default() += 1);
        println!("{l}\t{}\t{}\t{}\t{}\t{}", c(|x| x.0 == 5), c(|x| x.0 < 5), c(|x| x.0 > 5), c(|x| x.2), h.iter().map(|(k, n)| format!("{k}:{n}")).collect::<Vec<_>>().join(" "));
    }
    for (name, f) in [("five clusters", (|x| x.0 == 5) as Key), ("tree right", |x| x.2)] {
        println!("\n{name}, compared with {}", levels[0]);
        let q: Vec<(usize, usize)> = r[1..].iter().map(|v| { let z = |up: bool| r[0].iter().zip(v).filter(|(a, b)| ok(a, f) != up && ok(b, f) == up).count(); (z(true), z(false)) }).collect();
        let h = holm(&q.iter().map(|x| sign(x.0, x.1)).collect::<Vec<_>>());
        for ((l, x), h) in levels[1..].iter().zip(&q).zip(h) { println!("{l}\tbetter {}\tworse {}\tp {:.1e}\tHolm {h:.1e}", x.0, x.1, sign(x.0, x.1)); }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn row(x: &[(&str, &str)]) -> Row { x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect() }
    #[test]
    fn names_of_a_design_go_back() {
        let mut t = vec![row(&[("clone", "1"), ("parent", "root")]), row(&[("clone", "2"), ("parent", "1")])];
        original_names(&mut t, "clone 6 root 1 10\nclone 1 6 0.5 5\n");
        assert_eq!((t[0]["clone"].as_str(), t[0]["parent"].as_str(), t[1]["clone"].as_str(), t[1]["parent"].as_str()), ("6", "root", "1", "6"));
    }
    #[test]
    fn design_keeps_tree_and_doubles_snvs() {
        let e: Vec<Row> = [("4", "1", "10"), ("1", "2", "5"), ("1", "3", "7")].iter().map(|(p, c, n)| row(&[("Parent", p), ("Child", c), ("SNVs", n)])).collect();
        let p: Vec<Row> = [("1", "0.5", "No"), ("2", "0.3", "No"), ("3", "0.2", "No"), ("4", "0.0", "Yes")].iter().map(|(c, x, n)| row(&[("Clone", c), ("Proportion", x), ("Is_Normal", n)])).collect();
        let mut v: Vec<String> = design(&e, &p, 2).lines().map(String::from).collect();
        v.sort();
        assert_eq!(v, ["clone 1 root 1 20", "clone 2 1 0.300000 10", "clone 3 1 0.200000 14"]);
    }
}
