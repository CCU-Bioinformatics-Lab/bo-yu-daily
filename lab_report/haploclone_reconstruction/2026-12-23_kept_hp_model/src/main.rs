//! Noise-free test of the 0+2 model for the kept haplotype (copy-neutral LOH) on close parent-child and sibling trees; from ../2026-12-23_sibling_loh_clean.
//! usage: kept_hp trees <set> <first seed> <n>            n close parent-child (rel P) and n close sibling trees (rel S) -> <set>.tsv
//!        kept_hp sim   <set> <cond,...>                  one subclone (column `who`): L<Mb> = 1+1 -> 0+1, C<Mb> = 1+1 -> 0+2, Mb 0 = no LOH;
//!                                                        both subclones merged into one (2 true clones): M<Mb> = 0+1, N<Mb> = 0+2
//!        kept_hp run   <set> <cond:arm+arm,...> [jobs]   arm o = HP + read pairs, l = LOH evidence (hp_l3), k = with the 0+2 model (hp_k), d = k, stops after step 2 -> 3 and prints the score of the truth
//!        kept_hp score <set> <cond:arm+arm,...> [--rows]
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::Mutex;

const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/kept_hp_20261223";
const BIN: &str = "/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222/bin";
const BIN_K: &str = "/bip8_disk/boyu114/autoexp_runs/data/kept_hp_20261223/bin";
const CONVERT: &str = "/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py";
const SNVS: usize = 1000;
const PER_MB: usize = 5;

type Row = HashMap<String, String>;
type Res<T> = Result<T, String>;

fn table(p: &str) -> Res<Vec<Row>> {
    let t = fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let mut l = t.lines();
    let h: Vec<&str> = l.next().ok_or(format!("{p}: empty"))?.split('\t').collect();
    Ok(l.map(|x| h.iter().map(|c| c.to_string()).zip(x.split('\t').map(String::from)).collect()).collect())
}
fn num(r: &Row, c: &str) -> f64 { r[c].parse().unwrap_or_else(|_| panic!("{c} = {}", r[c])) }

fn call(cmd: &mut Command) -> Res<()> {
    let o = cmd.output().map_err(|e| e.to_string())?;
    if o.status.success() { return Ok(()); }
    let e = String::from_utf8_lossy(&o.stderr).into_owned();
    Err(e.chars().rev().take(300).collect::<Vec<_>>().into_iter().rev().collect())
}

/// Runs `f` on all jobs with `n` threads; results in job order.
fn parallel<J: Sync, R: Send>(jobs: &[J], n: usize, f: impl Fn(&J) -> R + Sync) -> Vec<R> {
    let next = Mutex::new(0usize);
    let out: Mutex<Vec<Option<R>>> = Mutex::new((0..jobs.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..n.min(jobs.len()) {
            s.spawn(|| loop {
                let i = { let mut g = next.lock().unwrap(); let i = *g; *g += 1; i };
                if i >= jobs.len() { break; }
                let r = f(&jobs[i]);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

fn diplosim(args: &[String], out: &str) -> Res<()> {
    call(Command::new(format!("{BIN}/diplosim_af")).args(args).args(["--min-tumour-purity", "1", "--max-tumour-purity", "1", "--out", out]))
}
fn convert(src: &str, out: &str, seed: u64) -> Res<()> {
    call(Command::new("python3").args(["-I", CONVERT, src, out, "--cn-seed", &seed.to_string()]))
}
fn strs(a: &[&str]) -> Vec<String> { a.iter().map(|x| x.to_string()).collect() }

/// A random 3-clone tree, kept if its two subclones are parent and child or siblings with a CCF gap below 0.10; A = the parent or the larger CCF.
/// In a parent-child tree the child has the LOH, of siblings either one (by the seed).
fn draw(set: &str, seed: u64) -> Option<String> {
    let w = format!("{DATA}/{set}/trees/s{seed}");
    fs::create_dir_all(&w).ok()?;
    diplosim(&strs(&["--n-clones", "3", "--n-snv", &SNVS.to_string(), "--coverage", "5", "--seed", &seed.to_string()]), &format!("{w}/sim")).ok()?;
    convert(&format!("{w}/sim"), &format!("{w}/in"), 1).ok()?;
    let tree = table(&format!("{w}/in/truth_tree.tsv")).ok()?;
    let truth = table(&format!("{w}/in/truth.tsv")).ok()?;
    let sub: Vec<&Row> = tree.iter().filter(|r| r["parent"] != "root").collect();
    if sub.len() != 2 { return None; }
    let sib = sub[0]["parent"] == sub[1]["parent"];
    let (a, b) = if num(sub[0], "true_ccf") >= num(sub[1], "true_ccf") { (sub[0], sub[1]) } else { (sub[1], sub[0]) };
    let n = |c: &Row| truth.iter().filter(|r| r["clone"] == c["clone"]).count();
    let (p, c, na, nb) = (num(a, "true_ccf"), num(b, "true_ccf"), n(a), n(b));
    if p - c >= 0.10 || na.min(nb) < 10 || !(0.1..=0.9).contains(&c) || p >= 0.999 { return None; }
    Some(format!("{seed}\t{p}\t{c}\t{na}\t{nb}\t{}\t{}\t{}\t{}", SNVS - na - nb, if seed % 2 == 0 { "A" } else { "B" }, if sib && seed / 2 % 2 == 0 { "A" } else { "B" }, if sib { "S" } else { "P" }))
}

fn design(x: &Row, cond: &str) -> String {
    let mb: usize = cond[1..].parse().unwrap_or_else(|_| panic!("condition {cond}"));
    let (a, b, na, nb) = (num(x, "ccf_a"), num(x, "ccf_b"), num(x, "n_a"), num(x, "n_b"));
    let mut s = format!("clone T root 1.0 {}\n", x["n_t"]);
    let who = match &cond[..1] {
        "L" | "C" => { s += &format!("clone A T {a} {na}\nclone B {} {b} {nb}\n", if x["rel"] == "S" { "T" } else { "A" }); x["who"].as_str() }
        "M" | "N" => { s += &format!("clone A T {:.4} {}\n", (a * na + b * nb) / (na + nb), na + nb); "A" }
        _ => panic!("condition {cond}"),
    };
    let kind = if matches!(&cond[..1], "C" | "N") { "cnloh" } else { "loss" };
    if mb > 0 { s += &format!("event {who} {kind}_{} {}\n", x["hp"], mb * PER_MB); }
    s
}

fn dir(set: &str, cond: &str, seed: &str) -> String { format!("{DATA}/{set}/{cond}/s{seed}") }

fn sim(set: &str, cond: &str, x: &Row) -> Res<()> {
    let w = dir(set, cond, &x["seed"]);
    if Path::new(&format!("{w}/in/truth_tree.tsv")).exists() { return Ok(()); }
    fs::create_dir_all(&w).map_err(|e| e.to_string())?;
    fs::write(format!("{w}/design.tsv"), design(x, cond)).map_err(|e| e.to_string())?;
    let seed: u64 = x["seed"].parse().unwrap();
    let mut last = Err(String::new());
    for k in 0..8 { // a seed can draw the same position twice; diplosim then refuses it
        // No read errors, no fake SNVs, no HP mis-tags: only the random sampling of reads is left.
        let mut a = strs(&["--design", &format!("{w}/design.tsv"), "--constant-multiplicity", "false", "--cn-contiguous", "--coverage", "40", "--read-length", "20000", "--read-patterns",
            "--bad-read-frac", "0.000001", "--bad-read-alt-to-ref", "0", "--bad-read-ref-to-alt", "0"]);
        a.extend(strs(&["--snvs-per-mb", &PER_MB.to_string(), "--seed", &(seed * 10 + k).to_string()]));
        last = diplosim(&a, &format!("{w}/sim"));
        if last.is_ok() { break; }
    }
    last?;
    convert(&format!("{w}/sim"), &format!("{w}/in"), seed)
}

fn run(set: &str, cond: &str, arm: &str, x: &Row) -> Res<()> {
    let w = dir(set, cond, &x["seed"]);
    let (i, o) = (format!("{w}/in"), format!("{w}/{arm}"));
    if Path::new(&format!("{o}/ok")).exists() { return Ok(()); }
    fs::create_dir_all(&o).map_err(|e| e.to_string())?;
    let text = fs::read_to_string(format!("{i}/data_hp.tsv")).map_err(|e| e.to_string())?;
    let (seen, cn) = seen_rows(&text);
    fs::write(format!("{o}/a1.tsv"), seen).map_err(|e| e.to_string())?;
    let mut j = String::from("--precluster-joint --joint-errors clean --own-hp-counts");
    if cn { j += " --joint-cn --joint-cn-sub-m1 --joint-cn-mean"; }
    if cn && arm != "o" { j += " --joint-loss"; }
    let hp = match arm { "k" => format!("{BIN_K}/hp_k"), "d" => format!("{BIN_K}/hp_k_diag"), _ => format!("{BIN}/hp_l3") };
    let truth = format!("{},{},{},{},{},{}", x["ccf_a"], x["ccf_b"], num(x, "n_t") / 1000.0, num(x, "n_a") / 1000.0, num(x, "n_b") / 1000.0, (x["rel"] == "P") as u8);
    let sh = format!("ulimit -v 8000000; exec timeout 1500 {hp} --pairs {i}/pairs.tsv --hp-data {o}/a1.tsv --segments {i}/segments.tsv run -i {o}/a1.tsv -o {o}/run {j} -d binomial -b 5 -n 5 --num-chains 1 --seed 1 > {o}/arm.log 2>&1");
    let mut c = Command::new("bash");
    c.args(["-c", &sh]).env("RAYON_NUM_THREADS", "1");
    if arm == "d" { c.env("HC_TRUTH", truth); }
    call(&mut c)?;
    fs::write(format!("{o}/ok"), "").map_err(|e| e.to_string())
}

/// Rows with at least one alt read on the SNV's own haplotype, and whether the file has copy-number columns.
fn seen_rows(text: &str) -> (String, bool) {
    let h: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
    let c = |n: &str| h.iter().position(|x| *x == n).unwrap_or_else(|| panic!("no column {n}"));
    let (hp, a1, a2, a) = (c("snv_hp"), c("alt_hp1"), c("alt_hp2"), c("alt_counts"));
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        let v = match f[hp] { "HP1" => f[a1], "HP2" => f[a2], _ => f[a] };
        if i == 0 || v.parse::<f64>().unwrap() >= 1.0 { o += l; o.push('\n'); }
    }
    (o, h.contains(&"cnm_hp1"))
}

type Parents = BTreeMap<String, String>;

/// Rooted, unlabelled shape as a sorted bracket string.
fn shape(par: &Parents) -> String {
    fn f(c: Option<&str>, par: &Parents) -> String {
        let mut k: Vec<String> = par.iter().filter(|(_, p)| c.map_or(!par.contains_key(*p), |c| *p == c)).map(|(x, _)| f(Some(x), par)).collect();
        k.sort();
        format!("({})", k.concat())
    }
    f(None, par)
}
/// The true tree without clones that have fewer than `m` seen SNVs.
fn truth(tree: &Parents, seen: &HashMap<String, usize>, m: usize) -> Parents {
    let mut t = tree.clone();
    let drop: Vec<String> = tree.keys().filter(|c| seen.get(*c).copied().unwrap_or(0) < m).cloned().collect();
    for c in drop {
        let up = t.remove(&c).unwrap();
        for p in t.values_mut() { if *p == c { *p = up.clone(); } }
    }
    t
}
/// Every true CCF is met within 0.05 by its own fitted cluster.
fn ccfs_met(fit: &[f64], truth: &[f64]) -> bool {
    let Some((t, rest)) = truth.split_first() else { return true };
    (0..fit.len()).any(|i| (fit[i] - t).abs() <= 0.05 && { let mut f = fit.to_vec(); f.remove(i); ccfs_met(&f, rest) })
}

#[derive(Clone, Debug)]
struct Score { right: bool, tree: bool, over: bool, under: bool, fit: Vec<f64>, n: Vec<usize>, want: Vec<f64> }

fn score(i: &str, o: &str) -> Res<Score> {
    let clone: HashMap<String, String> = table(&format!("{i}/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for r in table(&format!("{o}/a1.tsv"))? { *seen.entry(clone[&r["mutation_id"]].clone()).or_default() += 1; }
    let t = table(&format!("{i}/truth_tree.tsv"))?;
    let tree: Parents = t.iter().map(|r| (r["clone"].clone(), r["parent"].clone())).collect();
    let (t5, t1) = (truth(&tree, &seen, 5), truth(&tree, &seen, 1));
    let j = table(&format!("{o}/run.joint_tree.tsv"))?;
    let got: Parents = j.iter().map(|r| (r["cluster_id"].clone(), r["parent_id"].clone())).collect();
    let sub: Vec<&Row> = j.iter().filter(|r| r["parent_id"] != "root").collect();
    let fit: Vec<f64> = sub.iter().map(|r| num(r, "ccf")).collect();
    let want: Vec<f64> = t.iter().filter(|r| r["parent"] != "root").map(|r| num(r, "true_ccf")).collect();
    let ok = shape(&got) == shape(&t5) || shape(&got) == shape(&t1);
    Ok(Score { right: ok && ccfs_met(&fit, &want), tree: ok, over: got.len() > t5.len(), under: got.len() < t5.len(), n: sub.iter().map(|r| num(r, "n_snvs") as usize).collect(), fit, want })
}

/// Two-sided exact sign-flip test on the per-tree differences (each -1, 0 or 1).
fn sign_flip(up: u32, down: u32) -> f64 {
    let (n, t) = (up + down, up.abs_diff(down));
    let mut c = 1f64; // n choose k
    let mut s = 0.0;
    for k in 0..=n {
        if k > 0 { c = c * (n - k + 1) as f64 / k as f64; }
        if k.abs_diff(n - k) >= t { s += c; }
    }
    (s / 2f64.powi(n as i32)).min(1.0)
}

fn conds(a: &str) -> Vec<(String, Vec<String>)> {
    a.split(',').map(|x| { let (c, r) = x.split_once(':').expect("cond:arm+arm"); (c.to_string(), r.split('+').map(String::from).collect()) }).collect()
}
fn count(v: &[Res<Score>], f: impl Fn(&Score) -> bool) -> usize { v.iter().flatten().filter(|s| f(s)).count() }

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let set = &a[1];
    let trees = || table(&format!("{}/{set}.tsv", env!("CARGO_MANIFEST_DIR"))).unwrap();
    match a[0].as_str() {
        "trees" => {
            let (mut s, n): (u64, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap());
            let (mut p, mut q) = (Vec::new(), Vec::new());
            while p.len() < n || q.len() < n {
                let z: Vec<u64> = (s..s + 120).collect();
                for r in parallel(&z, 30, |&x| draw(set, x)).into_iter().flatten() { if r.ends_with('P') { p.push(r) } else { q.push(r) } }
                s += 120;
            }
            p.truncate(n); q.truncate(n); p.append(&mut q);
            fs::write(format!("{}/{set}.tsv", env!("CARGO_MANIFEST_DIR")), format!("seed\tccf_a\tccf_b\tn_a\tn_b\tn_t\thp\twho\trel\n{}\n", p.join("\n"))).unwrap();
            println!("{set}: {n} + {n} trees, seeds searched up to {}", s - 1);
        }
        "sim" => {
            let t = trees();
            let j: Vec<(&str, &Row)> = a[2].split(',').flat_map(|c| t.iter().map(move |x| (c, x))).collect();
            let bad: Vec<String> = parallel(&j, 30, |(c, x)| sim(set, c, x).map_err(|e| format!("{c} {}: {e}", x["seed"]))).into_iter().filter_map(|r| r.err()).collect();
            println!("{} data sets, {} failed {:?}", j.len(), bad.len(), &bad[..bad.len().min(3)]);
        }
        "run" => {
            let t = trees();
            let q = conds(&a[2]);
            // Trees outermost, so that every condition and arm of a tree runs at about the same time.
            let j: Vec<(&str, &str, &Row)> = t.iter().flat_map(|x| q.iter().flat_map(move |(c, r)| r.iter().map(move |r| (c.as_str(), r.as_str(), x)))).collect();
            let bad: Vec<String> = parallel(&j, a.get(3).map_or(28, |x| x.parse().unwrap()), |(c, r, x)| run(set, c, r, x).map_err(|e| format!("{c} {r} {}: {e}", x["seed"]))).into_iter().filter_map(|r| r.err()).collect();
            println!("{} runs, {} failed {:?}", j.len(), bad.len(), bad);
        }
        "score" => {
            let t = trees();
            let mut all: Vec<(String, Vec<Res<Score>>)> = Vec::new();
            println!("cond\tarm\tright\ttree\tover\tunder\tmissing");
            for (c, r) in conds(&a[2]) {
                for r in r {
                    let v: Vec<Res<Score>> = t.iter().map(|x| { let w = dir(set, &c, &x["seed"]); score(&format!("{w}/in"), &format!("{w}/{r}")) }).collect();
                    let n = v.len();
                    println!("{c}\t{r}\t{}/{n}\t{}/{n}\t{}/{n}\t{}/{n}\t{}", count(&v, |s| s.right), count(&v, |s| s.tree), count(&v, |s| s.over), count(&v, |s| s.under), v.iter().filter(|x| x.is_err()).count());
                    if a.iter().any(|x| x == "--rows") {
                        for (x, s) in t.iter().zip(&v) {
                            match s { Ok(s) => println!("    {}\ttrue {:?} fit {:?} n {:?}{}", x["seed"], s.want, s.fit, s.n, if s.right { " RIGHT" } else { "" }), Err(e) => println!("    {}\t{e}", x["seed"]) }
                        }
                    }
                    all.push((format!("{c} {r}"), v));
                }
            }
            println!();
            for i in 0..all.len() {
                for k in i + 1..all.len() {
                    let ((x, u), (y, v)) = (&all[i], &all[k]);
                    let two = |c: &str| c.starts_with('M') || c.starts_with('N');
                    if two(x) != two(y) { continue; }
                    let key = |s: &Res<Score>| s.as_ref().map_or(two(x), |s| if two(x) { s.over } else { s.right }); // a missing run counts as wrong
                    let up = u.iter().zip(v).filter(|(p, q)| !key(p) && key(q)).count() as u32;
                    let down = u.iter().zip(v).filter(|(p, q)| key(p) && !key(q)).count() as u32;
                    println!("{}\t{x} -> {y}\t{} -> {}\ttrees up {up}, down {down}\tp {:.3}", if two(x) { "over" } else { "right" }, u.iter().filter(|s| key(s)).count(), v.iter().filter(|s| key(s)).count(), sign_flip(up, down));
                }
            }
        }
        x => panic!("unknown command {x}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn par(x: &[(&str, &str)]) -> Parents { x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect() }

    #[test]
    fn shapes() {
        let chain = par(&[("1", "root"), ("2", "1"), ("3", "2")]);
        assert_eq!(shape(&chain), shape(&par(&[("0", "root"), ("1", "2"), ("2", "0")])));
        assert_ne!(shape(&chain), shape(&par(&[("0", "root"), ("1", "0"), ("2", "0")])));
        let seen = [("1".to_string(), 9), ("3".to_string(), 9)].into();
        assert_eq!(truth(&chain, &seen, 5), par(&[("1", "root"), ("3", "1")]));
    }
    #[test]
    fn ccf_needs_one_cluster_each() {
        assert!(ccfs_met(&[0.41, 0.36], &[0.40, 0.34]));
        assert!(!ccfs_met(&[0.40, 0.90], &[0.40, 0.36]));
    }
    #[test]
    fn exact_test() {
        assert!((sign_flip(6, 0) - 0.03125).abs() < 1e-12);
        assert!((sign_flip(16, 1) - 36.0 / 131072.0).abs() < 1e-12);
        assert_eq!(sign_flip(0, 0), 1.0);
        assert_eq!(sign_flip(3, 3), 1.0);
    }
    #[test]
    fn designs() {
        let x: Row = [("ccf_a", "0.5"), ("ccf_b", "0.45"), ("n_a", "100"), ("n_b", "300"), ("n_t", "600"), ("hp", "A"), ("who", "B"), ("rel", "S")].iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
        assert_eq!(design(&x, "L95"), "clone T root 1.0 600\nclone A T 0.5 100\nclone B T 0.45 300\nevent B loss_A 475\n");
        assert_eq!(design(&x, "M30"), "clone T root 1.0 600\nclone A T 0.4625 400\nevent A loss_A 150\n");
        assert_eq!(design(&x, "C30"), "clone T root 1.0 600\nclone A T 0.5 100\nclone B T 0.45 300\nevent B cnloh_A 150\n");
        assert!(design(&x, "N30").ends_with("clone A T 0.4625 400\nevent A cnloh_A 150\n"));
        assert!(!design(&x, "L0").contains("event"));
    }
    #[test]
    fn keeps_seen_snvs() {
        let t = "mutation_id\tsnv_hp\talt_counts\talt_hp1\talt_hp2\nm1\tHP1\t3\t0\t3\nm2\tHP2\t1\t0\t1\nm3\tNA\t2\t0\t0\n";
        assert_eq!(seen_rows(t), ("mutation_id\tsnv_hp\talt_counts\talt_hp1\talt_hp2\nm2\tHP2\t1\t0\t1\nm3\tNA\t2\t0\t0\n".to_string(), false));
    }
}
