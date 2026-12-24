//! Five frozen validation sets (one simulation parameter changed at a time), noise-free, and the frozen methods of the 2026-12-23 meeting on them.
//! usage: validation sim   <set,...>                 draws the data of a set and picks its trees -> <set>.tsv (never overwrites)
//!        validation run   <set,...> <hap|phy> [jobs]  hap = all haploclone arms, phy = PyClone-VI + PhyClone
//!        validation score <set,...> [--rows]
//! Arms (clustering + tree step):
//!   h   = HP clustering + HP tree step (no read pairs anywhere)
//!   old = HP clustering + read-pair tree step    (meeting: last week, 27-30/50)
//!   new = HP + read-pair joint clustering + the same tree step as old  (meeting: this week, 36-39/50)
//!   now = the joint clustering + own-HP counts and read-pair weight 1 in the tree step (current haploclone command)
//!   phy = PyClone-VI + PhyClone, total read counts, settings from their documentation
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::process::Command;
use std::sync::Mutex;

const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/validation_20261223";
const CONVERT: &str = "/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py";
const ENVS: &str = "/bip8_disk/boyu114/miniforge3/envs";
const ARMS: [&str; 5] = ["h", "old", "new", "now", "phy"];

/// clones, SNVs, purity, clone-alpha, first seed, straight-line trees, branching trees (0, 0: the first `any` trees as drawn).
struct Set { clones: usize, snvs: usize, purity: f64, alpha: f64, first: u64, line: usize, branch: usize, any: usize }
const BASE: Set = Set { clones: 3, snvs: 1000, purity: 1.0, alpha: 1.0, first: 41001, line: 25, branch: 25, any: 0 };
fn spec(name: &str) -> Set {
    match name {
        "base" => BASE,
        "clone5" => Set { clones: 5, first: 42001, line: 0, branch: 0, any: 50, ..BASE },
        "uneven" => Set { alpha: 0.5, first: 43001, ..BASE },
        "purity06" => Set { purity: 0.6, first: 44001, ..BASE },
        "snv500" => Set { snvs: 500, first: 45001, ..BASE },
        // Not validation: trees seen before (2026-12-20_joint_fresh50), to check that this program reproduces the stored results.
        "repro" => Set { first: 31001, line: 4, branch: 4, ..BASE },
        // Not validation: timing only.
        "pilot5" => Set { clones: 5, first: 49001, line: 0, branch: 0, any: 6, ..BASE },
        x => panic!("unknown set {x}"),
    }
}

type Row = HashMap<String, String>;
type Res<T> = Result<T, String>;
type Parents = BTreeMap<String, String>;

fn table(p: &str) -> Res<Vec<Row>> {
    let t = fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let mut l = t.lines();
    let h: Vec<&str> = l.next().ok_or(format!("{p}: empty"))?.split('\t').collect();
    Ok(l.map(|x| h.iter().map(|c| c.to_string()).zip(x.split('\t').map(String::from)).collect()).collect())
}
fn call(cmd: &mut Command) -> Res<()> {
    let o = cmd.output().map_err(|e| e.to_string())?;
    if o.status.success() { return Ok(()); }
    let e = String::from_utf8_lossy(&o.stderr).into_owned();
    Err(format!("{} {}", o.status, e.chars().rev().take(300).collect::<Vec<_>>().into_iter().rev().collect::<String>()))
}
/// Shell command with one thread per process and a memory cap in KB (0 = none).
fn sh(cmd: &str, cap: usize) -> Res<()> {
    let u = if cap > 0 { format!("ulimit -v {cap}; ") } else { String::new() };
    let mut c = Command::new("bash");
    for v in ["RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"] { c.env(v, "1"); }
    call(c.args(["-c", &format!("{u}{cmd}")])).map_err(|e| format!("{e}: {}", cmd.chars().take(160).collect::<String>()))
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

fn dir(set: &str, seed: &str) -> String { format!("{DATA}/{set}/s{seed}") }
fn list(set: &str) -> String { format!("{}/{set}.tsv", env!("CARGO_MANIFEST_DIR")) }

/// One data set: no read errors, no fake SNVs, no HP mis-tags. HP counts and read pairs come from the same simulated reads.
fn simulate(set: &str, seed: u64) -> Res<()> {
    let (p, w) = (spec(set), dir(set, &seed.to_string()));
    if Path::new(&format!("{w}/in/truth_tree.tsv")).exists() { return Ok(()); }
    fs::create_dir_all(&w).map_err(|e| e.to_string())?;
    sh(&format!("{DATA}/bin/diplosim_rs --n-clones {} --n-snv {} --seed {seed} --read-seed {} --coverage 40 --min-tumour-purity {pu} --max-tumour-purity {pu} --clone-alpha {} --read-length 20000 --snvs-per-mb 5 \
        --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {w}/sim", p.clones, p.snvs, 95000 + seed, p.alpha, pu = p.purity), 0)?;
    call(Command::new("python3").args(["-I", CONVERT, &format!("{w}/sim"), &format!("{w}/in"), "--legacy-cn"]))
}

fn parents(p: &str) -> Res<Parents> { Ok(table(p)?.iter().map(|r| (r["clone"].clone(), r["parent"].clone())).collect()) }
fn branches(t: &Parents) -> bool { t.values().any(|p| p != "root" && t.values().filter(|q| *q == p).count() > 1) }

/// One line of <set>.tsv: seed, shape class, subclone CCFs, smallest CCF gap between any two clones.
fn describe(set: &str, seed: u64) -> Res<(bool, String)> {
    let f = format!("{}/in/truth_tree.tsv", dir(set, &seed.to_string()));
    let t = parents(&f)?;
    let mut c: Vec<f64> = table(&f)?.iter().map(|r| r["true_ccf"].parse().unwrap()).collect();
    c.sort_by(|a, b| b.total_cmp(a));
    let gap = c.windows(2).map(|x| x[0] - x[1]).fold(1.0, f64::min);
    let b = branches(&t);
    Ok((b, format!("{seed}\t{}\t{}\t{gap:.4}", if b { "branch" } else { "line" }, c[1..].iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(","))))
}

fn pick(set: &str) -> String {
    let p = spec(set);
    let (mut line, mut branch, mut any, mut s, mut bad) = (vec![], vec![], vec![], p.first, 0);
    while line.len() < p.line || branch.len() < p.branch || any.len() < p.any {
        let z: Vec<u64> = (s..s + 25).collect();
        for r in parallel(&z, 25, |&x| simulate(set, x).and_then(|_| describe(set, x))) {
            match r { Ok((b, l)) => { any.push(l.clone()); if b { branch.push(l) } else { line.push(l) } } Err(e) => { bad += 1; eprintln!("{set}: {e}") } }
        }
        s += 25;
    }
    line.truncate(p.line); branch.truncate(p.branch); any.truncate(p.any);
    let rows: Vec<String> = [line, branch, any].concat();
    fs::write(list(set), format!("seed\tshape\tsubclone_ccf\tmin_gap\n{}\n", rows.join("\n"))).unwrap();
    format!("{set}: {} trees, seeds {} to {}, {bad} refused by the simulator", rows.len(), p.first, s - 1)
}

/// Rows with at least one alt read on the SNV's own haplotype.
fn seen_rows(text: &str) -> String {
    let h: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
    let c = |n: &str| h.iter().position(|x| *x == n).unwrap_or_else(|| panic!("no column {n}"));
    let (hp, a1, a2) = (c("snv_hp"), c("alt_hp1"), c("alt_hp2"));
    text.lines().enumerate().filter(|(i, l)| {
        let f: Vec<&str> = l.split('\t').collect();
        let v = match f[hp] { "HP1" => f[a1], "HP2" => f[a2], _ => "0" };
        *i == 0 || v.parse::<f64>().unwrap() >= 1.0
    }).map(|(_, l)| format!("{l}\n")).collect()
}
/// Lines of a table whose first `k` columns are all in `ids`.
fn only(text: &str, ids: &HashSet<&str>, k: usize) -> String {
    text.lines().enumerate().filter(|(i, l)| *i == 0 || l.split('\t').take(k).all(|x| ids.contains(x))).map(|(_, l)| format!("{l}\n")).collect()
}

/// `a1.tsv` (seen SNVs with HP counts), `total.tsv` (the same SNVs, total counts) and `pairs.tsv` (pairs of seen SNVs).
fn prepare(w: &str) -> Res<()> {
    let read = |f: &str| fs::read_to_string(format!("{w}/in/{f}")).map_err(|e| format!("{w} {f}: {e}"));
    let a1 = seen_rows(&read("data_hp.tsv")?);
    let ids: HashSet<&str> = a1.lines().skip(1).map(|l| l.split('\t').next().unwrap()).collect();
    let put = |f: &str, t: &str| fs::write(format!("{w}/{f}"), t).map_err(|e| e.to_string());
    put("total.tsv", &only(&read("data.tsv")?, &ids, 1))?;
    put("pairs.tsv", &only(&read("pairs.tsv")?, &ids, 2))?;
    put("a1.tsv", &a1)
}

fn run(set: &str, seed: &str, what: &str) -> Res<()> {
    let w = dir(set, seed);
    let b = format!("{DATA}/bin");
    let step = |name: &str, f: &dyn Fn(&str) -> Res<()>| -> Res<()> {
        let o = format!("{w}/{name}");
        if Path::new(&format!("{o}/ok")).exists() { return Ok(()); }
        fs::create_dir_all(&o).map_err(|e| e.to_string())?;
        let t = std::time::Instant::now();
        f(&o).map_err(|e| format!("{set} {seed} {name}: {e}"))?;
        fs::write(format!("{o}/ok"), format!("{:.1}\n", t.elapsed().as_secs_f64())).map_err(|e| e.to_string())
    };
    const MC: &str = "-d binomial -b 1000 -n 3000 --num-chains 4 --seed 1";
    const CAP: usize = 8_000_000;
    if what == "phy" {
        // PhyClone README, "Running PyClone-VI for PhyClone": 40 clusters, mix-weight prior 1000, 100 restarts; PhyClone: default iterations, 4 chains.
        return step("phy", &|o| {
            sh(&format!("{ENVS}/pyclone-vi/bin/pyclone-vi fit -i {w}/total.tsv -o {o}/vi.h5 -c 40 --mix-weight-prior 1000 -r 100 -d binomial --seed 1 > {o}/vi.log 2>&1 && {ENVS}/pyclone-vi/bin/pyclone-vi write-results-file -i {o}/vi.h5 -o {o}/clusters.tsv >> {o}/vi.log 2>&1"), 0)?;
            sh(&format!("{ENVS}/phyclone/bin/phyclone run -i {w}/total.tsv -c {o}/clusters.tsv -o {o}/trace.h5 -d binomial --num-chains 4 --seed 1 > {o}/run.log 2>&1 && {ENVS}/phyclone/bin/phyclone map -i {o}/trace.h5 -o {o}/tree.tsv -t {o}/tree.nwk > {o}/map.log 2>&1"), 0)
        });
    }
    let map = |bin: &str, o: &str| format!("{b}/{bin} map -i {o}/run -o {o}/tree.tsv -t {o}/tree.nwk > {o}/map.log 2>&1");
    step("hpc", &|o| sh(&format!("{b}/haploclone_minalt --hp-mode base run -i {w}/a1.tsv -o {o}/run --precluster-min-alt 1 -d binomial -b 1 -n 2 --num-chains 1 --seed 1 > {o}/run.log 2>&1"), CAP))?;
    step("now", &|o| sh(&format!("{b}/haploclone_joint_purity --pairs {w}/in/pairs.tsv --hp-data {w}/in/data_hp.tsv --segments {w}/in/segments.tsv run -i {w}/in/data_hp.tsv -o {o}/run --precluster-joint --own-hp-counts {MC} > {o}/run.log 2>&1 && {}", map("haploclone_joint_purity", o)), CAP))?;
    let tree = |o: &str, input: &str, clusters: &str, pairs: &str| sh(&format!("{b}/haploclone_main --hp-mode base {pairs} run -i {input} -c {clusters} -o {o}/run {MC} > {o}/run.log 2>&1 && {}", map(&format!("haploclone_main --hp-mode base {pairs}"), o)), CAP);
    let (hpc, joint) = (format!("{w}/hpc/run.precluster.tsv"), format!("{w}/now/run.precluster_joint.tsv"));
    let pairs = format!("--pairs {w}/pairs.tsv --hp-data {w}/a1.tsv --segments {w}/in/segments.tsv --pair-weight 100");
    step("h", &|o| tree(o, &format!("{w}/now/run.own_hp.tsv"), &hpc, ""))?;
    step("old", &|o| tree(o, &format!("{w}/a1.tsv"), &hpc, &pairs))?;
    step("new", &|o| tree(o, &format!("{w}/a1.tsv"), &joint, &pairs))
}

/// {node: parent} of a newick text with labelled inner nodes, e.g. (((2)1)0)root;
fn newick(t: &str) -> Parents {
    let (mut out, mut open, mut top): (Parents, Vec<Vec<String>>, Vec<String>) = (Parents::new(), vec![], vec![]);
    let (mut name, mut kids): (String, Vec<String>) = (String::new(), vec![]);
    for ch in t.trim().chars() {
        match ch {
            '(' => open.push(std::mem::take(&mut top)),
            ',' | ')' | ';' => {
                let n = name.split(':').next().unwrap().to_string();
                name.clear();
                for k in kids.drain(..) { out.insert(k, n.clone()); }
                top.push(n);
                if ch == ')' { kids = std::mem::replace(&mut top, open.pop().expect("balanced brackets")); }
            }
            _ => name.push(ch),
        }
    }
    out
}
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

/// `want` = clones with >= 5 seen SNVs, `kc` = clusters of the clustering step, `k` = clones of the final tree.
struct Score { want: usize, kc: usize, k: usize, kc_ok: bool, k_ok: bool, tree: bool, strict: bool }

fn score(set: &str, seed: &str, arm: &str) -> Res<Score> {
    let w = dir(set, seed);
    let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for r in table(&format!("{w}/a1.tsv"))? { *seen.entry(clone[&r["mutation_id"]].clone()).or_default() += 1; }
    let full = parents(&format!("{w}/in/truth_tree.tsv"))?;
    let (t5, t1) = (truth(&full, &seen, 5), truth(&full, &seen, 1));
    let distinct = |p: &str, c: &str| -> Res<HashSet<String>> { Ok(table(p)?.into_iter().map(|r| r[c].clone()).collect()) };
    let kc = distinct(&match arm { "h" | "old" => format!("{w}/hpc/run.precluster.tsv"), "phy" => format!("{w}/phy/clusters.tsv"), _ => format!("{w}/now/run.precluster_joint.tsv") }, "cluster_id")?.len();
    let used = distinct(&format!("{w}/{arm}/tree.tsv"), "clone_id")?;
    let all = newick(&fs::read_to_string(format!("{w}/{arm}/tree.nwk")).map_err(|e| e.to_string())?);
    let got: Parents = all.iter().filter(|(c, _)| used.contains(*c)).map(|(c, p)| {
        let mut p = p;
        while let (Some(q), false) = (all.get(p), used.contains(p)) { p = q; }
        (c.clone(), p.clone())
    }).collect();
    let (s, ks) = (shape(&got), [t5.len(), t1.len()]);
    Ok(Score { want: t5.len(), kc, k: got.len(), kc_ok: ks.contains(&kc), k_ok: ks.contains(&got.len()), tree: s == shape(&t5) || s == shape(&t1), strict: s == shape(&full) })
}

/// Two-sided exact sign test.
fn sign(up: usize, down: usize) -> f64 {
    let (n, t) = (up + down, up.abs_diff(down));
    let (mut c, mut s) = (1f64, 0.0);
    for k in 0..=n {
        if k > 0 { c = c * (n - k + 1) as f64 / k as f64; }
        if k.abs_diff(n - k) >= t { s += c; }
    }
    (s / 2f64.powi(n as i32)).min(1.0)
}
fn holm(p: &[f64]) -> Vec<f64> {
    let mut i: Vec<usize> = (0..p.len()).collect();
    i.sort_by(|a, b| p[*a].total_cmp(&p[*b]));
    let (mut out, mut top) = (vec![0.0; p.len()], 0f64);
    for (r, j) in i.into_iter().enumerate() { top = top.max((p[j] * (p.len() - r) as f64).min(1.0)); out[j] = top; }
    out
}

type Rows = Vec<(String, String, Res<Score>)>; // seed, true shape class, score

fn hist(v: &Rows, f: impl Fn(&Score) -> usize) -> String {
    let mut h: BTreeMap<usize, usize> = BTreeMap::new();
    for s in v.iter().filter_map(|x| x.2.as_ref().ok()) { *h.entry(f(s)).or_default() += 1; }
    h.iter().map(|(k, n)| format!("{k}:{n}")).collect::<Vec<_>>().join(" ")
}

fn report(sets: &[&str], rows: bool) {
    let mut all: BTreeMap<(usize, usize), Rows> = BTreeMap::new();
    println!("set\tarm\tclusters right\tclones right\ttree right\tstrict\tline\tbranch\ttree right among clones right\tmissing\tclusters found\tclones in the tree");
    for (i, set) in sets.iter().enumerate() {
        for (j, arm) in ARMS.iter().enumerate() {
            let v: Rows = table(&list(set)).unwrap().iter().map(|r| (r["seed"].clone(), r["shape"].clone(), score(set, &r["seed"], arm))).collect();
            let n = |f: &dyn Fn(&Score) -> bool, c: &str| v.iter().filter(|x| x.1.contains(c) && x.2.as_ref().is_ok_and(f)).count();
            let of = |c: &str| v.iter().filter(|x| x.1.contains(c)).count();
            println!("{set}\t{arm}\t{}\t{}\t{}/{}\t{}\t{}/{}\t{}/{}\t{}/{}\t{}\t{}\t{}", n(&|s| s.kc_ok, ""), n(&|s| s.k_ok, ""), n(&|s| s.tree, ""), v.len(), n(&|s| s.strict, ""), n(&|s| s.tree, "line"), of("line"),
                n(&|s| s.tree, "branch"), of("branch"), n(&|s| s.tree, ""), n(&|s| s.k_ok, ""), v.iter().filter(|x| x.2.is_err()).count(), hist(&v, |s| s.kc), hist(&v, |s| s.k));
            if rows { for x in &v { match &x.2 { Ok(s) => println!("    {}\t{}\twant {}\tclusters {}\tclones {}\ttree {}", x.0, x.1, s.want, s.kc, s.k, s.tree as u8), Err(e) => println!("    {}\t{e}", x.0) } } }
            all.insert((i, j), v);
        }
    }
    let at = |a: &str| ARMS.iter().position(|x| *x == a).unwrap();
    type Key = fn(&Score) -> bool;
    let keys: [(&str, Key); 3] = [("tree right", |s| s.tree), ("clones right", |s| s.k_ok), ("clusters right", |s| s.kc_ok)];
    for (a, b) in [("old", "new"), ("old", "now"), ("new", "now"), ("h", "old"), ("phy", "old"), ("phy", "new")] {
        for (name, key) in keys {
            let ok = |x: &Res<Score>| x.as_ref().is_ok_and(key); // a missing run counts as wrong
            let mut q: Vec<[usize; 4]> = (0..sets.len()).map(|i| {
                let z = || all[&(i, at(a))].iter().zip(&all[&(i, at(b))]).map(|(x, y)| (ok(&x.2), ok(&y.2)));
                [z().filter(|x| x.0).count(), z().filter(|x| x.1).count(), z().filter(|x| !x.0 && x.1).count(), z().filter(|x| x.0 && !x.1).count()]
            }).collect();
            let adj = holm(&q.iter().map(|x| sign(x[2], x[3])).collect::<Vec<_>>());
            q.push(q.iter().fold([0; 4], |s, x| [s[0] + x[0], s[1] + x[1], s[2] + x[2], s[3] + x[3]]));
            println!("\n{a} -> {b}, {name}");
            for (i, x) in q.iter().enumerate() {
                println!("  {}\t{} -> {}\tbetter {} worse {}\tp {:.2e}{}", sets.get(i).unwrap_or(&"all"), x[0], x[1], x[2], x[3], sign(x[2], x[3]), adj.get(i).map_or(String::new(), |p| format!("\tHolm {p:.2e}")));
            }
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let sets: Vec<&str> = a[1].split(',').collect();
    match a[0].as_str() {
        "sim" => for s in sets {
            if Path::new(&list(s)).exists() { println!("{s}: already drawn"); continue; }
            println!("{}", pick(s));
        },
        "run" => {
            // One tree of every set in turn, so that a partial run covers all sets evenly.
            let t: Vec<(&str, Vec<Row>)> = sets.iter().map(|s| (*s, table(&list(s)).unwrap())).collect();
            let n = t.iter().map(|x| x.1.len()).max().unwrap();
            let j: Vec<(&str, &str)> = (0..n).flat_map(|i| t.iter().filter_map(move |(s, r)| r.get(i).map(|r| (*s, r["seed"].as_str())))).collect();
            let bad: Vec<String> = parallel(&j, a.get(3).map_or(28, |x| x.parse().unwrap()), |(s, x)| {
                let w = dir(s, x);
                if !Path::new(&format!("{w}/a1.tsv")).exists() { prepare(&w)?; }
                run(s, x, &a[2])
            }).into_iter().filter_map(|r| r.err()).collect();
            println!("{} trees, {} failed {:#?}", j.len(), bad.len(), bad);
        }
        "score" => report(&sets, a.iter().any(|x| x == "--rows")),
        x => panic!("unknown command {x}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn par(x: &[(&str, &str)]) -> Parents { x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect() }

    #[test]
    fn newick_with_inner_labels() {
        assert_eq!(newick("(((2)1)0)root;"), par(&[("0", "root"), ("1", "0"), ("2", "1")]));
        assert_eq!(newick("((2:1.0,(4)3)0)root;\n"), par(&[("0", "root"), ("2", "0"), ("3", "0"), ("4", "3")]));
        assert_eq!(newick("(((5,6)2,3)1)root;"), par(&[("1", "root"), ("2", "1"), ("3", "1"), ("5", "2"), ("6", "2")]));
    }
    #[test]
    fn shapes() {
        let chain = par(&[("1", "root"), ("2", "1"), ("3", "2")]);
        assert_eq!(shape(&chain), shape(&par(&[("0", "root"), ("1", "2"), ("2", "0")])));
        assert_ne!(shape(&chain), shape(&par(&[("0", "root"), ("1", "0"), ("2", "0")])));
        assert!(!branches(&chain) && branches(&par(&[("0", "root"), ("1", "0"), ("2", "0")])));
        let seen = [("1".to_string(), 9), ("3".to_string(), 9)].into();
        assert_eq!(truth(&chain, &seen, 5), par(&[("1", "root"), ("3", "1")]));
    }
    #[test]
    fn exact_test_and_holm() {
        assert!((sign(6, 0) - 0.03125).abs() < 1e-12);
        assert!((sign(8, 2) - 0.109375).abs() < 1e-12);
        assert_eq!((sign(0, 0), sign(3, 3)), (1.0, 1.0));
        let h = holm(&[0.01, 0.04, 0.03]);
        assert!((h[0] - 0.03).abs() < 1e-12 && (h[1] - 0.06).abs() < 1e-12 && (h[2] - 0.06).abs() < 1e-12);
    }
    #[test]
    fn keeps_seen_snvs() {
        let t = "mutation_id\tsnv_hp\talt_hp1\talt_hp2\nm1\tHP1\t0\t3\nm2\tHP2\t0\t1\nm3\tNA\t2\t0\n";
        assert_eq!(seen_rows(t), "mutation_id\tsnv_hp\talt_hp1\talt_hp2\nm2\tHP2\t0\t1\n");
        assert_eq!(only("a\tb\tx\nm1\tm2\t1\nm2\tm2\t1\n", &["m2"].into(), 2), "a\tb\tx\nm2\tm2\t1\n");
    }
}
