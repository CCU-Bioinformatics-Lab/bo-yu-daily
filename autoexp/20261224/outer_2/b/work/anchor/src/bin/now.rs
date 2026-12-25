//! now <set,…> <arm> [jobs] [--bin 執行檔] [--seed N] [--stage k|fit] [--from seed] [--to seed] [-- 額外參數]：現有做法（HP＋read pair 聯合分群＋聯合排樹）。寫 `<arm>/clusters.tsv`、`tree.tsv`。
use exp::sets::*;
use exp::*;
use std::{collections::HashSet, fs, path::Path, process::Command};

fn one(set: &str, seed: u64, arm: &str, extra: &str, bin: &str, stage: &str, rng: &str) -> Res<()> {
    let w = dir(set, seed);
    let o = format!("{w}/{arm}");
    if Path::new(&format!("{o}/clusters.tsv")).exists() {
        return Ok(());
    }
    fs::create_dir_all(&o).map_err(|e| e.to_string())?;
    let b = format!("{DATA}/bin/{bin}");
    let c = format!("ulimit -v 16000000; {b} --pairs {w}/in/pairs.tsv --hp-data {w}/in/data_hp.tsv --segments {w}/in/segments.tsv run -i {w}/in/data_hp.tsv -o {o}/run --precluster-joint --own-hp-counts {extra} -d binomial -b 1000 -n 3000 --num-chains 4 --seed {rng} > {o}/run.log 2>&1 && {b} map -i {o}/run -o {o}/map.tsv -t {o}/map.nwk > {o}/map.log 2>&1");
    let mut p = Command::new("bash");
    for v in ["RAYON_NUM_THREADS", "OMP_NUM_THREADS"] {
        p.env(v, "1");
    }
    // 只供量測：--stage 會讓做法讀真值
    if !stage.is_empty() {
        p.env("HC_STAGE", stage).env("HC_STAGE_TRUTH", format!("{w}/in"));
    }
    let r = p.args(["-c", &c]).status().map_err(|e| e.to_string())?;
    if !r.success() {
        return Err(format!("{set} {seed}: {r}"));
    }
    let map = table(&format!("{o}/map.tsv"))?;
    let used: HashSet<&str> = map.iter().map(|r| r["clone_id"].as_str()).collect();
    let all = newick(&fs::read_to_string(format!("{o}/map.nwk")).map_err(|e| e.to_string())?);
    let mut t = String::from("clone\tparent\n");
    for (c, p) in all.iter().filter(|(c, _)| used.contains(c.as_str())) {
        let mut p = p;
        while let (Some(q), false) = (all.get(p), used.contains(p.as_str())) {
            p = q;
        }
        t += &format!("{c}\t{p}\n");
    }
    fs::write(format!("{o}/tree.tsv"), t).map_err(|e| e.to_string())?;
    let rows: String = map.iter().map(|r| format!("{}\t{}\n", r["mutation_id"], r["clone_id"])).collect();
    fs::write(format!("{o}/clusters.tsv"), format!("mutation_id\tcluster_id\n{rows}")).map_err(|e| e.to_string())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let cut = a.iter().position(|x| x == "--").unwrap_or(a.len());
    let extra = a.get(cut + 1..).unwrap_or(&[]).join(" ");
    let jobs: usize = a[..cut].get(2).and_then(|x| x.parse().ok()).unwrap_or(14);
    let opt = |n: &str, d: &str| a[..cut].iter().position(|x| x == n).map_or(d.to_string(), |i| a[i + 1].clone());
    let (bin, stage, rng) = (opt("--bin", "haploclone_joint_purity"), opt("--stage", ""), opt("--seed", "1"));
    // 只做這個範圍的 seed（分給兩個程序時用，範圍不要重疊）
    let (lo, hi): (u64, u64) = (opt("--from", "0").parse().unwrap(), opt("--to", "99999999").parse().unwrap());
    for set in a[0].split(',') {
        let s: Vec<u64> = seeds(set).unwrap().into_iter().filter(|x| (lo..=hi).contains(x)).collect();
        let t = std::time::Instant::now();
        let bad: Vec<String> = parallel(&s, jobs, |x| one(set, *x, &a[1], &extra, &bin, &stage, &rng)).into_iter().filter_map(|r| r.err()).collect();
        println!("{set} {}: {} trees, {} failed {bad:?}, {:.0} s", a[1], s.len(), bad.len(), t.elapsed().as_secs_f64());
    }
}
