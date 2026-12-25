//! anchor <棵數> <工作資料夾>：在 dev.pe4（40×）最小 CCF 差 0.02–0.10 的前 N 棵加上「子群大片段丟失」的 HP 深度量測，重跑 M2。
//! 一個丟失＝一個深度很高的突變：期望＝帶著它的 clone 的 CCF × purity，標準差 s，換成二項的 n = p(1-p)/s²。
//! 真值只用來產生量測和評分；方法不知道丟失屬於哪個 clone。
use exp::{sets::*, smc::*, *};
use std::{collections::HashMap, fs};
fn run(set: &str, seed: u64, w: &str) -> Res<(Score, f64)> {
    let mut d = exp::mix::load(&format!("{w}/in"), false, 1e-6, false)?;
    d.purity_sd = PURITY_SD;
    d.joint = true;
    if let Some(p) = d.pre.as_mut() { p.purity_sd = PURITY_SD }
    let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 1, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
    let seen = f.seen(&d, 5, seed);
    let (k, conf, t) = seen.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let mut z = d.labels(t);
    for j in 0..*k {
        if !z.contains(&j) {
            let c = t.vaf()[j];
            let i = (0..d.len()).filter(|&i| z.iter().filter(|x| **x == z[i]).count() > 1).max_by(|&x, &y| d.fits(x, c).total_cmp(&d.fits(y, c))).unwrap();
            z[i] = j;
        }
    }
    let src = format!("{}/in", dir(set, seed));
    let clone: HashMap<String, String> = table(&format!("{src}/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let vis: Vec<String> = table(&format!("{src}/data_hp.tsv"))?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
    let a = Answer { cluster: d.names.iter().zip(&z).filter(|x| !x.0.starts_with("cn")).map(|(m, j)| (m.clone(), j.to_string())).collect(), tree: t.par.iter().enumerate().map(|(i, p)| (i.to_string(), if *p == exp::mix::ROOT { "root".into() } else { p.to_string() })).collect() };
    Ok((grade(&clone, &parents(&format!("{src}/truth_tree.tsv"))?, &vis, &a), *conf))
}
fn prepare(set: &str, info: &Rec, arm: &(&str, bool, f64), w: &str) -> Res<()> {
    let seed: u64 = info["seed"].parse().unwrap();
    let src = format!("{}/in", dir(set, seed));
    let e = |x: std::io::Error| x.to_string();
    fs::create_dir_all(format!("{w}/in")).map_err(e)?;
    let (mut hp, mut pos) = (fs::read_to_string(format!("{src}/data_hp.tsv")).map_err(e)?, fs::read_to_string(format!("{src}/pos.tsv")).map_err(e)?);
    let given = table(&format!("{src}/data_hp.tsv"))?[0]["tumour_content"].clone();
    let rho: f64 = info["purity"].parse().unwrap();
    let mut r = Rng::new(seed ^ 0x0C41);
    let sub: Vec<f64> = table(&format!("{src}/truth_tree.tsv"))?.iter().filter(|x| x["parent"] != "root").map(|x| x["true_ccf"].parse().unwrap()).collect();
    let one = r.below(sub.len());
    for (i, c) in sub.iter().enumerate() {
        let (p, e) = (c * rho, r.normal());
        if arm.2 == 0.0 || !arm.1 && i != one { continue }
        let n = (p * (1.0 - p) / (arm.2 * arm.2)).max(20.0).round();
        let a = (n * (p + arm.2 * e)).round().clamp(1.0, n);
        hp += &format!("cn{i}\tS1\t{}\t{a}\t1\t1\t2\t{given}\tHP1\t1\t1\t{}\t{a}\t0\t0\t0\t0\ts1\n", n - a, n - a);
        pos += &format!("cn{i}\t99\t{}\n", (i + 1) * 10_000_000);
    }
    fs::write(format!("{w}/in/data_hp.tsv"), hp).map_err(e)?;
    fs::write(format!("{w}/in/pos.tsv"), pos).map_err(e)?;
    fs::copy(format!("{src}/reads.tsv"), format!("{w}/in/reads.tsv")).map_err(e)?;
    Ok(())
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let set = "dev.pe4";
    let list: Vec<Rec> = table(&format!("{DATA}/{set}/list.tsv")).unwrap().into_iter().filter(|r| { let g: f64 = r["min_gap"].parse().unwrap(); (0.02..0.1).contains(&g) }).take(a[0].parse().unwrap()).collect();
    let arms = [("none", false, 0.0), ("one", false, 0.011), ("all", true, 0.011), ("all05", true, 0.05)];
    let jobs: Vec<(usize, usize)> = (0..list.len()).flat_map(|i| (0..arms.len()).map(move |j| (i, j))).filter(|x| x.1 > 0 || x.0 < 4).collect();
    let t0 = std::time::Instant::now();
    let r = parallel(&jobs, 4, |&(i, j)| -> Res<Option<(Score, f64)>> {
        if t0.elapsed().as_secs() > 470 { return Ok(None) }
        let w = format!("{}/{}/s{}", a[1], arms[j].0, list[i]["seed"]);
        prepare(set, &list[i], &arms[j], &w)?;
        run(set, list[i]["seed"].parse().unwrap(), &w).map(Some)
    });
    let base: Vec<Score> = list.iter().map(|i| {
        let d = format!("{}", dir(set, i["seed"].parse().unwrap()));
        let clone = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let vis: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        grade(&clone, &parents(&format!("{d}/in/truth_tree.tsv")).unwrap(), &vis, &answer(&format!("{d}/M2")).unwrap())
    }).collect();
    println!("seed\tgap\tpurity\ttrueK\tM2\tnone\tone\tall\tall05");
    let mut m: HashMap<(usize, usize), Score> = HashMap::new();
    for (x, y) in jobs.iter().zip(r) { match y { Ok(Some(s)) => { m.insert(*x, s.0); } Ok(None) => {} Err(e) => println!("failed {x:?}: {e}") } }
    for (i, l) in list.iter().enumerate() {
        let c = |j| m.get(&(i, j)).map_or("-".into(), |s| s.k.to_string());
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", l["seed"], l["min_gap"], l["purity"], base[i].k5, base[i].k, c(0), c(1), c(2), c(3));
    }
    for j in 1..arms.len() {
        let v: Vec<(&Score, &Score)> = (0..list.len()).filter_map(|i| Some((&base[i], m.get(&(i, j))?))).collect();
        let n = |f: &dyn Fn(&(&Score, &Score)) -> bool| v.iter().filter(|x| f(x)).count();
        let (b, c) = (n(&|x| !x.0.k_ok && x.1.k_ok), n(&|x| x.0.k_ok && !x.1.k_ok));
        println!("{}\ttrees {}\tK right {} -> {}\tbetter {b} worse {c} p {:.3}\toff<=1 {} -> {}\ttree {} -> {}\ttoo many {} -> {}", arms[j].0, v.len(), n(&|x| x.0.k_ok), n(&|x| x.1.k_ok), sign(b, c), n(&|x| x.0.off <= 1), n(&|x| x.1.off <= 1), n(&|x| x.0.tree_ok), n(&|x| x.1.tree_ok), n(&|x| !x.0.k_ok && x.0.k > x.0.k5), n(&|x| !x.1.k_ok && x.1.k > x.1.k5));
    }
    println!("secs {:.0}", t0.elapsed().as_secs_f64());
}
