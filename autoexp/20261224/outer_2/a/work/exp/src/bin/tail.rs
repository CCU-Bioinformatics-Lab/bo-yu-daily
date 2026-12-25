//! tail <棵數> <jobs>：在 dev.pe4 的輸入加上「主幹擴增時累積的中性突變」（CCF 密度 ∝ 1/f²，只加 f ≥ 0.1），看現有積分後驗多報幾群。
//! 數量照 HG008 單拷貝區估：μ/β ＝ 主幹 SNV 數 × 0.0128。真值群數不變（中性突變不是新的 clone）。
use exp::{mix::*, sets::*, smc::*, *};
use std::{collections::HashMap, fs};
fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let list = table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap();
    println!("seed\tk5\tk1\ttail_added\tK_before(M2)\tK_with_tail");
    let r = parallel(&list[..a[0]], a[1], |i| {
        let seed: u64 = i["seed"].parse().unwrap();
        let w = dir("dev.pe4", seed);
        let o = format!("{}/tail2/s{seed}", env!("CARGO_MANIFEST_DIR"));
        fs::create_dir_all(&o).unwrap();
        for f in ["reads.tsv", "pos.tsv"] { fs::write(format!("{o}/{f}"), fs::read(format!("{w}/in/{f}")).unwrap()).unwrap(); }
        let rows = table(&format!("{w}/in/data_hp.tsv")).unwrap();
        let clone: HashMap<String, String> = table(&format!("{w}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let full = parents(&format!("{w}/in/truth_tree.tsv")).unwrap();
        let mut n: HashMap<String, usize> = HashMap::new();
        rows.iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(clone[&r["mutation_id"]].clone()).or_default() += 1);
        let root = full.iter().find(|x| x.1 == "root").unwrap().0;
        let (k5, k1) = (prune(&full, &n, 5).len(), prune(&full, &n, 1).len());
        let rho: f64 = i["purity"].parse().unwrap();
        let mut r = Rng::new(seed ^ 0x7A11);
        let mean = n[root] as f64 * 0.0128 * 9.0;
        let m = (mean + mean.sqrt() * r.normal()).round().max(0.0) as usize;
        let mut t = fs::read_to_string(format!("{w}/in/data_hp.tsv")).unwrap();
        let mut pos = fs::read_to_string(format!("{o}/pos.tsv")).unwrap();
        let mut added = 0;
        for j in 0..m {
            // 1/f² 在 [0.1, 1]：1/f 均勻
            let f = 1.0 / (1.0 + 9.0 * r.unit());
            let x = &rows[r.below(rows.len())];
            let g = |c: &str| x[c].parse::<usize>().unwrap();
            let (d1, d2) = (g("ref_hp1") + g("alt_hp1"), g("ref_hp2") + g("alt_hp2"));
            let one = r.unit() < 0.5;
            let d = if one { d1 } else { d2 };
            let al = (0..d).filter(|_| r.unit() < f * rho).count();
            if al == 0 { continue }
            let (r1, a1, r2, a2) = if one { (d1 - al, al, d2, 0) } else { (d1, 0, d2 - al, al) };
            t += &format!("m9{j:05}t\tS1\t{}\t{al}\t1\t1\t2\t{}\t{}\t1\t1\t{r1}\t{a1}\t{r2}\t{a2}\t0\t0\ts1\r\n", d1 + d2 - al, x["tumour_content"], if one { "HP1" } else { "HP2" });
            pos += &format!("m9{j:05}t\tchrT\t{}\n", 1 + j * 1_000_000);
            added += 1;
        }
        fs::write(format!("{o}/data_hp.tsv"), t).unwrap();
        fs::write(format!("{o}/pos.tsv"), pos).unwrap();
        let mut d = load(&o, false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        d.joint = true;
        if let Some(p) = d.pre.as_mut() { p.purity_sd = PURITY_SD; }
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: 2, kmax: 7, reps: 2, seed, trunk: Trunk::Same, alpha: 1.0 });
        let top = |v: Vec<(usize, f64)>| v.into_iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0;
        let k = top(f.seen(&d, 5, seed).into_iter().map(|x| (x.0, x.1)).collect());
        let old = top(fs::read_to_string(format!("{w}/M2/post.tsv")).unwrap().lines().filter(|l| l.starts_with("# seen")).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1].parse().unwrap(), f[2].parse().unwrap()) }).collect());
        println!("{seed}\t{k5}\t{k1}\t{added}\t{old}\t{k}");
        (k5, k1, old, k)
    });
    let c = |f: &dyn Fn(&(usize, usize, usize, usize)) -> bool| r.iter().filter(|x| f(x)).count();
    let ok = |x: &(usize, usize, usize, usize), k: usize| k == x.0 || k == x.1;
    println!("\ntrees {}\tK right {} -> {}\tover {} -> {}\tunder {} -> {}\twithin one {} -> {}", r.len(), c(&|x| ok(x, x.2)), c(&|x| ok(x, x.3)), c(&|x| x.2 > x.1), c(&|x| x.3 > x.1), c(&|x| x.2 < x.0), c(&|x| x.3 < x.0), c(&|x| x.2.abs_diff(x.0).min(x.2.abs_diff(x.1)) <= 1), c(&|x| x.3.abs_diff(x.0).min(x.3.abs_diff(x.1)) <= 1));
}
