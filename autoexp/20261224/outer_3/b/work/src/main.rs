//! 小測：purity 0.6 的樹，如果能先知道每條 read 是腫瘤還是正常細胞，群數會不會變準。
//! o3b sim <arm> <purity> <depth> <read_kb> <前 N 棵 purity 0.6 的樹> <jobs>：同一棵樹換 purity／深度重抽 read，跑 bayes（v32，和既有結果同版）
//! o3b cmp <我的 arm> <既有組> <既有 arm>：同一批樹配對比較
//! o3b meth <窗數> <jobs>：HG008 腫瘤與正常組織的 read，只看甲基化分不分得開
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::process::Command;

#[path = "../../../../exp/src/bam.rs"]
mod bam;

const WORK: &str = "/bip8_disk/boyu114/main_work/autoexp/20261224/outer_3/b/work";
const HG: &str = "/big8_disk/yungjen114/data/HG008";

fn trees() -> Vec<Rec> {
    table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap().into_iter().filter(|r| r["purity"] == "0.6").collect()
}

fn score(d: &str, arm: &str) -> Res<Score> {
    let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv"))?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
    Ok(grade(&clone, &parents(&format!("{d}/in/truth_tree.tsv"))?, &seen, &answer(&format!("{d}/{arm}"))?))
}

fn sim(arm: &str, purity: f64, depth: usize, kb: usize, first: usize, jobs: usize) {
    // 環境變數 SEEDS 有給就只做這幾棵
    let pick = std::env::var("SEEDS").unwrap_or_default();
    let all: Vec<Rec> = trees().into_iter().filter(|r| pick.is_empty() || pick.split(',').any(|x| x == r["seed"])).collect();
    let t = std::time::Instant::now();
    let r = parallel(&all[..first.min(all.len())], jobs, |r| -> Res<f64> {
        let t = std::time::Instant::now();
        let seed: u64 = r["seed"].parse().unwrap();
        let (d, tmp) = (format!("{WORK}/{arm}/s{seed}"), format!("{WORK}/tmp/{arm}_{seed}"));
        let mut s = spec("dev", seed);
        (s.purity, s.depth, s.read_kb) = (purity, depth, kb);
        let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(command(&s, seed, &tmp)).output().map_err(|e| e.to_string())?;
        if !o.status.success() {
            return Err(String::from_utf8_lossy(&o.stderr).into());
        }
        convert(&tmp, &format!("{d}/in"))?;
        let old = fs::read_to_string(format!("{DATA}/dev.pe4/s{seed}/in/truth_tree.tsv")).map_err(|e| e.to_string())?;
        assert_eq!(old, fs::read_to_string(format!("{d}/in/truth_tree.tsv")).unwrap(), "不是同一棵樹");
        // purity 誤差和既有組用同一個亂數（標準差 0.04）
        let p = (purity + PURITY_SD * Rng::new(seed.wrapping_mul(17) + 5).normal()).clamp(0.05, 1.0);
        let f = format!("{d}/in/data_hp.tsv");
        let x = fs::read_to_string(&f).unwrap();
        let at = x.lines().next().unwrap().split('\t').position(|c| c == "tumour_content").unwrap();
        let y: String = x.lines().enumerate().map(|(i, l)| {
            let mut c: Vec<String> = l.split('\t').map(String::from).collect();
            if i > 0 { c[at] = format!("{p:.4}") }
            c.join("\t") + "\n"
        }).collect();
        fs::write(&f, y).unwrap();
        let o = Command::new(format!("{DATA}/bin/v32/bayes")).args([&d, "t1", "1", "--min-snvs", "5"]).output().map_err(|e| e.to_string())?;
        if !o.status.success() {
            return Err(String::from_utf8_lossy(&o.stderr).into());
        }
        Ok(t.elapsed().as_secs_f64())
    });
    let mut z: Vec<f64> = r.iter().filter_map(|x| x.as_ref().ok()).copied().collect();
    z.sort_by(f64::total_cmp);
    println!("{arm}: {} trees, {} failed {:?}, {:.0} s, median {:.1} s", r.len(), r.len() - z.len(), r.iter().filter_map(|x| x.as_ref().err()).next(), t.elapsed().as_secs_f64(), z.get(z.len() / 2).unwrap_or(&0.0));
}

fn cmp(mine: &str, set: &str, arm: &str) {
    let (mut n, mut a, mut b, mut up, mut down, mut a1, mut b1, mut ta, mut tb) = (0, 0, 0, 0, 0, 0, 0, 0, 0);
    let mut bins: BTreeMap<usize, [usize; 3]> = BTreeMap::new();
    for r in trees() {
        let s: u64 = r["seed"].parse().unwrap();
        let (Ok(x), Ok(y)) = (score(&dir(set, s), arm), score(&format!("{WORK}/{mine}/s{s}"), "t1")) else { continue };
        n += 1;
        a += x.k_ok as usize;
        b += y.k_ok as usize;
        a1 += (x.off <= 1) as usize;
        b1 += (y.off <= 1) as usize;
        ta += x.tree_ok as usize;
        tb += y.tree_ok as usize;
        up += (!x.k_ok && y.k_ok) as usize;
        down += (x.k_ok && !y.k_ok) as usize;
        let g: f64 = r["min_gap"].parse().unwrap();
        let e = bins.entry([0.02, 0.05, 0.1].iter().filter(|c| g >= **c).count()).or_default();
        e[0] += x.k_ok as usize;
        e[1] += y.k_ok as usize;
        e[2] += 1;
    }
    println!("{set}/{arm} -> {mine}: {n} trees, K right {a} -> {b} (better {up} worse {down}, p {:.3}), off<=1 {a1} -> {b1}, tree {ta} -> {tb}; by gap <0.02,<0.05,<0.1,>=0.1 [before, after, n] {bins:?}", sign(up, down));
}

/// 每條 read 的（分數, 是不是甲）：每個 CpG 用其他 read 的甲／乙甲基化比例算概似比，自己不算在內。
fn split(a: &[bam::Read], b: &[bam::Read]) -> Vec<(f64, bool)> {
    let mut sum: HashMap<i64, [f64; 4]> = HashMap::new();
    for (k, v) in [(0, a), (2, b)] {
        for (p, m) in v.iter().flat_map(|r| &r.cpg) {
            let e = sum.entry(*p).or_default();
            e[k] += *m as f64;
            e[k + 1] += 1.0;
        }
    }
    let one = |r: &bam::Read, first: bool| {
        let s: f64 = r.cpg.iter().map(|(p, m)| {
            let (mut e, m) = (sum[p], *m as f64);
            let k = if first { 0 } else { 2 };
            e[k] -= m;
            e[k + 1] -= 1.0;
            if e[1] < 4.0 || e[3] < 4.0 {
                return 0.0;
            }
            let q = |s: f64, n: f64| ((s + 0.5) / (n + 1.0)).clamp(0.05, 0.95);
            let l = |q: f64| (m * q + (1.0 - m) * (1.0 - q)).ln();
            l(q(e[0], e[1])) - l(q(e[2], e[3]))
        }).sum();
        (s, first)
    };
    a.iter().map(|r| one(r, true)).chain(b.iter().map(|r| one(r, false))).collect()
}

fn auc(v: &[(f64, bool)]) -> f64 {
    let mut v = v.to_vec();
    v.sort_by(|x, y| x.0.total_cmp(&y.0));
    let (mut lo, mut u) = (0.0, 0.0);
    let (p, n) = (v.iter().filter(|x| x.1).count() as f64, v.iter().filter(|x| !x.1).count() as f64);
    for x in &v {
        if x.1 { u += lo } else { lo += 1.0 }
    }
    u / (p * n)
}

fn meth(windows: usize, jobs: usize) {
    let f = [
        format!("{HG}/ONT/HG008-T_GRCh38_GIABv3_ONT-R10.4.1-doradov0.3.4-5mCG-5hmC_63x_UCSC_20230905.bam"),
        format!("{HG}/ONT_UL/HG008-T_GRCh38_GIABv3_ONT-UL-R10.4.1-dorado0.4.3_sup4.2.0_5mCG_5hmCG_54x_UCSC_20231031.bam"),
        format!("{HG}/ONT/HG008-N-D_GRCh38-GIABv3_ONT-R1041-dorado_0.5.3_5mC_5hmC_94x.bam"),
        format!("{HG}/ONT/HG008-N-P_GRCh38-GIABv3_ONT-R1041-dorado_0.5.3_5mC_5hmC_41x.bam"),
    ];
    let pos = table(&format!("{DATA}/hg008/ont/in/pos.tsv")).unwrap();
    let mut r = Rng::new(3);
    let at: Vec<(String, i64)> = (0..windows).map(|_| { let x = &pos[r.below(pos.len())]; (x["chr"].clone(), x["pos"].parse().unwrap()) }).collect();
    for kb in [15i64, 60] {
        let got = parallel(&at, jobs, |(c, p)| {
            let (lo, hi) = (p - kb * 500, p + kb * 500);
            let v: Vec<Vec<bam::Read>> = f.iter().map(|b| {
                // 每條 read 剪到窗內、至少蓋住八成；每個 BAM 最多 25 條
                let mut v: Vec<bam::Read> = bam::region(b, c, *p, *p + 1, &HashMap::new()).into_iter().filter(|x| x.end.min(hi) - x.start.max(lo) >= kb * 800).take(25).collect();
                v.iter_mut().for_each(|x| x.cpg.retain(|q, _| (lo..hi).contains(q)));
                v
            }).collect();
            [(0, 2), (0, 3), (1, 2), (0, 1), (2, 3)].map(|(i, j)| if v[i].len() >= 8 && v[j].len() >= 8 { split(&v[i], &v[j]) } else { vec![] })
        });
        for (k, name) in ["T-ONT vs N-D", "T-ONT vs N-P", "T-UL vs N-D", "control T-ONT vs T-UL", "control N-D vs N-P"].iter().enumerate() {
            let all: Vec<(f64, bool)> = got.iter().flat_map(|x| x[k].iter().copied()).collect();
            let mut each: Vec<f64> = got.iter().filter(|x| !x[k].is_empty()).map(|x| auc(&x[k])).collect();
            each.sort_by(f64::total_cmp);
            if each.is_empty() { println!("{kb} kb\t{name}\tno window"); continue }
            let bad = all.iter().filter(|x| (x.0 > 0.0) != x.1).count() as f64 / all.len() as f64;
            println!("{kb} kb\t{name}\twindows {}\treads {}\tpooled AUC {:.3}\twindow AUC median {:.3}, 10% {:.3}\twrong side of 0 {:.3}", each.len(), all.len(), auc(&all), each[each.len() / 2], each[each.len() / 10], bad);
        }
    }
}


/// CCF 差 < 0.1 的兩個真 clone（各 ≥ 5 個 SNV）在答案裡有沒有分開（分布差 ≥ 0.5），依兩者平均 CCF 與 purity 分格。
fn pairs(d: &str, arm: &str) -> Res<Vec<(f64, bool)>> {
    let ccf: BTreeMap<String, f64> = table(&format!("{d}/in/truth_tree.tsv"))?.into_iter().map(|r| (r["clone"].clone(), r["true_ccf"].parse().unwrap())).collect();
    let ans = answer(&format!("{d}/{arm}"))?;
    let mut spread: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    for r in table(&format!("{d}/in/truth.tsv"))? {
        if let Some(c) = ans.cluster.get(&r["mutation_id"]) {
            *spread.entry(r["clone"].clone()).or_default().entry(c.clone()).or_default() += 1.0;
        }
    }
    let big: Vec<(&String, &BTreeMap<String, f64>)> = spread.iter().filter(|x| x.1.values().sum::<f64>() >= 5.0).collect();
    let mut o = vec![];
    for (i, (a, x)) in big.iter().enumerate() {
        for (b, y) in &big[i + 1..] {
            if (ccf[*a] - ccf[*b]).abs() < 0.1 {
                let (sx, sy): (f64, f64) = (x.values().sum(), y.values().sum());
                let same: f64 = x.iter().map(|(k, v)| (v / sx).min(y.get(k).unwrap_or(&0.0) / sy)).sum();
                o.push(((ccf[*a] + ccf[*b]) / 2.0, 1.0 - same >= 0.5));
            }
        }
    }
    Ok(o)
}

fn whereis(set: &str, arm: &str) {
    let mut n: BTreeMap<(String, usize), [usize; 2]> = BTreeMap::new();
    let mut t: BTreeMap<(String, bool), [usize; 2]> = BTreeMap::new();
    let mine = !fs::exists(format!("{DATA}/{set}")).unwrap();
    for r in table(&format!("{DATA}/{}/list.tsv", if mine { "dev.pe4" } else { set })).unwrap() {
        let s: u64 = r["seed"].parse().unwrap();
        let d = if mine { format!("{WORK}/{set}/s{s}") } else { dir(set, s) };
        let (Ok(all), Ok(sc)) = (pairs(&d, arm), score(&d, arm)) else { continue };
        let e = t.entry((r["purity"].clone(), all.iter().any(|x| x.0 >= 0.8))).or_default();
        e[0] += sc.k_ok as usize;
        e[1] += 1;
        for (c, ok) in all {
            let e = n.entry((r["purity"].clone(), [0.1, 0.4, 0.8].iter().filter(|x| c >= **x).count())).or_default();
            e[0] += ok as usize;
            e[1] += 1;
        }
    }
    println!("{set} {arm}: pairs with CCF gap < 0.1 kept apart, by purity and mean CCF");
    for ((p, near), v) in t {
        println!("  purity {p}\ttree {} a close pair at CCF >= 0.8\tK right {}/{} = {:.2}", if near { "has" } else { "has no" }, v[0], v[1], v[0] as f64 / v[1] as f64);
    }
    for ((p, b), v) in n {
        println!("  purity {p}\tCCF {}\t{}/{} = {:.2}", ["<0.1", "0.1-0.4", "0.4-0.8", ">=0.8"][b], v[0], v[1], v[0] as f64 / v[1] as f64);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "sim" => sim(&a[1], a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap()),
        "cmp" => cmp(&a[1], &a[2], &a[3]),
        "meth" => meth(a[1].parse().unwrap(), a[2].parse().unwrap()),
        "where" => a[1..].chunks(2).for_each(|x| whereis(&x[0], &x[1])),
        x => panic!("unknown {x}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn auc_counts_ordered_pairs() {
        assert_eq!(auc(&[(1.0, true), (0.0, false)]), 1.0);
        assert_eq!(auc(&[(0.0, true), (1.0, false)]), 0.0);
        assert_eq!(auc(&[(0.0, false), (1.0, true), (2.0, false), (3.0, true)]), 0.75);
    }
    #[test]
    fn methylation_tells_two_groups_apart() {
        let r = |m: f32| bam::Read { name: String::new(), start: 0, end: 1, hp: 0, hets: 0, agree: 0.0, cpg: (0..20).map(|p| (p, m)).collect(), base: HashMap::new() };
        let v = split(&(0..8).map(|_| r(0.9)).collect::<Vec<_>>(), &(0..8).map(|_| r(0.1)).collect::<Vec<_>>());
        assert!(v.iter().all(|x| (x.0 > 0.0) == x.1));
        let v = split(&(0..8).map(|_| r(0.9)).collect::<Vec<_>>(), &(0..8).map(|_| r(0.9)).collect::<Vec<_>>());
        assert!(v.iter().all(|x| x.0.abs() < 0.3));
    }
}
