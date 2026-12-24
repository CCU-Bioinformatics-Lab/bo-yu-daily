//! source <set> <輸出組> <perfect | AUC>
//! 模擬「每條 read 來自腫瘤還是正常細胞」的標記（例如甲基化分類器）。只做 purity < 1 的樹。
//! 來源：帶突變的 read 一定是腫瘤；沒突變的 read 依真值算出是腫瘤的機率再抽（條件於真值與樣式的精確分布）。
//! perfect：直接拿掉正常細胞的 read。AUC：不拿掉任何 read，寫出分類分數所在的格子（腫瘤 N(d,1)、正常 N(0,1)，AUC = Φ(d/√2)）：
//!   `source.tsv`＝每個 SNV 自己 HP 上沒突變的 read 在各格的數目；`reads.tsv` 多一欄 `bin`；`bins.tsv`＝各格在腫瘤、正常的機率。
//! 改自外圈 3 提案 A 的 `strip`。
use exp::sets::*;
use exp::*;
use std::collections::{HashMap, HashSet};
use std::fs;

pub const EDGE: [f64; 5] = [-0.5, 0.3, 0.9, 1.5, 2.3];

/// 標準常態累積分布（Abramowitz–Stegun 7.1.26，誤差 < 1.5e-7）
fn phi(x: f64) -> f64 {
    let z = x.abs() / 2f64.sqrt();
    let t = 1.0 / (1.0 + 0.3275911 * z);
    let e = 1.0 - t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * (-z * z).exp();
    if x >= 0.0 { 0.5 + 0.5 * e } else { 0.5 - 0.5 * e }
}

/// AUC → 兩個分布的距離
fn apart(auc: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 10.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if phi(m / 2f64.sqrt()) < auc { lo = m } else { hi = m }
    }
    lo
}

/// 分數落在各格的機率，分布 N(mu, 1)
fn cells(mu: f64) -> Vec<f64> {
    let c: Vec<f64> = EDGE.iter().map(|e| phi(e - mu)).collect();
    (0..=EDGE.len()).map(|i| if i < EDGE.len() { c[i] } else { 1.0 } - if i > 0 { c[i - 1] } else { 0.0 }).collect()
}

/// 腫瘤細胞裡，完全沒有這些 clone 的突變的比例（1 − 這些 clone 子樹聯集的 CCF）
fn free(cl: &[&str], par: &Parents, ccf: &HashMap<String, f64>) -> f64 {
    let u: HashSet<&str> = cl.iter().copied().collect();
    let covered = |c: &str| {
        let mut x = c.to_string();
        while let Some(p) = par.get(&x).filter(|p| *p != "root") {
            if u.contains(p.as_str()) {
                return true;
            }
            x = p.clone();
        }
        false
    };
    (1.0 - u.iter().filter(|c| !covered(c)).map(|c| ccf[*c]).sum::<f64>()).max(0.0)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (set, out) = (&a[0], &a[1]);
    let perfect = a[2] == "perfect";
    let d = if perfect { 0.0 } else { apart(a[2].parse().unwrap()) };
    let list = fs::read_to_string(format!("{DATA}/{set}/list.tsv")).unwrap();
    let rho: HashMap<u64, f64> = table(&format!("{DATA}/{set}/list.tsv")).unwrap().into_iter().map(|r| (r["seed"].parse().unwrap(), r["purity"].parse().unwrap())).collect();
    let pick: Vec<u64> = seeds(set).unwrap().into_iter().filter(|s| rho[s] < 0.999).collect();
    let stat = parallel(&pick, 24, |&s| {
        let (x, z) = (format!("{}/in", dir(set, s)), format!("{}/in", dir(out, s)));
        fs::create_dir_all(&z).unwrap();
        let mut r = Rng::new(s ^ 0x03a5);
        let rho = rho[&s];
        let par: Parents = parents(&format!("{x}/truth_tree.tsv")).unwrap().into_iter().map(|(k, v)| (k, v.trim().to_string())).collect();
        let ccf: HashMap<String, f64> = table(&format!("{x}/truth_tree.tsv")).unwrap().iter().map(|r| (r["clone"].clone(), r["true_ccf"].trim().parse().unwrap())).collect();
        let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let mut n = [0usize; 2];
        // 回傳 (是腫瘤, 分數的格子)
        let mut draw = |cl: &[&str], any: bool| {
            let f = rho * free(cl, &par, &ccf);
            let t = any || r.unit() < f / (f + 1.0 - rho);
            n[t as usize] += 1;
            let y = r.normal() + if t { d } else { 0.0 };
            (t, EDGE.iter().filter(|e| y >= **e).count())
        };
        let mut kept: HashMap<String, [usize; 2]> = HashMap::new();
        let mut multi: HashMap<String, [usize; 2]> = HashMap::new();
        let mut zero: HashMap<String, [usize; EDGE.len() + 1]> = HashMap::new();
        let mut reads = String::from(if perfect { "read_id\thap\tsnvs\n" } else { "read_id\thap\tsnvs\tbin\n" });
        for l in fs::read_to_string(format!("{x}/reads.tsv")).unwrap().lines().skip(1) {
            let v: Vec<(&str, usize)> = l.split('\t').nth(2).unwrap().trim().split(',').map(|y| y.split_once(':').unwrap()).map(|(m, b)| (m, b.parse().unwrap())).collect();
            // 突變在第一段找到、第二段卻沒有讀數表的 SNV 不算
            let cl: Vec<&str> = v.iter().map(|y| clone[y.0].as_str()).collect();
            let (t, b) = draw(&cl, v.iter().any(|y| y.1 == 1));
            let keep = t || !perfect;
            for (m, w) in &v {
                multi.entry(m.to_string()).or_default()[*w] += 1;
                kept.entry(m.to_string()).or_default()[*w] += keep as usize;
                if *w == 0 {
                    zero.entry(m.to_string()).or_default()[b] += 1;
                }
            }
            if keep {
                reads += l.trim_end();
                if !perfect {
                    reads += &format!("\t{b}");
                }
                reads.push('\n');
            }
        }
        let src = fs::read_to_string(format!("{x}/data_hp.tsv")).unwrap();
        let head: Vec<&str> = src.lines().next().unwrap().split('\t').map(|y| y.trim()).collect();
        let col = |c: &str| head.iter().position(|y| *y == c).unwrap();
        let mut o = format!("{}\n", head.join("\t"));
        let mut lost = 0;
        for l in src.lines().skip(1) {
            let mut f: Vec<String> = l.split('\t').map(|y| y.trim().to_string()).collect();
            let h = f[col("snv_hp")].to_lowercase();
            if h == "na" {
                continue;
            }
            let c = [&format!("ref_{h}"), &format!("alt_{h}")].map(|k| f[col(k)].parse::<usize>().unwrap());
            let m = multi.get(&f[0]).copied().unwrap_or_default();
            let e = kept.entry(f[0].clone()).or_default();
            for w in 0..2 {
                for _ in 0..c[w] - m[w] {
                    let (t, b) = draw(&[clone[&f[0]].as_str()], w == 1);
                    e[w] += (t || !perfect) as usize;
                    if w == 0 {
                        zero.entry(f[0].clone()).or_default()[b] += 1;
                    }
                }
            }
            let e = *e;
            if e[1] == 0 {
                lost += 1;
                continue;
            }
            f[col(&format!("ref_{h}"))] = e[0].to_string();
            f[col(&format!("alt_{h}"))] = e[1].to_string();
            if perfect {
                // purity 的給定誤差維持原本那棵樹的大小
                let p: f64 = f[col("tumour_content")].parse().unwrap();
                f[col("tumour_content")] = format!("{:.4}", (1.0 + p - rho).min(1.0));
            }
            o += &format!("{}\n", f.join("\t"));
        }
        fs::write(format!("{z}/data_hp.tsv"), o).unwrap();
        fs::write(format!("{z}/reads.tsv"), reads).unwrap();
        for f in ["pos.tsv", "truth.tsv", "truth_tree.tsv"] {
            fs::copy(format!("{x}/{f}"), format!("{z}/{f}")).unwrap();
        }
        if !perfect {
            let mut v: Vec<_> = zero.into_iter().collect();
            v.sort();
            let names: Vec<String> = (0..=EDGE.len()).map(|b| format!("r{b}")).collect();
            let rows: String = v.iter().map(|(m, c)| format!("{m}\t{}\n", c.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t"))).collect();
            fs::write(format!("{z}/source.tsv"), format!("mutation_id\t{}\n{rows}", names.join("\t"))).unwrap();
            let rows: String = cells(d).iter().zip(cells(0.0)).enumerate().map(|(b, (t, n))| format!("{b}\t{t:.8}\t{n:.8}\n")).collect();
            fs::write(format!("{z}/bins.tsv"), format!("bin\ttumour\tnormal\n{rows}")).unwrap();
        }
        (n[1] as f64 / (n[0] + n[1]) as f64, lost)
    });
    let text: String = list.lines().enumerate().filter(|(i, x)| *i == 0 || pick.contains(&x.split('\t').next().unwrap().parse().unwrap())).map(|x| format!("{}\n", x.1)).collect();
    fs::write(format!("{DATA}/{out}/list.tsv"), text).unwrap();
    let k = stat.len() as f64;
    println!("{} trees; tumour share of reads {:.4}; SNVs lost {:.2} per tree; separation d {d:.3}", stat.len(), stat.iter().map(|x| x.0).sum::<f64>() / k, stat.iter().map(|x| x.1).sum::<usize>() as f64 / k);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn scores_and_free_share() {
        assert!((phi(1.959964) - 0.975).abs() < 1e-6 && (apart(0.9) - 1.8124).abs() < 1e-3);
        assert!((cells(1.0).iter().sum::<f64>() - 1.0).abs() < 1e-12);
        let par: Parents = [("a", "root"), ("b", "a"), ("c", "a")].map(|(x, y)| (x.to_string(), y.to_string())).into_iter().collect();
        let ccf: HashMap<String, f64> = [("a", 1.0), ("b", 0.5), ("c", 0.3)].map(|(x, y)| (x.to_string(), y)).into_iter().collect();
        assert!((free(&["b", "c"], &par, &ccf) - 0.2).abs() < 1e-12 && free(&["a", "b"], &par, &ccf) == 0.0 && (free(&["b", "b"], &par, &ccf) - 0.5).abs() < 1e-12);
    }
}
