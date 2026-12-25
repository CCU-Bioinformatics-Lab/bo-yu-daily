//! cov <site_groups.tsv> <ont 前綴> <ul 前綴> <hifi 前綴>
//! 位點之間突變比例的真變異（扣掉二項抽樣）有多少是兩股共有、兩批資料共有。
use exp::*;
use std::collections::HashMap;
type S = [f64; 4]; // af nf ar nr

/// 位點間變異與共變異，附留一法標準誤。x、y 是 (突變, 總數)。
fn jack(n: usize, f: impl Fn(Option<usize>) -> f64) -> (f64, f64) {
    let all = f(None);
    let j: Vec<f64> = (0..n).map(|i| f(Some(i))).collect();
    let m = j.iter().sum::<f64>() / n as f64;
    (all, (j.iter().map(|x| (x - m).powi(2)).sum::<f64>() * (n - 1) as f64 / n as f64).sqrt())
}
/// 同一批 read 內：E[x(x-1)/(n(n-1))] − 平均²
fn var(v: &[(f64, f64)], skip: Option<usize>) -> f64 {
    let w: Vec<&(f64, f64)> = v.iter().enumerate().filter(|x| Some(x.0) != skip).map(|x| x.1).collect();
    let k = w.len() as f64;
    let m = w.iter().map(|x| x.0 / x.1).sum::<f64>();
    let sq = w.iter().map(|x| (x.0 / x.1).powi(2)).sum::<f64>();
    w.iter().map(|x| x.0 * (x.0 - 1.0) / (x.1 * (x.1 - 1.0))).sum::<f64>() / k - (m * m - sq) / (k * (k - 1.0))
}
fn cov(a: &[(f64, f64)], b: &[(f64, f64)], skip: Option<usize>) -> f64 {
    let w: Vec<(f64, f64)> = a.iter().zip(b).enumerate().filter(|x| Some(x.0) != skip).map(|x| (x.1 .0 .0 / x.1 .0 .1, x.1 .1 .0 / x.1 .1 .1)).collect();
    let k = w.len() as f64;
    let (ma, mb) = (w.iter().map(|x| x.0).sum::<f64>() / k, w.iter().map(|x| x.1).sum::<f64>() / k);
    w.iter().map(|x| (x.0 - ma) * (x.1 - mb)).sum::<f64>() / (k - 1.0)
}
fn show(name: &str, x: (f64, f64)) {
    println!("  {name}\t{:.6} ± {:.6}", x.0, x.1);
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mut lab: HashMap<String, &str> = HashMap::new();
    let cells = [("H8", 8.0), ("G4_45", 45.0), ("GABo_18", 18.0), ("EF32", 32.0), ("CD16", 16.0)];
    for r in table(&a[0]).unwrap() {
        let n = cells.map(|c| r[c.0].trim().parse::<f64>().unwrap() / c.1 >= 0.25);
        let l = if r["label"] == "all8" && n.iter().all(|x| *x) { "trunk" } else if n == [false, true, false, false, false] { "G4_45" } else { continue };
        lab.insert(format!("{}_{}_{}_{}", r["chrom"], r["pos"], r["ref"], r["alt"]), l);
    }
    let rd = |p: &str, key: &[&str], f: &[&str]| -> HashMap<String, Vec<f64>> {
        table(p).unwrap().iter().map(|r| (key.iter().map(|k| r[*k].clone()).collect::<Vec<_>>().join("_"), f.iter().map(|c| r[*c].parse().unwrap()).collect())).collect()
    };
    let c10 = ["af", "nf", "ar", "nr", "opp", "same", "agree", "au", "nu"];
    let names = ["ONT", "UL", "HiFi"];
    let snv: Vec<_> = a[1..].iter().map(|p| rd(&format!("{p}.snv.tsv"), &["mutation_id"], &c10)).collect();
    let germ: Vec<_> = a[1..].iter().map(|p| rd(&format!("{p}.germ.tsv"), &["chr", "pos", "hp", "carries"], &c10[..4])).collect();
    for (i, d) in snv.iter().enumerate() {
        let s = |k: usize| d.values().map(|v| v[k]).sum::<f64>();
        println!("{}: reads on the SNV haplotype {:.0}, same-molecule pairs opposite strand {:.0}, same strand {:.0}, agreeing {:.0}, molecules {:.0}", names[i], s(1) + s(3), s(4), s(5), s(6), s(8));
    }
    for g in ["G4_45", "trunk", "het_ALT", "het_REF"] {
        let (src, min) = if g.starts_with("het") { (&germ, 6.0) } else { (&snv, 6.0) };
        let mut keys: Vec<&String> = src[0].keys().filter(|k| if let Some(x) = g.strip_prefix("het_") { k.ends_with(x) } else { lab.get(*k) == Some(&g) }).collect();
        keys.retain(|k| src.iter().all(|d| d.get(*k).is_some_and(|v| v[1] >= min && v[3] >= min)));
        keys.sort();
        // het 太多時留一法太慢：每 k 個取一個
        let step = keys.len() / 3000 + 1;
        let keys: Vec<&String> = keys.into_iter().step_by(step).collect();
        println!("== {g}: {} sites", keys.len());
        if keys.len() < 10 {
            continue;
        }
        let get = |d: usize| -> Vec<S> { keys.iter().map(|k| [0, 1, 2, 3].map(|i| src[d][*k][i])).collect() };
        let v: Vec<Vec<S>> = (0..3).map(get).collect();
        let n = keys.len();
        let f = |d: usize| v[d].iter().map(|x| (x[0], x[1])).collect::<Vec<_>>();
        let r = |d: usize| v[d].iter().map(|x| (x[2], x[3])).collect::<Vec<_>>();
        let b = |d: usize| v[d].iter().map(|x| (x[0] + x[2], x[1] + x[3])).collect::<Vec<_>>();
        for d in 0..3 {
            let (x, y, z) = (f(d), r(d), b(d));
            let p = z.iter().map(|q| q.0 / q.1).sum::<f64>() / n as f64;
            let depth = z.iter().map(|q| q.1).sum::<f64>() / n as f64;
            println!(" {} mean {p:.4} depth {depth:.0}  p(1-p) {:.4}", names[d], p * (1.0 - p));
            show("excess variance, both strands", jack(n, |s| var(&z, s)));
            show("excess variance, forward     ", jack(n, |s| var(&x, s)));
            show("excess variance, reverse     ", jack(n, |s| var(&y, s)));
            show("covariance forward x reverse ", jack(n, |s| cov(&x, &y, s)));
        }
        for (d, e) in [(0, 1), (0, 2), (1, 2)] {
            show(&format!("covariance {} x {}", names[d], names[e]), jack(n, |s| cov(&b(d), &b(e), s)));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn by_hand() {
        // 比例 0.5、1.0；x(x-1)/(n(n-1)) = 2/12、1；平均 7/12，扣 0.5×1.0
        assert!((var(&[(2.0, 4.0), (4.0, 4.0)], None) - (7.0 / 12.0 - 0.5)).abs() < 1e-12);
        assert!((cov(&[(1.0, 2.0), (2.0, 2.0)], &[(0.0, 2.0), (2.0, 2.0)], None) - 0.25).abs() < 1e-12);
    }
}
