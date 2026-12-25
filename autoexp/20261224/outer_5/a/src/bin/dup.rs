//! dup <site_groups.tsv> <hifi.snv.tsv> <前綴.snv.tsv> …
//! 同一分子被讀兩次：成對 read 的一致率（和兩條獨立 read 的期望比）；子群 SNV 的卡方／自由度，去重前後。
use exp::*;
use std::collections::{HashMap, HashSet};

fn chi(v: &[(f64, f64)], skip: usize) -> f64 {
    let w = || v.iter().enumerate().filter(|x| x.0 != skip).map(|x| x.1);
    let (a, n) = w().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
    let p = a / n;
    w().map(|x| (x.0 - x.1 * p).powi(2) / (x.1 * p * (1.0 - p))).sum::<f64>() / (w().count() as f64 - 1.0)
}
fn se(j: &[f64]) -> f64 {
    let m = j.iter().sum::<f64>() / j.len() as f64;
    (j.iter().map(|x| (x - m).powi(2)).sum::<f64>() * (j.len() - 1) as f64 / j.len() as f64).sqrt()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let cells = [("H8", 8.0), ("G4_45", 45.0), ("GABo_18", 18.0), ("EF32", 32.0), ("CD16", 16.0)];
    let g4: HashSet<String> = table(&a[0]).unwrap().iter().filter(|r| cells.map(|c| r[c.0].trim().parse::<f64>().unwrap() / c.1 >= 0.25) == [false, true, false, false, false]).map(|r| format!("{}_{}_{}_{}", r["chrom"], r["pos"], r["ref"], r["alt"])).collect();
    let rd = |p: &str| -> HashMap<String, Vec<f64>> { table(p).unwrap().iter().map(|r| (r["mutation_id"].clone(), ["af", "nf", "ar", "nr", "opp", "same", "agree", "au", "nu"].iter().map(|c| r[*c].parse().unwrap()).collect())).collect() };
    let hifi = rd(&a[1]);
    for f in &a[2..] {
        let d = rd(f);
        let s = |k: usize| d.values().map(|v| v[k]).sum::<f64>();
        println!("{}\treads {:.0}\tpairs opposite strand {:.0}\tsame strand {:.0}\tmolecules {:.0}\tread variance factor 1+2*pairs/reads {:.3}", f.rsplit('/').next().unwrap(), s(1) + s(3), s(4), s(5), s(8), 1.0 + 2.0 * (s(4) + s(5)) / (s(1) + s(3)));
        // 突變比例由 HiFi 決定（獨立的 read）
        for (lo, hi) in [(0.1, 0.35), (0.35, 0.65), (0.65, 0.85)] {
            let (mut pairs, mut agree, mut want, mut var, mut n) = (0.0, 0.0, 0.0, 0.0, 0);
            for (k, v) in &d {
                let Some(h) = hifi.get(k) else { continue };
                let t = h[1] + h[3];
                if t < 20.0 { continue }
                let p = (h[0] + h[2]) / t;
                if p < lo || p >= hi || v[4] + v[5] == 0.0 { continue }
                // E[1 - 2p(1-p)] 的不偏估計
                let e = 1.0 - 2.0 * p * (1.0 - p) * t / (t - 1.0);
                pairs += v[4] + v[5];
                agree += v[6];
                want += e * (v[4] + v[5]);
                var += e * (1.0 - e) * (v[4] + v[5]);
                n += 1;
            }
            println!("  HiFi VAF {lo}-{hi}\tSNVs {n}\tpairs {pairs:.0}\tagree {agree:.0} ({:.3})\texpected if independent {want:.0} ± {:.0} ({:.3})", agree / pairs, var.sqrt(), want / pairs);
        }
        let v: Vec<&Vec<f64>> = d.iter().filter(|x| g4.contains(x.0) && x.1[1] + x.1[3] >= 10.0).map(|x| x.1).collect();
        let raw: Vec<(f64, f64)> = v.iter().map(|x| (x[0] + x[2], x[1] + x[3])).collect();
        let uni: Vec<(f64, f64)> = v.iter().map(|x| (x[7], x[8])).collect();
        let all = usize::MAX;
        let (jr, ju): (Vec<f64>, Vec<f64>) = (0..v.len()).map(|i| (chi(&raw, i), chi(&uni, i))).unzip();
        let jd: Vec<f64> = jr.iter().zip(&ju).map(|x| x.0 - x.1).collect();
        println!("  G4_45 {} SNVs\tchi2/df all reads {:.2} ± {:.2}\tone read per molecule {:.2} ± {:.2}\tdifference {:.2} ± {:.2}", v.len(), chi(&raw, all), se(&jr), chi(&uni, all), se(&ju), chi(&raw, all) - chi(&uni, all), se(&jd));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn chi_by_hand() {
        assert!((super::chi(&[(4.0, 10.0), (6.0, 10.0)], usize::MAX) - 0.8).abs() < 1e-12);
    }
}
