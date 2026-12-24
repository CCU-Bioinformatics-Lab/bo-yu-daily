//! disp <site_groups.tsv> <HG008 資料夾> …
//! 真實 read 在同一條 HP 內的突變比例，是不是比二項分布散：只取「單細胞裡只出現在某一群細胞」的 SNV（同一群的比例應該相同），
//! 算 Pearson 卡方／自由度（1 = 二項）與換算的 rho。單細胞只用來挑位點，不進方法。
use exp::*;
use std::collections::HashMap;

const CELLS: [(&str, f64); 5] = [("H8", 8.0), ("G4_45", 45.0), ("GABo_18", 18.0), ("EF32", 32.0), ("CD16", 16.0)];

/// (突變, 總數) → (合併比例, 卡方／自由度, rho 的動差估計)
fn spread(v: &[(f64, f64)]) -> (f64, f64, f64) {
    let (a, n) = v.iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
    let p = a / n;
    let chi: f64 = v.iter().map(|x| (x.0 - x.1 * p).powi(2) / (x.1 * p * (1.0 - p))).sum();
    let f = v.len() as f64 - 1.0;
    // E[卡方] ≈ 自由度 × (1 + rho × (加權平均深度 − 1))
    let deep = v.iter().map(|x| x.1).sum::<f64>() / v.len() as f64;
    (p, chi / f, (chi / f - 1.0) / (deep - 1.0))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let site: HashMap<String, [f64; 5]> = table(&a[0]).unwrap().into_iter().map(|r| (format!("{}_{}_{}_{}", r["chrom"], r["pos"], r["ref"], r["alt"]), CELLS.map(|(c, _)| r[c].trim().parse().unwrap()))).collect();
    println!("data\tcells\tSNVs\tmean depth\tVAF\tchi2/df\tjackknife SE\trho\twithout |z|>3");
    for d in &a[1..] {
        let rows = table(&format!("{d}/in/data_hp.tsv")).unwrap();
        for (g, (name, all)) in CELLS.iter().enumerate() {
            let mut v = vec![];
            for r in &rows {
                let Some(n) = site.get(&r["mutation_id"]) else { continue };
                // 和 hgcells 相同的規則：≥ 1/4 的細胞看得到才算「有」，而且只有這一群有
                if n[g] < all / 4.0 || (0..5).any(|i| i != g && n[i] >= CELLS[i].1 / 4.0) || r["snv_hp"] == "NA" {
                    continue;
                }
                let h = r["snv_hp"].to_lowercase();
                let num = |c: &str| r[&format!("{c}_{h}")].parse::<f64>().unwrap();
                let (x, y) = (num("alt"), num("ref"));
                if x + y >= 10.0 {
                    v.push((x, x + y));
                }
            }
            if v.len() < 8 {
                continue;
            }
            let (p, c, rho) = spread(&v);
            let j: Vec<f64> = (0..v.len()).map(|i| spread(&v.iter().enumerate().filter(|x| x.0 != i).map(|x| *x.1).collect::<Vec<_>>()).1).collect();
            let m = j.iter().sum::<f64>() / j.len() as f64;
            let se = (j.iter().map(|x| (x - m).powi(2)).sum::<f64>() * (j.len() - 1) as f64 / j.len() as f64).sqrt();
            let core: Vec<(f64, f64)> = v.iter().filter(|x| ((x.0 - x.1 * p) / (x.1 * p * (1.0 - p)).sqrt()).abs() <= 3.0).copied().collect();
            println!("{}\t{name}\t{}\t{:.0}\t{p:.3}\t{c:.2}\t{se:.2}\t{rho:.4}\t{:.2} ({} SNVs)", d.rsplit('/').next().unwrap(), v.len(), v.iter().map(|x| x.1).sum::<f64>() / v.len() as f64, spread(&core).1, core.len());
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn spread_by_hand() {
        // 兩個 SNV：4/10、6/10，p = 0.5；卡方 = 2 × 1/2.5 = 0.8，自由度 1
        let (p, c, rho) = super::spread(&[(4.0, 10.0), (6.0, 10.0)]);
        assert!((p - 0.5).abs() < 1e-12 && (c - 0.8).abs() < 1e-12 && (rho + 0.2 / 9.0).abs() < 1e-12);
    }
}
