//! 單倍型深度比的實際精密度：每株、每條 HP，用 CBS 片段切 50 kb 格，看大片段之間與片段內的散布。
use exp::*;
use std::collections::HashMap;
const R: &str = "/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted";
fn med(v: &mut Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
}
fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
fn sd(v: &[f64]) -> f64 {
    let m = mean(v);
    (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
}
fn main() {
    println!("sample\thap\tsegs>=20Mb_at_one_copy\tmad_sd_between_segs\tmedian_block_se\tmedian_abs_half_diff\tvalues");
    for s in ["COLO829", "H1437", "H2009", "H209", "H2126", "HCC1937", "HCC1954", "HG008"] {
        for h in ["hap1", "hap2"] {
            let p = format!("{R}/{s}/copynumber/{s}.{h}");
            let bins = table(&format!("{p}.copynumber.txt")).unwrap();
            let segs = table(&format!("{p}.cbs.split.txt")).unwrap();
            let mut by: HashMap<String, Vec<(f64, f64)>> = HashMap::new();
            for b in &bins {
                let (t, n): (f64, f64) = (b["tumor_depth"].parse().unwrap_or(0.0), b["normal_depth"].parse().unwrap_or(0.0));
                by.entry(b["chrom"].trim_start_matches("chr").to_string()).or_default().push((b["index"].parse().unwrap(), if n > 5e5 { t / n } else { f64::NAN }));
            }
            // 片段 ≥ 400 格（20 Mb）：以 1 Mb 區塊的中位數，再取平均
            let mut out: Vec<(f64, f64, f64, f64, String)> = vec![];
            for g in &segs {
                let (a, b): (f64, f64) = (g["start_index"].parse().unwrap(), g["end_index"].parse().unwrap());
                let c = if g["chrom"] == "23" { "X".to_string() } else { g["chrom"].clone() };
                let Some(v) = by.get(&c) else { continue };
                let x: Vec<f64> = v.iter().filter(|q| q.0 >= a && q.0 <= b && q.1.is_finite()).map(|q| q.1).collect();
                if x.len() < 400 {
                    continue;
                }
                let bl: Vec<f64> = x.chunks(20).filter(|c| c.len() == 20).map(|c| med(&mut c.to_vec())).collect();
                let m = med(&mut bl.clone());
                let good: Vec<f64> = bl.iter().copied().filter(|y| (y - m).abs() < 0.3 * m).collect();
                if good.len() < 10 {
                    continue;
                }
                let (l, r) = good.split_at(good.len() / 2);
                out.push((mean(&good), sd(&good) / (good.len() as f64).sqrt(), (mean(l) - mean(r)).abs(), g["copynumber"].parse().unwrap(), format!("{}:idx{:.0}-{:.0}", g["chrom"], a, b)));
            }
            let one: Vec<&(f64, f64, f64, f64, String)> = out.iter().filter(|x| x.3 > 0.8 && x.3 < 1.25).collect();
            if one.len() < 4 {
                println!("{s}\t{h}\t{}\t-", one.len());
                continue;
            }
            let m = med(&mut one.iter().map(|x| x.0).collect());
            let dev = 1.4826 * med(&mut one.iter().map(|x| (x.0 / m - 1.0).abs()).collect());
            let se = med(&mut one.iter().map(|x| x.1 / m).collect());
            let hd = med(&mut one.iter().map(|x| x.2 / m).collect());
            let mut vals: Vec<f64> = one.iter().map(|x| x.0 / m).collect();
            vals.sort_by(f64::total_cmp);
            println!("{s}\t{h}\t{}\t{dev:.4}\t{se:.4}\t{hd:.4}\t{}", one.len(), vals.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(" "));
            for x in out.iter().filter(|x| x.0 / m > 0.1 && x.0 / m < 0.85) {
                println!("  partial\t{s}\t{h}\t{}\tratio {:.4}\tse {:.4}\thalf_diff {:.4}", x.4, x.0 / m, x.1 / m, x.2 / m);
            }
        }
    }
}
