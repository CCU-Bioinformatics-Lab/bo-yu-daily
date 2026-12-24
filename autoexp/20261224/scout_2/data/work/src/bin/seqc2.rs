use scout2data::*;
use std::collections::BTreeMap;
fn untag(dl: f64, dr: f64, l: f64) -> f64 { ((dl.min(l) - (l - dr).max(0.0)).max(0.0)) / l }
fn main() {
    let b = "/big8_disk/boyu114/benchmark_data/SEQC2";
    // het germline SNV positions + AF
    let mut het: BTreeMap<String, Vec<(u32, f64, f64, bool)>> = BTreeMap::new(); // pos, af, dp, is_snv
    lines(&format!("{b}/release_v1.0/HCC1395BL_highConfident_germline_variants.txt.gz"), |l| {
        if l.starts_with('#') { return; }
        let f: Vec<&str> = l.split('\t').collect();
        if f[9] != "0/1" { return; }
        let mut af = 0.0; let mut dp = 0.0; let mut p = 0.0;
        for kv in f[7].split(';') { let (k, v) = kv.split_once('=').unwrap(); let v: f64 = v.parse().unwrap_or(f64::NAN);
            match k { "Median_AF" => af = v, "Avg_DP" => dp = v, _ => p = v } }
        if p < 1.0 || !af.is_finite() || !dp.is_finite() { return; }
        het.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), af, dp, f[3].len() == 1 && f[4].len() == 1));
    });
    for v in het.values_mut() { v.sort_by_key(|x| x.0); }
    // (1) taggable fraction at somatic SNVs
    let mut som: BTreeMap<String, Vec<u32>> = BTreeMap::new();
    lines(&format!("{b}/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"), |l| {
        if l.starts_with('#') { return; }
        let mut f = l.split('\t'); let c = f.next().unwrap(); let p = f.next().unwrap().parse().unwrap();
        som.entry(c.into()).or_default().push(p);
    });
    let auto: Vec<String> = (1..=22).map(|i| format!("chr{i}")).collect();
    let mut d = vec![]; // (dl, dr)
    let (mut nh, mut span) = (0u64, 0u64);
    for c in &auto {
        let hs: Vec<u32> = het[c].iter().filter(|x| x.3).map(|x| x.0).collect();
        nh += hs.len() as u64; span += (hs[hs.len() - 1] - hs[0]) as u64;
        for &p in &som[c] {
            let i = hs.partition_point(|&x| x < p); let j = hs.partition_point(|&x| x <= p);
            let dl = if i == 0 { 1e9 } else { (p - hs[i - 1]) as f64 };
            let dr = if j >= hs.len() { 1e9 } else { (hs[j] - p) as f64 };
            d.push((dl, dr));
        }
    }
    let lam = nh as f64 / span as f64;
    println!("## 1 phasable reads at somatic SNVs: n_sSNV={} het_SNV={} mean_spacing_bp={:.0}", d.len(), nh, 1.0 / lam);
    println!("read_len\tmean_untagged\tpoisson_untagged\tfrac_SNV_untagged>=50%\tfrac_SNV_untagged_100%");
    for l in [10e3, 15e3, 20e3, 30e3, 50e3, 100e3, 200e3] {
        let u: Vec<f64> = d.iter().map(|&(a, b)| untag(a, b, l)).collect();
        let n = u.len() as f64;
        println!("{}\t{:.4}\t{:.2e}\t{:.4}\t{:.4}", l, mean(&u), (-lam * l).exp(),
            u.iter().filter(|&&x| x >= 0.5).count() as f64 / n, u.iter().filter(|&&x| x >= 0.9999).count() as f64 / n);
    }
    // clustering of the untaggable SNVs: gaps between consecutive hets longer than L
    println!("gap_len\tn_gaps\tgenome_frac_in_gaps\tsSNV_in_gaps");
    for l in [15e3, 50e3, 100e3, 500e3] {
        let (mut n, mut bp) = (0u64, 0f64);
        for c in &auto { let hs: Vec<u32> = het[c].iter().filter(|x| x.3).map(|x| x.0).collect();
            for w in hs.windows(2) { let g = (w[1] - w[0]) as f64; if g > l { n += 1; bp += g; } } }
        println!("{}\t{}\t{:.4}\t{}", l, n, bp / span as f64, d.iter().filter(|x| x.0 + x.1 > l).count());
    }
    // (2) per-site allele-fraction bias at het sites
    println!("## 2 het Median_AF spread (called_prob=1, autosomes)");
    println!("set\tn\tmean_AF\tSD\trobustSD(p16-p84)\tfrac|AF-0.5|>0.05\tfrac>0.10");
    let mut show = |name: &str, sel: &dyn Fn(usize, &Vec<(u32, f64, f64, bool)>) -> bool| {
        let mut v = vec![];
        for c in &auto { let h = &het[c]; for i in 0..h.len() { if sel(i, h) { v.push(h[i].1); } } }
        if v.len() < 100 { return; }
        let (m, s) = (mean(&v), var(&v).sqrt()); let n = v.len() as f64;
        let f5 = v.iter().filter(|x| (**x - 0.5).abs() > 0.0501).count() as f64 / n;
        let f10 = v.iter().filter(|x| (**x - 0.5).abs() > 0.1001).count() as f64 / n;
        let r = (quant(&mut v, 0.84) - quant(&mut v, 0.16)) / 2.0;
        println!("{name}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}", v.len(), m, s, r, f5, f10);
    };
    let near = |i: usize, h: &Vec<(u32, f64, f64, bool)>, d: u32| -> usize {
        let p = h[i].0; let mut k = 0;
        let mut j = i; while j > 0 && p - h[j - 1].0 <= d { j -= 1; k += 1; }
        let mut j = i; while j + 1 < h.len() && h[j + 1].0 - p <= d { j += 1; k += 1; }
        k };
    show("SNV_all", &|i, h| h[i].3);
    show("indel_all", &|i, h| !h[i].3);
    for (a, b) in [(20., 35.), (35., 45.), (45., 55.), (55., 70.), (70., 1e9)] { show(&format!("SNV_DP{a}-{b}"), &|i, h| h[i].3 && h[i].2 >= a && h[i].2 < b); }
    show("SNV_0_het_within150", &|i, h| h[i].3 && near(i, h, 150) == 0);
    show("SNV_1_het_within150", &|i, h| h[i].3 && near(i, h, 150) == 1);
    show("SNV_>=3_het_within150", &|i, h| h[i].3 && near(i, h, 150) >= 3);
}
