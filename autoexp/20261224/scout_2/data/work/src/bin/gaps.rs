use scout2data::*;
use std::collections::BTreeMap;
fn main() {
    let b = "/big8_disk/boyu114/benchmark_data/SEQC2";
    let mut g: BTreeMap<String, (Vec<u32>, Vec<u32>)> = BTreeMap::new();
    lines(&format!("{b}/release_v1.0/HCC1395BL_highConfident_germline_variants.txt.gz"), |l| {
        if l.starts_with('#') { return; }
        let f: Vec<&str> = l.split('\t').collect(); if f[3].len() != 1 || f[4].len() != 1 { return; }
        let e = g.entry(f[0].into()).or_default(); let p = f[1].parse().unwrap();
        match f[9] { "0/1" => e.0.push(p), "1/1" => e.1.push(p), _ => {} } });
    let mut s: BTreeMap<String, Vec<u32>> = BTreeMap::new();
    lines(&format!("{b}/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"), |l| { if l.starts_with('#') { return; }
        let mut f = l.split('\t'); let c = f.next().unwrap(); s.entry(c.into()).or_default().push(f.next().unwrap().parse().unwrap()); });
    println!("## homozygous-ALT SNV density inside het-free gaps that hold >=1 somatic SNV (callable check)");
    println!("gap_range\tn_gaps\tMb\tsSNV\thomALT_per_Mb\tsSNV_per_Mb");
    let (mut hh, mut bp) = (0f64, 0f64);
    for (c, (h, o)) in &mut g { h.sort(); o.sort(); if c == "chrX" || c == "chrM" { continue; } hh += o.len() as f64; bp += (h[h.len() - 1] - h[0]) as f64 / 1e6; }
    for (a, z) in [(0u32, 15_000u32), (15_000, 50_000), (50_000, 200_000), (200_000, 5_000_000)] {
        let (mut n, mut mb, mut k, mut o) = (0, 0f64, 0f64, 0f64);
        for i in 1..=22 { let c = format!("chr{i}"); let (h, ho) = &g[&c]; let sv = &s[&c];
            for w in h.windows(2) { let d = w[1] - w[0]; if d <= a || d > z { continue; }
                let q = sv.partition_point(|&x| x < w[1]) - sv.partition_point(|&x| x <= w[0]); if q == 0 { continue; }
                n += 1; mb += d as f64 / 1e6; k += q as f64; o += (ho.partition_point(|&x| x < w[1]) - ho.partition_point(|&x| x <= w[0])) as f64; } }
        println!("{a}-{z}\t{n}\t{mb:.1}\t{k}\t{:.0}\t{:.1}", o / mb, k / mb); }
    println!("genome mean homALT per Mb = {:.0}", hh / bp);
}
