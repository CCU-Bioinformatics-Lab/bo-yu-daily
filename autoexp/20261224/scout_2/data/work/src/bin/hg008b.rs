use scout2data::*;
use std::collections::{BTreeMap, HashMap};
struct S { chr: String, hap: usize, vaf: f64, dp: f64, mask: u8, cn: f64, seg: usize, other: f64 }
fn main() {
    let p = "/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/HG008";
    let g = "/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones";
    let cl = [("20240718p14", "2D6", "p15plus12"), ("20240718p14", "2E6", "p15plus11"), ("20240718p14", "3E4", "p15plus7"),
        ("20240805p19", "SC6", "p20plus15"), ("20240805p19", "SC9", "p20plus13"), ("20240805p19", "SC14", "p20plus13"), ("20240805p19", "SC24", "p20plus8"), ("20240805p19", "SC28", "p20plus7")];
    let mut m: HashMap<(String, u32), u8> = HashMap::new();
    for (i, (a, c, q)) in cl.iter().enumerate() {
        let f = format!("{g}/{a}/{c}/{q}/analysis/GRCh38/BCM_Revio_HG008T-{c}_20260313/HG008-T-{c}_vs_HG008-N-P/small_variants/HG008T-{c}.deepsomatic.vcf.gz");
        lines(&f, |l| { if l.starts_with('#') { return; } let v: Vec<&str> = l.splitn(8, '\t').collect();
            if v[6] == "PASS" && v[3].len() == 1 && v[4].len() == 1 { *m.entry((v[0].into(), v[1].parse().unwrap())).or_insert(0) |= 1 << i; } });
    }
    // contig -> (cstart,cend,strand,chr,rstart)
    let mut rt: Vec<HashMap<String, Vec<(f64, f64, bool, String, f64)>>> = vec![];
    let mut segs: Vec<Vec<(String, f64, f64, f64, f64)>> = vec![];
    for h in 1..=2 {
        let mut r: HashMap<String, Vec<_>> = HashMap::new();
        lines(&format!("{p}/ref_table/HG008N.hap{h}.ref.table"), |l| { let f: Vec<&str> = l.split('\t').collect();
            r.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), f[2].parse().unwrap(), f[3] == "+", f[4].to_string(), f[5].parse().unwrap())); });
        rt.push(r);
        let mut s = vec![];
        lines(&format!("{p}/copynumber/HG008.hap{h}.cbs.split.txt"), |l| { let f: Vec<&str> = l.split('\t').collect(); if f[0] == "sample" { return; }
            s.push((format!("chr{}", f[1]), f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap(), f[5].parse().unwrap())); });
        segs.push(s);
    }
    let find = |h: usize, c: &str, x: f64| segs[h].iter().position(|s| s.0 == c && x >= s.1 && x <= s.2 + 1.0);
    let mut v: Vec<S> = vec![]; let (mut tot, mut off0, mut off1, mut noseg, mut far) = (0, 0, 0, 0, 0);
    lines(&format!("{p}/point_mutation/HG008.deepsomatic.snv.annotated_checked_gnomad.txt"), |l| {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == "Contig" || f[7] != "Match" || f[10] != "Match" || f[27] != "False" || f[28] != "-" || f[29] != "False" { return; }
        let h = match f[18] { "haplotype1" => 0, "haplotype2" => 1, _ => return };
        tot += 1;
        let gp: u32 = f[6].parse().unwrap();
        let a = m.get(&(f[5].to_string(), gp)); let b = m.get(&(f[5].to_string(), gp + 1));
        if a.is_some() { off0 += 1; } if b.is_some() { off1 += 1; }
        let mask = *a.or(b).unwrap_or(&0);
        let pos: f64 = f[1].parse().unwrap();
        let Some(r) = rt[h].get(f[0]).and_then(|r| r.iter().find(|r| pos >= r.0 && pos <= r.1)) else { noseg += 1; return };
        let x = (r.4 + if r.2 { pos - r.0 } else { r.1 - pos }) / 50e3;
        let cp: f64 = f[9].parse().unwrap(); if (cp / 50e3 - x).abs() > 40.0 { far += 1; }
        let Some(s) = find(h, &r.3, x) else { noseg += 1; return };
        let other = find(1 - h, &r.3, cp / 50e3).map_or(f64::NAN, |i| segs[1 - h][i].4);
        v.push(S { chr: r.3.clone(), hap: h, vaf: f[13].parse().unwrap(), dp: f[14].parse().unwrap(), mask, cn: segs[h][s].4, seg: s, other });
    });
    println!("filtered={tot} in_clone_vcf(offset0)={off0} (offset1)={off1} no_segment={noseg} index_vs_chm13_off>2Mb={far} used={}", v.len());
    let ones: Vec<&S> = v.iter().filter(|s| s.cn > 0.8 && s.cn < 1.3).collect();
    let desc = |name: &str, x: &[&S]| {
        if x.len() < 15 { return; }
        let a: Vec<f64> = x.iter().map(|s| s.vaf).collect(); let mu = mean(&a);
        let bin = mean(&x.iter().map(|s| mu * (1.0 - mu) / s.dp).collect::<Vec<_>>());
        let mut b = a.clone(); let (q1, q2, q3) = (quant(&mut b, 0.1), quant(&mut b, 0.5), quant(&mut b, 0.9));
        println!("{name}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.4}\t{:.4}\t{:.1}\t{:.0}", x.len(), mu, q2, q3 - q1, var(&a).sqrt(), bin.sqrt(), var(&a) / bin, mean(&x.iter().map(|s| s.dp).collect::<Vec<_>>()));
    };
    extra(&v);
    println!("## A one-copy haplotypes (0.8<CN<1.3): on-haplotype VAF by clone pattern (bits 2D6,2E6,3E4|SC6,SC9,SC14,SC24,SC28)");
    println!("pattern\tn\tmeanVAF\tmedian\tp10-p90\tSD\tbinomSD\tvar_ratio\tdepth");
    let mut pat: BTreeMap<u8, Vec<&S>> = BTreeMap::new(); for s in &ones { pat.entry(s.mask).or_default().push(s); }
    let mut ps: Vec<_> = pat.iter().collect(); ps.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
    for (k, x) in ps.iter().take(14) { let b: String = (0..8).map(|i| { let c = if *k >> i & 1 == 1 { '1' } else { '0' }; if i == 3 { format!("|{c}") } else { c.to_string() } }).collect(); desc(&b, x); }
    println!("## B haplotype segments lost in only some cells (CN 0.2-0.8, >=30 bins)");
    println!("chrom\thap\tbins\tCN\totherCN\tn_SNV\tn_VAF>=0.9\tof_which_share8\tshare_hist0..8_for_VAF>=0.9\tn_VAF<0.9\tbulkVAF_of_truncal");
    for h in 0..2 { for (i, s) in segs[h].iter().enumerate() { if s.4 < 0.2 || s.4 > 0.8 || s.3 < 30.0 { continue; }
        let x: Vec<&S> = v.iter().filter(|t| t.hap == h && t.seg == i).collect();
        let t: Vec<&&S> = x.iter().filter(|t| t.vaf >= 0.9).collect(); let mut hist = [0; 9]; for q in &t { hist[q.mask.count_ones() as usize] += 1; }
        let o: Vec<f64> = x.iter().map(|q| q.other).filter(|q| q.is_finite()).collect(); let o = if o.is_empty() { f64::NAN } else { mean(&o) };
        println!("{}\thap{}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{:?}\t{}\t{:.3}", s.0, h + 1, s.3, s.4, o, x.len(), t.len(), hist[8], hist, x.len() - t.len(), s.4 / (s.4 + o)); } }
    let tr = v.iter().filter(|s| s.vaf >= 0.9).count(); let sl = v.iter().filter(|s| s.vaf >= 0.9 && s.cn >= 0.2 && s.cn <= 0.8).count();
    println!("on-hap VAF>=0.9: {tr}; of these on a partly lost haplotype: {sl} ({:.3})", sl as f64 / tr as f64);
    println!("## C per-chrom/hap patterns on partly lost haplotypes");
    let mut c: BTreeMap<(String, usize, u8), usize> = BTreeMap::new();
    for s in v.iter().filter(|s| s.cn >= 0.2 && s.cn <= 0.8 && s.vaf >= 0.9) { *c.entry((s.chr.clone(), s.hap + 1, s.mask)).or_insert(0) += 1; }
    for ((a, b, k), n) in c { if n >= 5 { println!("{a}\thap{b}\t{}\t{n}", (0..8).map(|i| if k >> i & 1 == 1 { '1' } else { '0' }).collect::<String>()); } }
}
fn extra(v: &[S]) {
    let lost = |s: &S| (s.chr == "chr10" && s.hap == 0 && s.cn > 0.4 && s.cn < 0.65) || (s.chr == "chr2" && s.hap == 1 && s.cn > 0.4 && s.cn < 0.65);
    let part = |s: &S| (s.chr == "chr10" && s.hap == 1) || (s.chr == "chr2" && s.hap == 0);
    println!("## D on-hap VAF histogram (bin 0.05), groups x shared count class");
    let groups: [(&str, Box<dyn Fn(&S) -> bool>); 3] = [("one-copy, not chr2/chr10", Box::new(|s: &S| s.cn > 0.8 && s.cn < 1.3 && s.chr != "chr2" && s.chr != "chr10")),
        ("partly lost chr10h1+chr2h2", Box::new(lost)), ("partner chr10h2+chr2h1", Box::new(part))];
    for (g, sel) in &groups { for (c, f) in [("shared8", (|k| k == 8) as fn(u32) -> bool), ("shared1-7", |k| k > 0 && k < 8), ("shared0", |k| k == 0)] {
        let mut h = [0usize; 21]; let mut n = 0;
        for s in v.iter().filter(|s| sel(s) && f(s.mask.count_ones())) { h[(s.vaf * 20.0 + 1e-9) as usize] += 1; n += 1; }
        println!("{g}\t{c}\tn={n}\t{h:?}"); } }
    // are the mid-VAF shared-by-8 SNVs clustered on few chromosomes?
    println!("## E mid VAF (0.3-0.7) one-copy SNVs per chrom/hap, shared8 | shared0, with total one-copy SNVs and their mean depth");
    let mut m: BTreeMap<(String, usize), [f64; 5]> = BTreeMap::new();
    for s in v.iter().filter(|s| s.cn > 0.8 && s.cn < 1.3) { let e = m.entry((s.chr.clone(), s.hap + 1)).or_insert([0.0; 5]); e[2] += 1.0;
        if s.vaf > 0.3 && s.vaf < 0.7 { e[3] += s.dp; e[4] += 1.0; if s.mask == 255 { e[0] += 1.0 } else if s.mask == 0 { e[1] += 1.0 } } }
    for (k, e) in m { if e[4] >= 5.0 { println!("{}\thap{}\t{}\t{}\t{}\t{:.0}", k.0, k.1, e[0], e[1], e[2], e[3] / e[4]); } }
    let (mut n, mut lo) = (0, 0); for s in v.iter().filter(|s| s.cn > 0.8 && s.cn < 1.3 && s.mask == 255) { n += 1; if s.vaf < 0.8 { lo += 1; } }
    println!("shared8 one-copy: {n}, VAF<0.8: {lo}");
    let t: Vec<&S> = v.iter().filter(|s| s.cn > 0.8 && s.cn < 1.3 && s.mask == 255 && s.vaf >= 0.8).collect();
    let a: Vec<f64> = t.iter().map(|s| s.vaf).collect(); let mu = mean(&a); let b = mean(&t.iter().map(|s| mu * (1.0 - mu) / s.dp).collect::<Vec<_>>());
    println!("trunk core (VAF>=0.8): n={} mean={:.4} SD={:.4} binomSD={:.4}", a.len(), mu, var(&a).sqrt(), b.sqrt());
}
