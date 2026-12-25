// HG002 (true diploid, 1+1): real ONT allele counts at sites whose genotype and phase are known from the assembly.
use std::collections::HashMap;
use std::fs;

fn rd(p: &str) -> Vec<Vec<String>> {
    fs::read_to_string(p).unwrap().lines().map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect()
}
fn ms(v: &[f64]) -> (f64, f64) {
    let m = v.iter().sum::<f64>() / v.len() as f64;
    (m, v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() as f64 - 1.0))
}
fn q(v: &mut Vec<f64>, p: f64) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[((v.len() - 1) as f64 * p) as usize]
}

struct S { pos: i64, refc: f64, altc: f64, dp: f64, truth: &'static str, ps: Option<i64>, ont_hp1_alt: bool }

fn main() {
    // base-weighted read length distribution from SAMPLE.stats.json ("Yield (reads >=Nbp)")
    let js = fs::read_to_string("/big8_disk/boyu114/benchmark_data/T2T_Q100/ONT_giab_2025.01/sup/PAW70337/SAMPLE.stats.json").unwrap();
    let a = js.find("\"Yield (reads >=Nbp)\": {").unwrap() + 24;
    let b = a + js[a..].find('}').unwrap();
    let mut y: Vec<(f64, f64)> = js[a..b].split(',').map(|kv| {
        let mut it = kv.split(':');
        (it.next().unwrap().trim().trim_matches('"').parse().unwrap(), it.next().unwrap().trim().parse().unwrap())
    }).collect();
    y.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let tot = y[0].1;
    let mut lens: Vec<(f64, f64)> = vec![]; // (length, share of bases)
    for i in 0..y.len() {
        let hi = if i + 1 < y.len() { y[i + 1] } else { (130000.0, 0.0) };
        lens.push(((y[i].0 + hi.0) / 2.0, (y[i].1 - hi.1) / tot));
    }
    println!("P(read covers the partner | covers one SNV), partner at distance d: ONT length distribution vs fixed 20 kb");
    for d in [1e3, 5e3, 1e4, 1.5e4, 2e4, 3e4, 4e4, 5e4] {
        // among reads covering x (base weighted), fraction also covering x+d = (L-d)+/L
        let p: f64 = lens.iter().map(|(l, w)| w * (l - d).max(0.0) / l).sum();
        println!("  d={:>6}  real {:.3}  fixed20k {:.3}", d, p, (2e4f64 - d).max(0.0) / 2e4);
    }

    let base = ".";
    for c in ["chr20", "chr22"] {
        println!("\n===== {c}");
        let bed: Vec<(i64, i64)> = rd(&format!("{base}/bench_{c}.bed")).iter().map(|r| (r[1].parse().unwrap(), r[2].parse().unwrap())).collect();
        let inb = |p: i64| -> bool { let i = bed.partition_point(|x| x.1 < p); i < bed.len() && bed[i].0 < p };
        let snv = |r: &Vec<String>| r[3].len() == 1 && r[4].len() == 1 && r[4] != "*";
        let mut truth: HashMap<i64, (String, String)> = HashMap::new();
        let mut any_truth: HashMap<i64, ()> = HashMap::new();
        for r in rd(&format!("{base}/truth_{c}.tsv")) {
            let p: i64 = r[1].parse().unwrap();
            any_truth.insert(p, ());
            if !snv(&r) || !inb(p) { continue; }
            let gt = r[8].split(':').next().unwrap().to_string();
            truth.insert(p, (r[4].clone(), gt));
        }
        let mut hets: Vec<i64> = truth.iter().filter(|(_, v)| v.1 == "0|1" || v.1 == "1|0").map(|(k, _)| *k).collect();
        hets.sort();
        let nhom = truth.values().filter(|v| v.1 == "1|1").count();
        let mut ss: Vec<S> = vec![];
        let mut extra: Vec<(i64, f64, f64, f64)> = vec![];
        for r in rd(&format!("{base}/ont_{c}.tsv")) {
            let p: i64 = r[1].parse().unwrap();
            if !snv(&r) || !inb(p) { continue; }
            let keys: Vec<&str> = r[7].split(':').collect();
            let vals: Vec<&str> = r[8].split(':').collect();
            let g = |k: &str| keys.iter().position(|x| *x == k).map(|i| vals[i]);
            let ad: Vec<f64> = g("AD").unwrap().split(',').map(|x| x.parse().unwrap_or(0.0)).collect();
            if ad.len() < 2 { continue; }
            let dp: f64 = g("DP").unwrap().parse().unwrap();
            let gt = g("GT").unwrap();
            match truth.get(&p) {
                Some((alt, tg)) if *alt == r[4] => {
                    let t = match tg.as_str() { "0|1" => "0|1", "1|0" => "1|0", "1|1" => "1|1", _ => continue };
                    ss.push(S { pos: p, refc: ad[0], altc: ad[1], dp, truth: t, ps: g("PS").and_then(|x| x.parse().ok()), ont_hp1_alt: gt == "1|0" });
                }
                Some(_) => {}
                None => { if !any_truth.contains_key(&p) { extra.push((p, ad[0], ad[1], dp)); } }
            }
        }
        let het: Vec<&S> = ss.iter().filter(|s| s.truth != "1|1").collect();
        let hom: Vec<&S> = ss.iter().filter(|s| s.truth == "1|1").collect();
        println!("truth het SNV in benchmark {}  hom {}  | matched ONT het {} hom {}", hets.len(), nhom, het.len(), hom.len());

        // 1. VAF spread at true-0.5 sites against binomial
        let h: Vec<&&S> = het.iter().filter(|s| s.refc + s.altc >= 20.0 && s.dp <= 80.0).collect();
        let v: Vec<f64> = h.iter().map(|s| s.altc / (s.refc + s.altc)).collect();
        let (m, var) = ms(&v);
        let exp = h.iter().map(|s| m * (1.0 - m) / (s.refc + s.altc)).sum::<f64>() / h.len() as f64;
        let hs: f64 = h.iter().map(|s| 1.0 / (s.refc + s.altc)).sum::<f64>() / h.len() as f64;
        let rho = (var / (m * (1.0 - m)) - hs) / (1.0 - hs);
        println!("[1] het VAF: n {} mean {:.4} var {:.5} binomial {:.5} ratio {:.3} beta-binomial rho {:.4}", h.len(), m, var, exp, var / exp, rho);
        let far = h.iter().filter(|s| { let n = s.refc + s.altc; ((s.altc / n - m) / (m * (1.0 - m) / n).sqrt()).abs() > 3.0 }).count();
        println!("    |z|>3: {} = {:.3}% (normal 0.27%)", far, 100.0 * far as f64 / h.len() as f64);

        // 2. per-haplotype depth dispersion (alt side = one haplotype, ref side = the other)
        let mat: Vec<f64> = h.iter().map(|s| if s.truth == "1|0" { s.altc } else { s.refc }).collect();
        let pat: Vec<f64> = h.iter().map(|s| if s.truth == "1|0" { s.refc } else { s.altc }).collect();
        let t: Vec<f64> = h.iter().map(|s| s.refc + s.altc).collect();
        for (nm, x) in [("hap1 depth", &mat), ("hap2 depth", &pat), ("total", &t)] {
            let (m, v) = ms(x);
            println!("[2] {nm}: mean {:.2} var {:.2} var/mean {:.3}", m, v, v / m);
        }
        let hf: Vec<f64> = mat.iter().zip(&t).map(|(a, b)| a / b).collect();
        println!("    hap1 share mean {:.4}", ms(&hf).0);
        // correlation of the hap1 share residual between two het SNVs, by distance
        let bins = [(0i64, 1000i64), (1000, 5000), (5000, 10000), (10000, 20000), (20000, 30000), (30000, 50000), (50000, 100000), (100000, 200000)];
        let mm = ms(&hf);
        let mut acc = vec![(0.0f64, 0usize); bins.len()];
        for i in 0..h.len() {
            for j in i + 1..h.len() {
                let d = h[j].pos - h[i].pos;
                if d >= 200000 { break; }
                let b = bins.iter().position(|x| d >= x.0 && d < x.1).unwrap();
                acc[b].0 += (hf[i] - mm.0) * (hf[j] - mm.0);
                acc[b].1 += 1;
            }
        }
        for (b, a) in bins.iter().zip(&acc) { println!("    hap1-share correlation {:>6}-{:<6} r {:+.3} pairs {}", b.0, b.1, a.0 / a.1 as f64 / mm.1, a.1); }

        // 3. true-1.0 sites: reads that do not show the alt
        let hm: Vec<&&S> = hom.iter().filter(|s| s.refc + s.altc >= 20.0 && s.dp <= 80.0).collect();
        let (sr, sa, sd) = hm.iter().fold((0.0, 0.0, 0.0), |a, s| (a.0 + s.refc, a.1 + s.altc, a.2 + s.dp));
        println!("[3] hom alt: n {} ref share {:.4} other/deleted {:.4}", hm.len(), sr / (sr + sa), 1.0 - (sr + sa) / sd);
        let vaf: Vec<f64> = hm.iter().map(|s| s.altc / (s.refc + s.altc)).collect();
        let p = sa / (sr + sa);
        let (mv, vv) = ms(&vaf);
        let eb = hm.iter().map(|s| p * (1.0 - p) / (s.refc + s.altc)).sum::<f64>() / hm.len() as f64;
        println!("    VAF mean {:.4} var {:.6} binomial {:.6} ratio {:.2}; sites with VAF<0.90: {:.2}%  <0.8: {:.2}%", mv, vv, eb, vv / eb,
            100.0 * vaf.iter().filter(|x| **x < 0.9).count() as f64 / vaf.len() as f64, 100.0 * vaf.iter().filter(|x| **x < 0.8).count() as f64 / vaf.len() as f64);
        let one = hm.iter().filter(|s| s.refc > 0.0).count();
        println!("    sites with >=1 ref read {:.2}%", 100.0 * one as f64 / hm.len() as f64);

        // 4. phasing against the assembly
        let ph: Vec<&&S> = het.iter().filter(|s| s.ps.is_some()).collect();
        println!("[4] het phased {}/{} = {:.4}", ph.len(), het.len(), ph.len() as f64 / het.len() as f64);
        let pb = [(0i64, 100i64), (100, 1000), (1000, 5000), (5000, 10000), (10000, 20000), (20000, 50000), (50000, 10000000)];
        let mut sw = vec![(0usize, 0usize); pb.len()];
        let mut flips = 0;
        let same = |s: &S| (s.truth == "1|0") == s.ont_hp1_alt;
        let mut blocks: HashMap<i64, Vec<&S>> = HashMap::new();
        for s in &ph { blocks.entry(s.ps.unwrap()).or_default().push(s); }
        let (mut nsw, mut npair, mut wrong) = (0, 0, 0);
        let mut spans: Vec<f64> = vec![];
        for b in blocks.values() {
            let o: Vec<bool> = b.iter().map(|s| same(s)).collect();
            let k = o.iter().filter(|x| **x).count();
            wrong += k.min(o.len() - k);
            spans.push((b[b.len() - 1].pos - b[0].pos) as f64);
            for i in 1..b.len() {
                let d = b[i].pos - b[i - 1].pos;
                let z = pb.iter().position(|x| d >= x.0 && d < x.1).unwrap();
                sw[z].1 += 1; npair += 1;
                if o[i] != o[i - 1] {
                    sw[z].0 += 1; nsw += 1;
                    if i + 1 < o.len() && o[i + 1] == o[i - 1] { flips += 1; }
                }
            }
        }
        spans.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let ts: f64 = spans.iter().sum();
        let mut cum = 0.0; let mut n50 = 0.0;
        for s in &spans { cum += s; if cum >= ts / 2.0 { n50 = *s; break; } }
        println!("    blocks {} N50 {:.0} | adjacent switches {}/{} = {:.4}% of which isolated flips {} | SNVs on the minority side of their block {:.3}%",
            spans.len(), n50, nsw, npair, 100.0 * nsw as f64 / npair as f64, flips, 100.0 * wrong as f64 / ph.len() as f64);
        for (b, s) in pb.iter().zip(&sw) { if s.1 > 0 { println!("    gap {:>6}-{:<9} switch {}/{} = {:.3}%", b.0, b.1, s.0, s.1, 100.0 * s.0 as f64 / s.1 as f64); } }

        // 5. can a read at a random benchmark position be assigned to a haplotype at all?
        let (mut n, mut z1, mut z2) = (0usize, 0.0, 0.0);
        let mut un: Vec<f64> = vec![];
        for (s, e) in &bed {
            let mut p = (s / 2000 + 1) * 2000;
            while p < *e {
                let (mut u1, mut u2) = (0.0, 0.0);
                for (l, w) in &lens {
                    for k in 0..10 {
                        let st = p - (*l * (k as f64 + 0.5) / 10.0) as i64;
                        let c = hets.partition_point(|x| *x < st + *l as i64) - hets.partition_point(|x| *x < st);
                        if c == 0 { u1 += w / 10.0; }
                        if c <= 1 { u2 += w / 10.0; }
                    }
                }
                un.push(u1); z1 += u1; z2 += u2; n += 1;
                p += 2000;
            }
        }
        println!("[5] positions {}: reads with 0 het SNV {:.4}, <=1 het SNV {:.4}", n, z1 / n as f64, z2 / n as f64);
        for t in [0.25, 0.5, 0.9] { println!("    positions where >{:.0}% of reads carry no het SNV: {:.2}%", t * 100.0, 100.0 * un.iter().filter(|x| **x > t).count() as f64 / n as f64); }
        println!("    median untaggable share {:.4}", q(&mut un, 0.5));

        // 6. ONT calls absent from the assembly truth: candidate cell-culture subclonal SNVs
        let ex: Vec<_> = extra.iter().filter(|x| x.1 + x.2 >= 20.0 && x.3 <= 80.0).collect();
        let mut hist = [0usize; 10];
        for x in &ex { let v = x.2 / (x.1 + x.2); hist[((v * 10.0) as usize).min(9)] += 1; }
        println!("[6] ONT SNV calls not in truth (inside benchmark, depth 20-80): {} VAF histogram by 0.1 {:?}", ex.len(), hist);
        let mut hh = [0usize; 10];
        for x in &v { hh[((x * 10.0) as usize).min(9)] += 1; }
        println!("    true het VAF histogram by 0.1 {:?}", hh);
    }

    // simulation for comparison
    println!("\n===== simulated (2026-11-14 OFAT), 10 trees each");
    for (cell, _) in [("c01_center", 0), ("c04_depth400", 0)] {
        let (mut d1, mut tt, mut hs, mut zero, mut unp, mut all) = (vec![], vec![], vec![], 0usize, 0.0, 0.0);
        for i in 1..=10 {
            let r = rd(&format!("/bip8_disk/boyu114/diplosim_ofat_2026-11-14/{cell}/work/in{i}/data_hp.tsv"));
            for x in &r[1..] {
                let f = |j: usize| x[j].parse::<f64>().unwrap();
                let (a, b) = (f(11) + f(12), f(13) + f(14));
                if f(3) == 0.0 { zero += 1; }
                unp += f(15) + f(16); all += f(2) + f(3);
                d1.push(a); tt.push(a + b); hs.push(a / (a + b));
            }
        }
        let (m, v) = ms(&d1); let (m2, v2) = ms(&tt); let (m3, v3) = ms(&hs);
        let e3 = tt.iter().map(|t| m3 * (1.0 - m3) / t).sum::<f64>() / tt.len() as f64;
        println!("{cell}: hap1 depth mean {:.2} var/mean {:.3} | total mean {:.2} var/mean {:.3} | hap1 share var/binomial {:.3} | SNVs with 0 alt reads {:.2}% | unphased reads {:.4}",
            m, v / m, m2, v2 / m2, v3 / e3, 100.0 * zero as f64 / tt.len() as f64, unp / all);
    }
}
