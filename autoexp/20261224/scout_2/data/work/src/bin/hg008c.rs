#![allow(unreachable_code)]
use scout2data::*;
use std::collections::{BTreeMap, HashMap};
struct S { chr: String, hap: usize, vaf: f64, dp: f64, mask: u8, cn: f64, seg: usize, other: f64, gc: String, gp: u32 }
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
        v.push(S { chr: r.3.clone(), hap: h, vaf: f[13].parse().unwrap(), dp: f[14].parse().unwrap(), mask, cn: segs[h][s].4, seg: s, other, gc: f[5].to_string(), gp });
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
    cells(&v); return;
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
fn cells(v: &[S]) {
    let lost = |s: &S| (s.chr == "chr10" && s.hap == 0 && s.cn > 0.4 && s.cn < 0.65) || (s.chr == "chr2" && s.hap == 1 && s.cn > 0.4 && s.cn < 0.65);
    let els = |s: &S| s.cn > 0.8 && s.cn < 1.3 && s.chr != "chr2" && s.chr != "chr10";
    // classes: 0 trunk on lost chr10h1, 1 trunk on lost chr2h2, 2 peak elsewhere, 3 low on lost hap, 4 low elsewhere, 5 trunk elsewhere (control, first 300)
    let names = ["T_chr10h1", "T_chr2h2", "P_else_0.40-0.65", "L_lost_0.25-0.40", "M_else_0.13-0.21", "T_else_control"];
    let mut cls: HashMap<(String, u32), usize> = HashMap::new(); let mut n = [0usize; 6]; let mut sv = [0f64; 6];
    for s in v { let c = if lost(s) && s.mask == 255 && s.vaf >= 0.95 { if s.chr == "chr10" { 0 } else { 1 } }
        else if els(s) && s.mask == 0 && s.vaf >= 0.4 && s.vaf <= 0.65 { 2 } else if lost(s) && s.mask == 0 && s.vaf >= 0.25 && s.vaf <= 0.4 { 3 }
        else if els(s) && s.mask == 0 && s.vaf >= 0.13 && s.vaf <= 0.21 { 4 } else if els(s) && s.mask == 255 && s.vaf >= 0.95 && n[5] < 300 { 5 } else { continue };
        cls.insert((s.gc.clone(), s.gp), c); n[c] += 1; sv[c] += s.vaf; }
    let mb = |f: &dyn Fn(&S) -> bool| v.iter().filter(|s| f(s) && s.mask == 255 && s.vaf >= 0.8).count();
    println!("trunk SNVs (length proxy): lost haps {}, elsewhere {}", mb(&lost), mb(&els));
    let out = "/bip8_disk/boyu114/main_work/autoexp/20261224/scout_2/data/work/regions.tsv";
    let mut r: Vec<_> = cls.keys().cloned().collect(); r.sort();
    std::fs::write(out, r.iter().map(|x| format!("{}\t{}\t{}\n", x.0, x.1, x.1)).collect::<String>()).unwrap();
    let dir = "/big8_disk/boyu114/benchmark_data/GIAB/HG008/single_cell_vcf/vcf";
    let mut fs: Vec<String> = std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path().to_str().unwrap().to_string()).filter(|p| p.ends_with(".vcf.gz")).collect(); fs.sort();
    let res = std::sync::Mutex::new(vec![]); let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| { for _ in 0..4 { sc.spawn(|| loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst); if i >= fs.len() { break; }
        let o = std::process::Command::new("tabix").args(["-R", out, &fs[i]]).output().unwrap(); assert!(o.status.success(), "tabix {}", fs[i]);
        let mut k = [0f64; 6]; let mut seen = std::collections::HashSet::new();
        for l in String::from_utf8_lossy(&o.stdout).lines() { let f: Vec<&str> = l.splitn(6, '\t').collect(); if f[3].len() != 1 || f[4].len() != 1 { continue; }
            let key = (f[0].to_string(), f[1].parse::<u32>().unwrap()); if let Some(&c) = cls.get(&key) { if seen.insert(key) { k[c] += 1.0; } } }
        for c in 0..6 { k[c] /= n[c].max(1) as f64; } res.lock().unwrap().push((fs[i].rsplit('/').next().unwrap()[..24].to_string(), k)); }); } });
    let mut res = res.into_inner().unwrap(); res.sort_by(|a, b| a.1[1].partial_cmp(&b.1[1]).unwrap());
    println!("class sizes (mean bulk on-hap VAF): {}", (0..6).map(|c| format!("{}={}({:.3})", names[c], n[c], sv[c] / n[c].max(1) as f64)).collect::<Vec<_>>().join(" "));
    println!("## cells grouped by chr2h2 trunk presence (<half of the cell's own control = lost)");
    for (g, f) in [("both lost", (true, true)), ("chr2 lost only", (true, false)), ("chr10 lost only", (false, true)), ("neither lost", (false, false))] {
        let x: Vec<_> = res.iter().filter(|r| (r.1[1] < 0.5 * r.1[5], r.1[0] < 0.5 * r.1[5]) == f).collect(); if x.is_empty() { println!("{g}\t0"); continue; }
        println!("{g}\tcells={}\t{}", x.len(), (0..6).map(|c| format!("{}={:.3}", names[c], mean(&x.iter().map(|r| r.1[c]).collect::<Vec<_>>()))).collect::<Vec<_>>().join("\t")); }
    println!("cell\t{}", names.join("\t")); for r in &res { println!("{}\t{}", r.0, r.1.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join("\t")); }
}
