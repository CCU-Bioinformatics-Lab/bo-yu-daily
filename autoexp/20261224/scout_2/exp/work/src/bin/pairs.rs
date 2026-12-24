// HG008 pairs.tsv: background discordance between truncal SNVs on one HP, distance dependence, three-gamete violations.
use scout2exp::*;
use std::collections::{BTreeMap, HashSet};
struct P { a: String, b: String, d: u64, k: String, hp: &'static str, n: u32, aa: u32, ar: u32, ra: u32, rr: u32 }
fn line(name: &str, v: &[&P]) {
    let s = |f: fn(&P) -> u32| v.iter().map(|p| f(p) as u64).sum::<u64>();
    let (aa, ar, ra, rr) = (s(|p| p.aa), s(|p| p.ar), s(|p| p.ra), s(|p| p.rr));
    let viol = v.iter().filter(|p| p.aa >= 2 && p.ar >= 2 && p.ra >= 2).count();
    let excl = v.iter().filter(|p| p.aa == 0 && p.ar >= 2 && p.ra >= 2).count();
    println!("{name}\t{}\t{aa}\t{ar}\t{ra}\t{rr}\t{:.4}\t{viol}\t{:.3}\t{excl}", v.len(), (ar + ra) as f64 / (aa + ar + ra).max(1) as f64, viol as f64 / v.len().max(1) as f64);
}
fn main() {
    let t = tsv(&std::env::args().nth(1).unwrap());
    let u = |r: &Vec<String>, c: &str| r[t.c(c)].parse::<u32>().unwrap();
    let ps: Vec<P> = t.r.iter().map(|r| {
        let (l1, l2, h1, h2) = (&r[t.c("layer1")], &r[t.c("layer2")], &r[t.c("hp1")], &r[t.c("hp2")]);
        // orient so that "ar" = only the first-named layer has alt; truncal goes first
        let sw = l2 == "truncal" && l1 != "truncal";
        let (x, y) = if sw { (l2, l1) } else { (l1, l2) };
        let (ar, ra) = if sw { (u(r, "RA"), u(r, "AR")) } else { (u(r, "AR"), u(r, "RA")) };
        P { a: r[0].clone(), b: r[1].clone(), d: r[t.c("dist")].parse().unwrap(), k: format!("{x}x{y}"),
            hp: if h1 == "NA" || h2 == "NA" { "na" } else if h1 == h2 { "same" } else { "diff" },
            n: u(r, "reads"), aa: u(r, "AA"), ar, ra, rr: u(r, "RR") }
    }).collect();
    println!("group\tpairs\tAA\tfirst_only\tsecond_only\tRR\tdiscord\tviol3(AA,AR,RA>=2)\tviol_frac\texclusive(AA=0)");
    let mut g: BTreeMap<String, Vec<&P>> = BTreeMap::new();
    for p in &ps { g.entry(format!("{} {}", p.k, p.hp)).or_default().push(p); }
    for (k, v) in &g { line(k, v); }
    println!("\n# truncal x truncal, same HP, by distance");
    let b = [(1u64, 10u64), (11, 1000), (1001, 5000), (5001, 20000), (20001, 50000), (50001, 100000)];
    for (lo, hi) in b { let v: Vec<&P> = ps.iter().filter(|p| p.k == "truncalxtruncal" && p.hp == "same" && p.d >= lo && p.d <= hi).collect(); line(&format!("{lo}-{hi}"), &v); }
    println!("\n# none x none, same HP, by distance");
    for (lo, hi) in b { let v: Vec<&P> = ps.iter().filter(|p| p.k == "nonexnone" && p.hp == "same" && p.d >= lo && p.d <= hi).collect(); line(&format!("{lo}-{hi}"), &v); }
    println!("\n# de-duplicated: each SNV used once, pairs with most reads first (dist > 10 bp, same HP)");
    for k in ["truncalxtruncal", "truncalxL111", "truncalxother_clade", "nonexnone"] {
        let mut v: Vec<&P> = ps.iter().filter(|p| p.k == k && p.hp == "same" && p.d > 10).collect();
        v.sort_by(|x, y| y.n.cmp(&x.n).then(x.a.cmp(&y.a)).then(x.b.cmp(&y.b)));
        let mut seen: HashSet<&str> = HashSet::new();
        let w: Vec<&P> = v.into_iter().filter(|p| if seen.contains(p.a.as_str()) || seen.contains(p.b.as_str()) { false } else { seen.insert(&p.a); seen.insert(&p.b); true }).collect();
        line(k, &w);
        let with = w.iter().filter(|p| p.ar + p.ra > 0).count();
        let top: u32 = { let mut x: Vec<u32> = w.iter().map(|p| p.ar + p.ra).collect(); x.sort(); x.iter().rev().take(5).sum() };
        println!("  pairs with any discordant read {with}/{}; top-5 pairs hold {top} discordant reads", w.len());
    }
    println!("\n# none x none same HP by 100 kb window (top 8)");
    let mut w: BTreeMap<String, Vec<&P>> = BTreeMap::new();
    for p in ps.iter().filter(|p| p.k == "nonexnone" && p.hp == "same") {
        let f: Vec<&str> = p.a.rsplitn(4, '_').collect();
        w.entry(format!("{}:{}", f[3], f[2].parse::<u64>().unwrap() / 100000)).or_default().push(p);
    }
    let mut w: Vec<_> = w.into_iter().collect();
    w.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
    for (k, v) in w.iter().take(8) { line(k, v); }
    println!("\n# truncal-only rate vs truncal x truncal background (de-duplicated, one direction)");
    let bg = (149 + 143) as f64 / (2 * 4741 + 149 + 143) as f64;
    for (n, k, m) in [("one pair per SNV", 8u64, 151u64), ("README table (one pair per L111 SNV)", 10, 160)] {
        println!("{n}: {k}/{m} = {:.3}; background {bg:.3}; expected {:.1}; P(>= {k}) = {:.3}", k as f64 / m as f64, bg * m as f64, tail(k, m, bg));
    }
    println!("asymmetry truncal-only vs L111-only, P under 50:50: 8 vs 2 {:.3}; 10 vs 2 {:.3}", tail(8, 10, 0.5), tail(10, 12, 0.5));
    // are the dense unlabelled SNVs like truncal ones? depth and VAF from the haploclone input
    let d = tsv(&std::env::args().nth(2).unwrap());
    let l = tsv(&std::env::args().nth(3).unwrap());
    let lab: std::collections::HashMap<&str, &str> = l.r.iter().map(|r| (r[0].as_str(), r[1].as_str())).collect();
    let mut g: BTreeMap<String, Vec<[f64; 5]>> = BTreeMap::new();
    for r in &d.r {
        let x = |c: &str| r[d.c(c)].parse::<f64>().unwrap();
        let (a, b) = (x("alt_counts"), x("ref_counts"));
        let f: Vec<&str> = r[0].rsplitn(4, '_').collect();
        let win = format!("{}:{}", f[3], f[2].parse::<u64>().unwrap() / 100000);
        let la = lab[r[0].as_str()];
        let (h1, h2) = (x("alt_hp1") + x("ref_hp1"), x("alt_hp2") + x("ref_hp2"));
        let own = match r[d.c("snv_hp")].as_str() { "HP1" => x("alt_hp1") / h1.max(1.0), "HP2" => x("alt_hp2") / h2.max(1.0), _ => f64::NAN };
        let v = [a + b, a / (a + b), h1.max(h2) / h1.min(h2).max(1.0), (x("alt_unphased") + x("ref_unphased")) / (a + b), own];
        if la == "none" && ["chr16:558", "chr15:1018", "chr15:824", "chr20:266", "chr20:285", "chr12:0"].contains(&win.as_str()) { g.entry(win).or_default().push(v); } else { g.entry(format!("~{la} (rest)")).or_default().push(v); }
    }
    let mut m = vec![]; for k in ["~truncal (rest)", "~L111 (rest)"] { let x: Vec<f64> = g[k].iter().map(|x| x[4]).filter(|y| !y.is_nan()).collect(); let n = x.len() as f64; let mu = x.iter().sum::<f64>() / n; let se = (x.iter().map(|y| (y - mu).powi(2)).sum::<f64>() / (n - 1.0) / n).sqrt(); println!("own-HP alt fraction {k}: mean {mu:.4} SE {se:.4} n {n}"); m.push((mu, se)); }
    println!("L111 deficit {:.4} +- {:.4} (SE); single cells say 1 - 111/119 = {:.4}", m[0].0 - m[1].0, (m[0].1.powi(2) + m[1].1.powi(2)).sqrt(), 1.0 - 111.0 / 119.0);
    println!("\n# counts per SNV group\tSNVs\tmedian_depth\tmedian_VAF\tVAF_p10\tVAF_p90\tmedian_HP_depth_ratio(max/min)\tmedian_unphased_frac\tSNVs_with_HP\town_HP_alt_median\town_HP_alt_mean");
    for (k, v) in &g {
        let c = |i: usize| -> Vec<f64> { v.iter().map(|x| x[i]).filter(|y| !y.is_nan()).collect() };
        println!("{k}\t{}\t{:.0}\t{:.3}\t{:.3}\t{:.3}\t{:.2}\t{:.2}\t{}\t{:.3}\t{:.3}", v.len(), quant(&mut c(0), 0.5), quant(&mut c(1), 0.5), quant(&mut c(1), 0.1), quant(&mut c(1), 0.9), quant(&mut c(2), 0.5), quant(&mut c(3), 0.5), c(4).len(), if c(4).is_empty() { f64::NAN } else { quant(&mut c(4), 0.5) }, c(4).iter().sum::<f64>() / c(4).len() as f64);
    }
}
