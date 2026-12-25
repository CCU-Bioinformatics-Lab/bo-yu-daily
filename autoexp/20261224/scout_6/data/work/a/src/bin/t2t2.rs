// Follow-up: is the extra VAF spread at true-0.5 sites a few outliers or everywhere, does it grow with depth,
// and where are the ONT calls that the assembly does not have?
use std::collections::HashMap;
use std::fs;
fn rd(p: &str) -> Vec<Vec<String>> {
    fs::read_to_string(p).unwrap().lines().map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect()
}
fn main() {
    let mut hom_n: Vec<(f64, f64)> = vec![];
    for c in ["chr20", "chr22"] {
        println!("== {c}");
        let bed: Vec<(i64, i64)> = rd(&format!("bench_{c}.bed")).iter().map(|r| (r[1].parse().unwrap(), r[2].parse().unwrap())).collect();
        let inb = |p: i64, m: i64| -> bool { let i = bed.partition_point(|x| x.1 < p + m); i < bed.len() && bed[i].0 < p - m };
        let mut truth: HashMap<i64, (String, String, bool)> = HashMap::new();
        let mut indel: Vec<i64> = vec![];
        for r in rd(&format!("truth_{c}.tsv")) {
            let p: i64 = r[1].parse().unwrap();
            let s = r[3].len() == 1 && r[4].len() == 1 && r[4] != "*";
            if !s { indel.push(p); }
            truth.insert(p, (r[4].clone(), r[8].split(':').next().unwrap().into(), s));
        }
        indel.sort();
        let near = |p: i64| -> bool { let i = indel.partition_point(|x| *x < p - 50); i < indel.len() && indel[i] <= p + 50 };
        let mut het: Vec<(f64, f64, bool)> = vec![];
        let mut ex: Vec<(i64, f64, f64)> = vec![];
        for r in rd(&format!("ont_{c}.tsv")) {
            let p: i64 = r[1].parse().unwrap();
            if r[3].len() != 1 || r[4].len() != 1 || !inb(p, 0) { continue; }
            let k: Vec<&str> = r[7].split(':').collect(); let v: Vec<&str> = r[8].split(':').collect();
            let g = |x: &str| v[k.iter().position(|y| *y == x).unwrap()];
            let ad: Vec<f64> = g("AD").split(',').map(|x| x.parse().unwrap_or(0.0)).collect();
            let dp: f64 = g("DP").parse().unwrap();
            if ad.len() < 2 || ad[0] + ad[1] < 20.0 || dp > 80.0 { continue; }
            match truth.get(&p) {
                Some((a, t, true)) if *a == r[4] => {
                    if t == "0|1" || t == "1|0" { het.push((ad[1], ad[0] + ad[1], near(p))); }
                    if t == "1|1" { hom_n.push((ad[1], ad[0] + ad[1])); }
                }
                None => ex.push((p, ad[1] / (ad[0] + ad[1]), dp)),
                _ => {}
            }
        }
        let rep = |nm: &str, h: &[(f64, f64, bool)]| {
            let n = h.len() as f64;
            let m = h.iter().map(|x| x.0 / x.1).sum::<f64>() / n;
            let var = h.iter().map(|x| (x.0 / x.1 - m).powi(2)).sum::<f64>() / (n - 1.0);
            let hs = h.iter().map(|x| 1.0 / x.1).sum::<f64>() / n;
            let rho = (var / (m * (1.0 - m)) - hs) / (1.0 - hs);
            let mut z: Vec<f64> = h.iter().map(|x| ((x.0 / x.1 - m) / (m * (1.0 - m) / x.1).sqrt()).abs()).collect();
            z.sort_by(|a, b| a.partial_cmp(b).unwrap());
            println!("{nm:<34} n {:>6} mean n {:.1} VAF {:.4} var/binomial {:.3} rho {:.4} | median |z| {:.3} (normal 0.674) | |z|>4 {:.3}%",
                h.len(), h.iter().map(|x| x.1).sum::<f64>() / n, m, var / (m * (1.0 - m) * hs), rho, z[z.len() / 2], 100.0 * z.iter().filter(|x| **x > 4.0).count() as f64 / n);
        };
        rep("all het", &het);
        rep("no truth indel within 50 bp", &het.iter().filter(|x| !x.2).cloned().collect::<Vec<_>>());
        rep("truth indel within 50 bp", &het.iter().filter(|x| x.2).cloned().collect::<Vec<_>>());
        rep("no indel, |z|<=4 only", &het.iter().filter(|x| !x.2 && ((x.0 / x.1 - 0.496) / (0.25 / x.1).sqrt()).abs() <= 4.0).cloned().collect::<Vec<_>>());
        for (lo, hi) in [(20.0, 35.0), (35.0, 45.0), (45.0, 55.0), (55.0, 80.1)] {
            rep(&format!("no indel, reads {lo}-{hi}"), &het.iter().filter(|x| !x.2 && x.1 >= lo && x.1 < hi).cloned().collect::<Vec<_>>());
        }
        let mut w: HashMap<i64, Vec<f64>> = HashMap::new();
        for e in &ex { w.entry(e.0 / 100_000).or_default().push(e.1); }
        let mut ww: Vec<_> = w.into_iter().collect();
        ww.sort_by_key(|x| std::cmp::Reverse(x.1.len()));
        println!("ONT-only calls {} in {} windows of 100 kb; the largest windows:", ex.len(), ww.len());
        for (k, v) in ww.iter().take(4) { println!("   {}:{}00000  {} calls, mean VAF {:.3}", c, k, v.len(), v.iter().sum::<f64>() / v.len() as f64); }
    }
    let p = hom_n.iter().map(|x| x.0).sum::<f64>() / hom_n.iter().map(|x| x.1).sum::<f64>();
    let mut e = 0.0;
    for x in &hom_n {
        let n = x.1 as i32; let mut pk = p.powi(n); // number of ref reads = j
        for j in 0..=n { if ((n - j) as f64 / n as f64) < 0.9 { e += pk; } pk *= (n - j) as f64 / (j + 1) as f64 * (1.0 - p) / p; }
    }
    println!("hom sites, both chromosomes: {} | VAF<0.9 observed {:.3}% | expected from a binomial with the same mean {:.4}%", hom_n.len(),
        100.0 * hom_n.iter().filter(|x| x.0 / x.1 < 0.9).count() as f64 / hom_n.len() as f64, 100.0 * e / hom_n.len() as f64);
}
