//! Liu 2020 補充表：相鄰群 CCF 差、換演算法的群數一致率、多區域對單一區域的群數。
use std::collections::BTreeMap;
use std::process::Command;
const D: &str = "/big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability";

fn part(x: &str, p: &str) -> String { String::from_utf8_lossy(&Command::new("unzip").args(["-p", x, p]).output().unwrap().stdout).into_owned() }
fn between<'a>(s: &'a str, a: &str, b: &str) -> Option<&'a str> { let i = s.find(a)? + a.len(); let j = s[i..].find(b)?; Some(&s[i..i + j]) }

fn xlsx(n: usize) -> (String, Vec<BTreeMap<usize, String>>) {
    let dir = format!("{D}/SRCHeterogeneity-SupplementaryData");
    let f = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().path().display().to_string()).find(|p| p.contains(&format!("SupplementaryData{n:02}_"))).unwrap();
    let ss: Vec<String> = part(&f, "xl/sharedStrings.xml").split("<si>").skip(1).map(|x| x.split("<t").skip(1).filter_map(|t| t.split_once('>').map(|y| y.1.split("</t>").next().unwrap_or("").to_string())).collect::<String>()).collect();
    let sh = part(&f, "xl/worksheets/sheet1.xml");
    let rows = sh.split("<row ").skip(1).map(|r| {
        let mut m = BTreeMap::new();
        for c in r.split("<c ").skip(1) {
            let col = between(c, "r=\"", "\"").unwrap().bytes().take_while(|b| b.is_ascii_uppercase()).fold(0usize, |a, b| a * 26 + (b - b'A' + 1) as usize);
            if let Some(v) = between(c, "<v>", "</v>") { m.insert(col - 1, if c.contains("t=\"s\"") { ss[v.parse::<usize>().unwrap()].clone() } else { v.to_string() }); }
        }
        m
    }).collect();
    (f.rsplit("Reconstruction_").next().unwrap().trim_end_matches(".xlsx").to_string(), rows)
}

fn med(v: &[f64]) -> f64 { let mut v = v.to_vec(); v.sort_by(|a, b| a.total_cmp(b)); if v.is_empty() { f64::NAN } else { v[v.len() / 2] } }
fn below(g: &[f64], x: f64) -> f64 { 100.0 * g.iter().filter(|y| **y < x).count() as f64 / g.len() as f64 }

fn main() {
    let mut k: BTreeMap<String, BTreeMap<String, i64>> = BTreeMap::new(); // pipeline → 樣本 → 群數
    let mut all: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let mut dirs: Vec<_> = std::fs::read_dir(format!("{D}/tsv_single")).unwrap().map(|e| e.unwrap().path().display().to_string()).collect();
    dirs.sort();
    println!("pipeline\tn(K>=2)\tgaps\t<0.05\t<0.10\t<0.20\tmedian\tmin   (gap = adjacent cp difference / largest cp)");
    for d in &dirs {
        let name = d.rsplit("Reconstruction_").next().unwrap().to_string();
        let t = std::fs::read_to_string(format!("{d}/1_Sheet_1.tsv")).unwrap();
        let mut it = t.lines();
        let head: Vec<&str> = it.next().unwrap().split('\t').collect();
        let c = |n: &str| head.iter().position(|x| *x == n);
        let kc = c("n_clusters").or(c("Subclones")).unwrap();
        let (mut g, mut m) = (vec![], 0);
        for l in it {
            let f: Vec<&str> = l.split('\t').collect();
            let Ok(n) = f[kc].parse::<f64>() else { continue };
            k.entry(name.clone()).or_default().insert(f[0].into(), n as i64);
            if let (Some(i), true) = (c("cp"), n >= 2.0) {
                let mut p: Vec<f64> = f[i].split(',').filter_map(|x| x.trim().parse().ok()).collect();
                p.sort_by(|a, b| b.total_cmp(a));
                m += 1;
                p.windows(2).for_each(|w| g.push((w[0] - w[1]) / p[0]));
            }
        }
        if !g.is_empty() {
            println!("{name}\t{m}\t{}\t{:.1}%\t{:.1}%\t{:.1}%\t{:.3}\t{:.4}", g.len(), below(&g, 0.05), below(&g, 0.10), below(&g, 0.20), med(&g), g.iter().cloned().fold(9.0, f64::min));
            all.entry(name.rsplit('-').next().unwrap().into()).or_default().extend(&g);
        }
    }
    for (a, g) in &all { println!("ALL {a}\tgaps {}\t<0.05 {:.1}%\t<0.10 {:.1}%\tmedian {:.3}", g.len(), below(g, 0.05), below(g, 0.10), med(g)); }
    println!("\nK distribution");
    for (p, m) in &k { let mut h: BTreeMap<i64, usize> = BTreeMap::new(); m.values().for_each(|x| *h.entry(*x).or_default() += 1); println!("{p}\tn={}\t{h:?}", m.len()); }
    let cmp = |a: &str, b: &str| {
        let d: Vec<i64> = k[a].iter().filter_map(|(s, n)| k[b].get(s).map(|m| (n - m).abs())).collect();
        let p = |z: i64| 100.0 * d.iter().filter(|x| **x <= z).count() as f64 / d.len() as f64;
        format!("n={}\tequal {:.1}%\t|dK|<=1 {:.1}%", d.len(), p(0), p(1))
    };
    println!("\nsame SNV+CNA input, different algorithm");
    let alg = ["PhyloWGS", "PyClone", "DPClust", "sciClone"];
    for inp in ["SomaticSniper-TITAN", "SomaticSniper-Battenberg", "MuTect-TITAN", "MuTect-Battenberg"] {
        for i in 0..4 { for j in i + 1..4 { println!("{inp}\t{} vs {}\t{}", alg[i], alg[j], cmp(&format!("{inp}-{}", alg[i]), &format!("{inp}-{}", alg[j]))); } }
    }
    println!("\nsame SNV+algorithm, TITAN vs Battenberg");
    for s in ["SomaticSniper", "MuTect"] { for a in alg { println!("{s}\t{a}\t{}", cmp(&format!("{s}-TITAN-{a}"), &format!("{s}-Battenberg-{a}"))); } }
    println!("\nmulti-region (-MR row) vs single regions of the same tumour, SD38-49");
    for n in 38..=49 {
        let (name, rows) = xlsx(n);
        let kc = *rows[0].iter().find(|x| *x.1 == "Subclones" || *x.1 == "n_clusters").unwrap().0;
        let mut t: BTreeMap<String, (Option<i64>, Vec<i64>)> = BTreeMap::new();
        for r in &rows[1..] {
            let (Some(s), Some(v)) = (r.get(&0), r.get(&kc).and_then(|x| x.parse::<f64>().ok())) else { continue };
            let e = t.entry(s.split('-').next().unwrap().into()).or_default();
            if s.ends_with("-MR") { e.0 = Some(v as i64) } else { e.1.push(v as i64) }
        }
        let (mut lt, mut eq, mut gt, mut one, mut tum) = (0, 0, 0, 0, 0);
        for x in t.values().filter(|x| x.0.is_some() && !x.1.is_empty()) { tum += 1; let m = x.0.unwrap(); for y in &x.1 { if *y < m { lt += 1 } else if *y == m { eq += 1 } else { gt += 1 } if (y - m).abs() <= 1 { one += 1 } } }
        println!("{name}\ttumours {tum}\tregions {}: single<MR {lt}, = {eq}, > {gt}; |d|<=1 {one}", lt + eq + gt);
        println!("   {}", t.iter().map(|(s, x)| format!("{s}:{:?}/{:?}", x.0.unwrap_or(-1), x.1)).collect::<Vec<_>>().join(" "));
    }
}
