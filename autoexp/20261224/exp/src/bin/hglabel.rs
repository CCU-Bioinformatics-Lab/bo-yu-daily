//! hglabel <labels.tsv> <HG008 資料夾>:<arm> …
//! HG008：方法分的群對選殖株標籤的交叉表（標籤只在這裡當驗證，不進方法）。每群列出 SNV 數、自己 HP 的突變比例（合併計數）、各標籤的 SNV 數。
use exp::*;
use std::collections::{BTreeMap, HashMap};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).unwrap();
    const ALL: [&str; 8] = ["2D6", "2E6", "3E4", "SC14", "SC24", "SC28", "SC6", "SC9"];
    // 標籤改寫成「8 株裡缺哪幾株」；超過一半缺的寫「只在 …」
    let name = |r: &str| -> String {
        let p: Vec<&str> = r.split('\t').nth(1).unwrap_or("").split(',').filter(|x| !x.is_empty()).collect();
        let miss: Vec<&str> = ALL.into_iter().filter(|x| !p.contains(x)).collect();
        match (p.len(), miss.len()) {
            (0, _) => "none".into(),
            (_, 0) => "all8".into(),
            (_, m) if m <= 4 => format!("no-{}", miss.join("+")),
            _ => format!("only-{}", p.join("+")),
        }
    };
    let lab: HashMap<&str, String> = text.lines().skip(1).filter_map(|l| l.split_once('\t')).map(|(m, r)| (m, name(r))).collect();
    for x in &a[1..] {
        let (d, arm) = x.rsplit_once(':').unwrap();
        let cnt: HashMap<String, (f64, f64)> = table(&format!("{d}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| {
            let h = r["snv_hp"].to_lowercase();
            let (x, y): (f64, f64) = (r[&format!("alt_{h}")].parse().unwrap(), r[&format!("ref_{h}")].parse().unwrap());
            (r["mutation_id"].clone(), (x, x + y))
        }).collect();
        let mut by: BTreeMap<String, (f64, f64, usize, BTreeMap<String, usize>)> = BTreeMap::new();
        for r in table(&format!("{d}/{arm}/clusters.tsv")).unwrap() {
            let e = by.entry(r["cluster_id"].clone()).or_default();
            let c = cnt.get(&r["mutation_id"]).copied().unwrap_or_default();
            e.0 += c.0;
            e.1 += c.1;
            e.2 += 1;
            *e.3.entry(lab.get(r["mutation_id"].as_str()).cloned().unwrap_or("-".into())).or_default() += 1;
        }
        println!("== {x}");
        // 不看分群：每種標籤的 SNV 合併起來的突變比例（只取自己 HP ≥ 0.6 的，避開假 SNV 與多拷貝），含 SNV 間的標準誤
        let mut per: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
        cnt.iter().filter(|(_, c)| c.1 >= 10.0 && c.0 >= 0.6 * c.1).for_each(|(m, c)| per.entry(lab.get(m.as_str()).cloned().unwrap_or("-".into())).or_default().push(*c));
        for (k, v) in per.iter().filter(|x| x.1.len() >= 5) {
            let n: f64 = v.iter().map(|x| x.1).sum();
            let p = v.iter().map(|x| x.0).sum::<f64>() / n;
            let se = (v.iter().map(|x| (x.0 - p * x.1).powi(2)).sum::<f64>()).sqrt() / n;
            println!("label {k}\tSNVs {}\tpooled ALT {p:.4}\tSE {se:.4}", v.len());
        }
        for (k, (x, n, m, l)) in by {
            let mut l: Vec<_> = l.into_iter().collect();
            l.sort_by_key(|y| std::cmp::Reverse(y.1));
            println!("cluster {k}\tSNVs {m}\town-haplotype ALT {:.3}\t{}", x / n, l.iter().take(8).map(|(a, b)| format!("{a} {b}")).collect::<Vec<_>>().join(", "));
        }
    }
}
