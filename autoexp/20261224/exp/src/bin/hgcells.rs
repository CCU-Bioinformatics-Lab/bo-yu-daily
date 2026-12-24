//! hgcells <site_groups.tsv> <HG008 資料夾>:<arm> …
//! HG008：方法在 bulk 分的每一群，它的 SNV 出現在哪些單細胞群（單細胞只在這裡當驗證，不進方法）。
//! 單細胞群有 ≥ 1/4 的細胞看得到這個突變，就算「有」（單細胞常漏讀，所以不要求多數）。
use exp::*;
use std::collections::{BTreeMap, HashMap};

/// 119 顆細胞的五群與細胞數（11-07、11-22 報告的分群）
const CELLS: [(&str, f64); 5] = [("H8", 8.0), ("G4_45", 45.0), ("GABo_18", 18.0), ("EF32", 32.0), ("CD16", 16.0)];

fn pattern(n: &[f64; 5]) -> String {
    let v: Vec<&str> = CELLS.iter().zip(n).filter(|((_, all), x)| **x >= all / 4.0).map(|((c, _), _)| *c).collect();
    match v.len() {
        0 => "no group".into(),
        5 => "all groups".into(),
        _ => v.join("+"),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let site: HashMap<String, [f64; 5]> = table(&a[0]).unwrap().into_iter().map(|r| (format!("{}_{}_{}_{}", r["chrom"], r["pos"], r["ref"], r["alt"]), CELLS.map(|(c, _)| r[c].trim().parse().unwrap()))).collect();
    for x in &a[1..] {
        let (d, arm) = x.rsplit_once(':').unwrap();
        let ccf: HashMap<String, String> = table(&format!("{d}/{arm}/tree.tsv")).unwrap().into_iter().map(|r| (r["clone"].clone(), format!("{} (parent {})", r["ccf"], r["parent"]))).collect();
        let mut by: BTreeMap<String, (usize, usize, BTreeMap<String, usize>)> = BTreeMap::new();
        for r in table(&format!("{d}/{arm}/clusters.tsv")).unwrap() {
            let e = by.entry(r["cluster_id"].clone()).or_default();
            e.0 += 1;
            if let Some(n) = site.get(&r["mutation_id"]) {
                e.1 += 1;
                *e.2.entry(pattern(n)).or_default() += 1;
            }
        }
        println!("== {x}");
        for (k, (n, m, l)) in by {
            let mut l: Vec<_> = l.into_iter().collect();
            l.sort_by_key(|y| std::cmp::Reverse(y.1));
            println!("cluster {k}\tCCF {}\tSNVs {n}\tin the cell table {m}\t{}", ccf[&k], l.iter().take(7).map(|(a, b)| format!("{a} {b}")).collect::<Vec<_>>().join(", "));
        }
    }
}

#[test]
fn patterns() {
    assert_eq!(pattern(&[8.0, 40.0, 18.0, 30.0, 12.0]), "all groups");
    assert_eq!(pattern(&[0.0, 12.0, 0.0, 0.0, 1.0]), "G4_45");
    assert_eq!(pattern(&[1.0, 0.0, 0.0, 0.0, 0.0]), "no group");
}
