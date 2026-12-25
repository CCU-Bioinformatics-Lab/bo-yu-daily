//! hgfilter <輸入資料夾> <輸出資料夾> <labels.tsv>：真實資料用。只靠 read 算得出來的三個條件拿掉可疑 SNV：
//! (1) 總深度離中位數超過 3 個 Poisson 標準差；(2) 1 kb 內有同一條 HP 的另一個 SNV；(3) 另一條 HP 也有 ≥ 2 條突變 read。
//! 標籤（選殖株確認過沒有）只用來回報濾掉的是誰，不參與決定。
use exp::mix::*;
use exp::*;
use std::collections::{HashMap, HashSet};
use std::fs;

struct Snv {
    id: String,
    chr: String,
    pos: i64,
    hp: String,
    depth: f64,
    other: f64,
}

/// 變異數除以平均
fn vmr(v: &[f64]) -> f64 {
    let m = v.iter().sum::<f64>() / v.len() as f64;
    v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() as f64 - 1.0) / m
}

/// 每個 SNV 碰到哪幾個條件
fn flags(v: &[Snv]) -> Vec<[bool; 3]> {
    let mut d: Vec<f64> = v.iter().map(|x| x.depth).collect();
    d.sort_by(f64::total_cmp);
    let mid = d[d.len() / 2];
    let mut by: HashMap<(&str, &str), Vec<i64>> = HashMap::new();
    v.iter().for_each(|x| by.entry((&x.chr, &x.hp)).or_default().push(x.pos));
    by.values_mut().for_each(|p| p.sort());
    v.iter()
        .map(|x| {
            let p = &by[&(x.chr.as_str(), x.hp.as_str())];
            let i = p.partition_point(|y| *y < x.pos);
            let near = p.iter().skip(i.saturating_sub(1)).take(3).filter(|y| (**y - x.pos).abs() <= 1000).count() > 1;
            [(x.depth - mid).abs() > 3.0 * mid.sqrt(), near, x.other >= 2.0]
        })
        .collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let pos: HashMap<String, (String, i64)> = table(&format!("{}/pos.tsv", a[0])).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), (r["chr"].clone(), r["pos"].parse().unwrap()))).collect();
    let v: Vec<Snv> = table(&format!("{}/data_hp.tsv", a[0]))
        .unwrap()
        .iter()
        .filter(|r| r["snv_hp"] != "NA")
        .map(|r| {
            let n = |c: &str| r[c].parse::<f64>().unwrap();
            let (chr, p) = pos[&r["mutation_id"]].clone();
            Snv { id: r["mutation_id"].clone(), chr, pos: p, hp: r["snv_hp"].clone(), depth: n("ref_counts") + n("alt_counts"), other: n(if r["snv_hp"] == "HP1" { "alt_hp2" } else { "alt_hp1" }) }
        })
        .collect();
    let known: HashMap<String, bool> = table(&a[2]).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["layer"] != "none")).collect();
    let f = flags(&v);
    println!("group\tSNVs\tdepth VMR\todd depth\tneighbour <=1 kb\talt on both HP\tkept\tdepth VMR kept");
    for (name, want) in [("confirmed by clones", Some(true)), ("not confirmed", Some(false)), ("all", None)] {
        let i: Vec<usize> = (0..v.len()).filter(|&i| want.is_none() || known.get(&v[i].id) == want.as_ref()).collect();
        let c = |k: usize| i.iter().filter(|&&j| f[j][k]).count();
        let keep: Vec<f64> = i.iter().filter(|&&j| f[j] == [false; 3]).map(|&j| v[j].depth).collect();
        println!("{name}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{:.2}", i.len(), vmr(&i.iter().map(|&j| v[j].depth).collect::<Vec<_>>()), c(0), c(1), c(2), keep.len(), vmr(&keep));
    }
    let good: HashSet<&str> = v.iter().zip(&f).filter(|x| *x.1 == [false; 3]).map(|x| x.0.id.as_str()).collect();
    let ok = |m: &str| good.contains(m);
    fs::create_dir_all(&a[1]).unwrap();
    for t in ["data_hp.tsv", "pos.tsv"] {
        let s = fs::read_to_string(format!("{}/{t}", a[0])).unwrap();
        let col = s.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
        fs::write(format!("{}/{t}", a[1]), keep(&s, col, &ok)).unwrap();
    }
    fs::write(format!("{}/reads.tsv", a[1]), trim_reads(&fs::read_to_string(format!("{}/reads.tsv", a[0])).unwrap(), &ok)).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn each_rule_fires() {
        let s = |id: &str, pos: i64, hp: &str, depth: f64, other: f64| Snv { id: id.into(), chr: "1".into(), pos, hp: hp.into(), depth, other };
        let v = [s("a", 100, "HP1", 50.0, 0.0), s("b", 900, "HP1", 50.0, 0.0), s("c", 950, "HP2", 50.0, 1.0), s("d", 9000, "HP1", 90.0, 2.0)];
        assert_eq!(flags(&v), vec![[false, true, false], [false, true, false], [false; 3], [true, false, true]]);
        assert!((vmr(&[1.0, 2.0, 3.0]) - 0.5).abs() < 1e-12);
    }
}
