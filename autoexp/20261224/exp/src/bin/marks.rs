//! marks <somatic smvar.vcf.gz> <somatic SV.vcf.gz>
//! HG008 真實體細胞變異：在 1+1 區（兩條 HP 都在、總拷貝數 2），indel 與 SV 能比只用 SNV 多給多少標記。
use std::collections::BTreeMap;
use std::process::Command;

fn lines(f: &str) -> Vec<String> {
    let o = Command::new("bgzip").args(["-dc", f]).output().unwrap();
    assert!(o.status.success(), "{f}");
    String::from_utf8(o.stdout).unwrap().lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
}

fn kind(r: &str, a: &str) -> &'static str {
    match (r.len(), a.len()) {
        (1, 1) => "SNV",
        (x, y) if x == y => "MNV",
        _ => "indel",
    }
}

/// 每個 `v` 到最近的 `u`（同一條染色體）的距離 ≤ `d` 的個數；`own` 表示 v 本身在 u 裡，要跳過自己。
fn near(v: &[(String, i64)], u: &BTreeMap<String, Vec<i64>>, d: i64, own: bool) -> Vec<bool> {
    v.iter().map(|(c, p)| u.get(c).is_some_and(|w| w.iter().filter(|q| (*q - p).abs() <= d).count() > own as usize)).collect()
}

fn index(v: &[(String, i64)]) -> BTreeMap<String, Vec<i64>> {
    let mut m: BTreeMap<String, Vec<i64>> = BTreeMap::new();
    v.iter().for_each(|x| m.entry(x.0.clone()).or_default().push(x.1));
    m
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mut n: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    let mut at: BTreeMap<&str, Vec<(String, i64)>> = BTreeMap::new();
    for l in lines(&a[0]) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[4].contains(',') || f[0].contains('X') || f[0].contains('Y') {
            *n.entry(("skipped", "multi-allelic or sex chromosome")).or_default() += 1;
            continue;
        }
        let k = kind(f[3], f[4]);
        *n.entry((k, "all")).or_default() += 1;
        let key: Vec<&str> = f[8].split(':').collect();
        let val: Vec<&str> = f[10].split(':').collect();
        let get = |x: &str| val[key.iter().position(|y| *y == x).unwrap()];
        if (get("GT") == "1|0" || get("GT") == "0|1") && get("TCN") == "2" {
            *n.entry((k, "1+1")).or_default() += 1;
            at.entry(k).or_default().push((f[0].into(), f[1].parse().unwrap()));
        }
    }
    for l in lines(&a[1]) {
        let f: Vec<&str> = l.split('\t').collect();
        *n.entry(("SV", "all")).or_default() += 1;
        if f[7].split(';').any(|x| x == "CN_HAP1=1") && f[7].split(';').any(|x| x == "CN_HAP2=1") {
            *n.entry(("SV", "1+1")).or_default() += 1;
        }
    }
    n.iter().for_each(|((k, w), c)| println!("{k}\t{w}\t{c}"));
    let e = vec![];
    let (snv, indel) = (at.get("SNV").unwrap_or(&e), at.get("indel").unwrap_or(&e));
    for d in [20_000, 100_000] {
        let (s, i) = (near(snv, &index(snv), d, true), near(snv, &index(indel), d, false));
        let c = |v: &dyn Fn(usize) -> bool| (0..snv.len()).filter(|x| v(*x)).count();
        println!("within {d}: SNVs with another SNV {}/{}, SNVs that only gain a neighbour from indels {}", c(&|x| s[x]), snv.len(), c(&|x| !s[x] && i[x]));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn kinds_and_distance() {
        assert_eq!((kind("A", "G"), kind("AT", "GC"), kind("A", "AT")), ("SNV", "MNV", "indel"));
        let v = vec![("c1".to_string(), 10), ("c1".to_string(), 25), ("c2".to_string(), 10)];
        assert_eq!(near(&v, &index(&v), 15, true), [true, true, false]);
        assert_eq!(near(&v, &index(&[("c2".to_string(), 12)]), 5, false), [false, false, true]);
    }
}
