//! side <第一段的組> <第二段很深的組> <輸出組> <最少幾條突變 read> [known]
//! 兩段定序：第一段找到的 SNV 照舊（≥ N 條）；第二段留下的 read（蓋到至少一個已找到的 SNV）順便蓋到旁邊，
//! 在這些 read 上重新找第一段漏掉的 SNV（同一條 HP 上也要 ≥ N 條突變）。不多定序。
//! 第 5 個參數寫 known（對照組，用到真值）：補進來的 SNV 只留「第一段就看得到的 clone」的，而且只輸出和正常版不同的樹。
//! 新 SNV 的讀數只數留下來的 read。found.tsv：`depth` 第一段深度、`first` 是不是第一段找到的、`side` 蓋到它又蓋到別的已找到 SNV 的 read 數。
use exp::mix::*;
use exp::sets::*;
use exp::*;
use std::collections::{HashMap, HashSet};
use std::fs;

/// 每個 SNV 在「蓋到別的已找到 SNV」的 read 裡的 (突變, 總數)
fn sides(reads: &str, found: &dyn Fn(&str) -> bool) -> HashMap<String, (usize, usize)> {
    let mut o: HashMap<String, (usize, usize)> = HashMap::new();
    for l in reads.lines().skip(1) {
        let v: Vec<(&str, &str)> = l.split('\t').nth(2).unwrap().split(',').filter_map(|x| x.split_once(':')).collect();
        let n = v.iter().filter(|x| found(x.0)).count();
        for (m, a) in v {
            if n > found(m) as usize {
                let e = o.entry(m.to_string()).or_default();
                e.0 += (a == "1") as usize;
                e.1 += 1;
            }
        }
    }
    o
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let min: usize = a[3].parse().unwrap();
    let known = a.get(4).is_some_and(|x| x == "known");
    let l = fs::read_to_string(format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    let deep = seeds(&a[1]).unwrap();
    let seed: Vec<u64> = seeds(&a[0]).unwrap().into_iter().filter(|s| deep.contains(s)).collect();
    let got = parallel(&seed, 16, |&s| {
        let (x, y, z) = (format!("{}/in", dir(&a[0], s)), format!("{}/in", dir(&a[1], s)), format!("{}/in", dir(&a[2], s)));
        let read = |f: &str| fs::read_to_string(format!("{y}/{f}")).unwrap();
        assert_eq!(fs::read_to_string(format!("{x}/truth_tree.tsv")).unwrap(), read("truth_tree.tsv"), "不是同一棵樹");
        let own = |r: &Rec| {
            let h = r["snv_hp"].to_lowercase();
            let n = |c: &str| r[&format!("{c}_{h}")].parse::<f64>().unwrap() as usize;
            (n("alt"), n("alt") + n("ref"))
        };
        let pass1: HashMap<String, (usize, usize)> = table(&format!("{x}/data_hp.tsv")).unwrap().iter().filter(|r| r["snv_hp"].starts_with("HP")).map(|r| (r["mutation_id"].clone(), own(r))).collect();
        // 第一段一條突變都沒有的 SNV 不在表裡：深度用這棵樹第一段的平均
        let mean = (pass1.values().map(|v| v.1).sum::<usize>() as f64 / pass1.len() as f64).round() as usize;
        let found = |m: &str| pass1.get(m).is_some_and(|v| v.0 >= min);
        let reads = read("reads.tsv");
        let side = sides(&reads, &found);
        let new: HashSet<&str> = side.iter().filter(|(m, v)| !found(m) && v.0 >= min).map(|x| x.0.as_str()).collect();
        let truth = table(&format!("{y}/truth.tsv")).unwrap();
        let clone: HashMap<&str, &str> = truth.iter().map(|t| (t["mutation_id"].as_str(), t["clone"].as_str())).collect();
        let mut size: HashMap<&str, usize> = HashMap::new();
        truth.iter().filter(|t| found(&t["mutation_id"])).for_each(|t| *size.entry(t["clone"].as_str()).or_default() += 1);
        let old = new.len();
        let new: HashSet<&str> = new.into_iter().filter(|m| !known || size.get(clone[m]).is_some_and(|n| *n >= 5)).collect();
        if known && new.len() == old {
            return None;
        }
        let ok = |m: &str| found(m) || new.contains(m);
        fs::create_dir_all(&z).unwrap();
        for f in ["pos.tsv", "truth.tsv"] {
            let t = read(f);
            let col = t.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
            fs::write(format!("{z}/{f}"), keep(&t, col, &ok)).unwrap();
        }
        let t = read("data_hp.tsv");
        let head: Vec<&str> = t.lines().next().unwrap().split('\t').collect();
        let at = |c: &str| head.iter().position(|x| x.trim() == c).unwrap();
        let (id, hp) = (at("mutation_id"), at("snv_hp"));
        let mut list = String::from("mutation_id\tdepth\tfirst\tside\n");
        let mut out = format!("{}\n", head.join("\t"));
        for r in t.lines().skip(1) {
            let mut v: Vec<String> = r.split('\t').map(String::from).collect();
            let m = v[id].clone();
            if !ok(&m) {
                continue;
            }
            let (alt, n) = side.get(&m).copied().unwrap_or_default();
            if !found(&m) {
                let h = v[hp].to_lowercase();
                v[at(&format!("alt_{h}"))] = alt.to_string();
                v[at(&format!("ref_{h}"))] = (n - alt).to_string();
            }
            list += &format!("{m}\t{}\t{}\t{n}\n", pass1.get(&m).map_or(mean, |x| x.1), found(&m) as u8);
            out += &format!("{}\n", v.join("\t"));
        }
        fs::write(format!("{z}/data_hp.tsv"), out).unwrap();
        fs::write(format!("{z}/found.tsv"), list).unwrap();
        // 沒蓋到任何已找到 SNV 的 read 不會被第二段留下
        let kept: String = reads.lines().enumerate().filter(|(i, l)| *i == 0 || l.split('\t').nth(2).unwrap().split(',').any(|x| found(x.split(':').next().unwrap()))).map(|x| format!("{}\n", x.1)).collect();
        fs::write(format!("{z}/reads.tsv"), trim_reads(&kept, &ok)).unwrap();
        fs::write(format!("{z}/truth_tree.tsv"), read("truth_tree.tsv")).unwrap();
        Some(new.len() as f64)
    });
    let seed: Vec<u64> = seed.into_iter().zip(&got).filter(|x| x.1.is_some()).map(|x| x.0).collect();
    let list: String = l.lines().enumerate().filter(|(i, x)| *i == 0 || seed.contains(&x.split('\t').next().unwrap().parse().unwrap())).map(|x| format!("{}\n", x.1)).collect();
    fs::write(format!("{DATA}/{}/list.tsv", a[2]), list).unwrap();
    println!("{} trees; SNVs added from the second pass: {:.1} per tree", seed.len(), got.iter().flatten().sum::<f64>() / seed.len() as f64);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn counts_only_reads_that_cover_a_found_snv() {
        // f、g 已找到，x、y 沒有。r1：f、x；r2：x、y（不會留下）；r3：f、g、x
        let r = "read_id\thap\tsnvs\nr1\tHP1\tf:1,x:1\nr2\tHP1\tx:1,y:1\nr3\tHP1\tf:0,g:1,x:0\n";
        let s = sides(r, &|m| m == "f" || m == "g");
        assert_eq!((s["x"], s["f"], s["g"]), ((1, 2), (0, 1), (1, 1)));
        assert!(!s.contains_key("y"));
    }
}
