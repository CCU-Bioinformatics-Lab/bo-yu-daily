//! 【不要再用】兩組的突變位置不同，合併後 read pair 互相矛盾、全被拆掉（LOG 12-25 10:12）。改用 deal。
//! alloc <第一段的組> <第二段的組> <輸出組> <all｜random｜vaf> <比例> <最少幾條突變 read> [jobs] [只做前 N 棵]
//! 同樣的第二段 read 總數，要平均分給所有 SNV，還是集中在一部分。兩組要是同一批樹。
//! 第一段的 read 全部保留；選到的 SNV 再加上第二段的 read。沒選到的只有第一段。`found.tsv` 有 `included` 欄：似然以「第一段看到」為條件。
//! 以 100 kb 窗為單位選（同一條 read 上的 SNV 不拆散）：random 隨機；vaf 依第一段的突變比例分 10 格，輪流從每一格挑一個 SNV 所在的窗。都不看真值。
use exp::mix::*;
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;

/// 選到 ≥ `want` 個 SNV 為止。`snv`＝(窗, 第一段突變比例)。
fn choose(snv: &[(String, f64)], want: usize, by_vaf: bool, r: &mut Rng) -> HashSet<String> {
    let mut size: HashMap<&str, usize> = HashMap::new();
    snv.iter().for_each(|x| *size.entry(&x.0).or_default() += 1);
    let mut bins: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    (0..snv.len()).for_each(|i| bins.entry(if by_vaf { ((snv[i].1 * 10.0) as usize).min(9) } else { 0 }).or_default().push(i));
    let mut bins: Vec<Vec<usize>> = bins.into_values().collect();
    for b in &mut bins {
        (1..b.len()).rev().for_each(|i| b.swap(i, r.below(i + 1)));
    }
    let (mut on, mut n) = (HashSet::new(), 0);
    while n < want && bins.iter().any(|b| !b.is_empty()) {
        for b in &mut bins {
            // 這一格還沒被選到的下一個 SNV
            while let Some(i) = b.pop() {
                if on.insert(snv[i].0.clone()) {
                    n += size[snv[i].0.as_str()];
                    break;
                }
            }
            if n >= want {
                break;
            }
        }
    }
    on
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mode, part, min): (&str, f64, usize) = (&a[3], a[4].parse().unwrap(), a[5].parse().unwrap());
    let jobs = a.get(6).map_or(8, |x| x.parse().unwrap());
    let first = a.get(7).map_or(usize::MAX, |x| x.parse().unwrap());
    let l = fs::read_to_string(format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    let deep = seeds(&a[1]).unwrap();
    let seed: Vec<u64> = seeds(&a[0]).unwrap().into_iter().filter(|s| deep.contains(s)).take(first).collect();
    let stat = parallel(&seed, jobs, |&s| {
        let (x, y, z) = (format!("{}/in", dir(&a[0], s)), format!("{}/in", dir(&a[1], s)), format!("{}/in", dir(&a[2], s)));
        let read = |d: &str, f: &str| fs::read_to_string(format!("{d}/{f}")).unwrap();
        assert_eq!(read(&x, "truth_tree.tsv"), read(&y, "truth_tree.tsv"), "不是同一棵樹");
        let win: HashMap<String, String> = table(&format!("{x}/pos.tsv")).unwrap().iter().map(|r| (r["mutation_id"].clone(), format!("{}:{}", r["chr"], r["pos"].trim().parse::<u64>().unwrap() / 100_000))).collect();
        let more: HashMap<String, Rec> = table(&format!("{y}/data_hp.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r)).collect();
        // 第一段找到、第二段也有這一列的 SNV
        let mut found: BTreeMap<String, (usize, usize)> = BTreeMap::new();
        for r in table(&format!("{x}/data_hp.tsv")).unwrap() {
            let h = r["snv_hp"].to_lowercase();
            if h == "na" || !more.get(&r["mutation_id"]).is_some_and(|m| m["snv_hp"] == r["snv_hp"]) {
                continue;
            }
            let n = |c: &str| r[&format!("{c}_{h}")].parse::<usize>().unwrap();
            if n("alt") >= min {
                found.insert(r["mutation_id"].clone(), (n("alt"), n("alt") + n("ref")));
            }
        }
        let snv: Vec<(String, f64)> = found.iter().map(|(m, (v, n))| (win[m].clone(), *v as f64 / *n as f64)).collect();
        let on = choose(&snv, (part * snv.len() as f64).round() as usize, mode == "vaf", &mut Rng::new(s ^ 0xA110C));
        let ok = |m: &str| found.contains_key(m);
        let picked = |m: &str| ok(m) && (mode == "all" || on.contains(&win[m]));
        fs::create_dir_all(&z).unwrap();
        for f in ["pos.tsv", "truth.tsv"] {
            fs::write(format!("{z}/{f}"), keep(&read(&x, f), 0, &ok)).unwrap();
        }
        let t = keep(&read(&x, "data_hp.tsv"), 0, &ok);
        let head: Vec<&str> = t.lines().next().unwrap().trim_end().split('\t').collect();
        let count = ["ref_counts", "alt_counts", "ref_hp1", "alt_hp1", "ref_hp2", "alt_hp2"];
        let t: String = t
            .lines()
            .enumerate()
            .map(|(i, l)| {
                let c: Vec<&str> = l.trim_end().split('\t').collect();
                let add = |j: usize| i > 0 && count.contains(&head[j]) && picked(c[0]);
                c.iter().enumerate().map(|(j, v)| if add(j) { (v.parse::<usize>().unwrap() + more[c[0]][head[j]].parse::<usize>().unwrap()).to_string() } else { v.to_string() }).collect::<Vec<_>>().join("\t") + "\n"
            })
            .collect();
        fs::write(format!("{z}/data_hp.tsv"), t).unwrap();
        let second = trim_reads(&read(&y, "reads.tsv"), &picked);
        let second = second.split_once('\n').map_or("", |x| x.1);
        fs::write(format!("{z}/reads.tsv"), trim_reads(&read(&x, "reads.tsv"), &ok) + second).unwrap();
        fs::write(format!("{z}/truth_tree.tsv"), read(&x, "truth_tree.tsv")).unwrap();
        let t: String = found.iter().map(|(m, (_, n))| format!("{m}\t{n}\t1\n")).collect();
        fs::write(format!("{z}/found.tsv"), format!("mutation_id\tdepth\tincluded\n{t}")).unwrap();
        let extra: usize = found.keys().filter(|m| picked(m)).map(|m| { let h = more[m]["snv_hp"].to_lowercase(); more[m][&format!("alt_{h}")].parse::<usize>().unwrap() + more[m][&format!("ref_{h}")].parse::<usize>().unwrap() }).sum();
        (found.len(), found.keys().filter(|m| picked(m)).count(), extra)
    });
    let list: String = l.lines().enumerate().filter(|(i, x)| *i == 0 || seed.contains(&x.split('\t').next().unwrap().parse().unwrap())).map(|x| format!("{}\n", x.1)).collect();
    fs::write(format!("{DATA}/{}/list.tsv", a[2]), list).unwrap();
    let n = stat.len() as f64;
    let m = |f: fn(&(usize, usize, usize)) -> usize| stat.iter().map(f).sum::<usize>() as f64;
    println!("{}: {n} trees, {:.1} SNVs found per tree, {:.1} deepened; second-pass reads on the SNV's own haplotype per found SNV {:.1}", a[2], m(|x| x.0) / n, m(|x| x.1) / n, m(|x| x.2) / m(|x| x.0));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn chooses_whole_windows() {
        // w1 有兩個 SNV；要 2 個時不會只拿半個窗
        let v: Vec<(String, f64)> = [("w1", 0.9), ("w1", 0.95), ("w2", 0.2), ("w3", 0.92)].iter().map(|x| (x.0.to_string(), x.1)).collect();
        let on = choose(&v, 4, false, &mut Rng::new(1));
        assert_eq!(on.len(), 3);
        // 依突變比例輪流：低的那格只有 w2，選 2 個以上時一定會選到
        for s in 0..20 {
            assert!(choose(&v, 2, true, &mut Rng::new(s)).contains("w2"));
        }
    }
}
