//! deal <很深的組> <輸出組字首> <第一段比例> <第二段平均比例> <加深的 SNV 比例> <最少幾條突變 read> [jobs] [只做前 N 棵]
//! 同樣的第二段 read 總數，要平均分給所有 SNV，還是集中在一部分。只用一份很深的資料（SNV 位置一致），每條 read 抽一個亂數決定分到哪一段：
//! u < 第一段比例 → 第一段；接下來的 → 第二段。輸出三組，第一段完全相同，第二段 read 期望總數相同：
//! `<字首>a` 全部 SNV 都加深（平均比例）；`<字首>r` 隨機挑一部分（以 100 kb 窗為單位）加深到 平均比例／加深的比例；`<字首>v` 依第一段突變比例分 10 格輪流挑。
//! 挑選不看真值。`found.tsv` 有 `included` 欄：讀數包含第一段，似然以第一段看到為條件。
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

const COL: [&str; 4] = ["ref_hp1", "alt_hp1", "ref_hp2", "alt_hp2"];
/// 每條 read 的亂數落在哪裡：第一段的界線、平均加深的界線、集中加深的界線。
struct Cut(f64, f64, f64);

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let num = |i: usize| a[i].parse::<f64>().unwrap();
    let (part, min) = (num(4), num(5) as usize);
    let cut = Cut(num(2), num(2) + num(3), num(2) + num(3) / part);
    assert!(cut.2 <= 1.0 + 1e-9, "read 不夠分");
    let jobs = a.get(6).map_or(8, |x| x.parse().unwrap());
    let first = a.get(7).map_or(usize::MAX, |x| x.parse().unwrap());
    let l = fs::read_to_string(format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    let seed: Vec<u64> = seeds(&a[0]).unwrap().into_iter().take(first).collect();
    let out = ["a", "r", "v"];
    let stat = parallel(&seed, jobs, |&s| {
        let y = format!("{}/in", dir(&a[0], s));
        let read = |f: &str| fs::read_to_string(format!("{y}/{f}")).unwrap();
        let win: HashMap<String, String> = table(&format!("{y}/pos.tsv")).unwrap().iter().map(|r| (r["mutation_id"].clone(), format!("{}:{}", r["chr"], r["pos"].trim().parse::<u64>().unwrap() / 100_000))).collect();
        let t = table(&format!("{y}/data_hp.tsv")).unwrap();
        // 每個 SNV、每一欄：[第一段, 平均加深, 集中加深] 的讀數
        let mut n: HashMap<&str, [[usize; 3]; 4]> = HashMap::new();
        let mut left: HashMap<&str, [usize; 4]> = HashMap::new();
        for r in &t {
            assert!(r["ref_unphased"].trim() == "0" && r["alt_unphased"].trim() == "0", "沒有處理分不出 HP 的 read");
            left.insert(&r["mutation_id"], COL.map(|c| r[c].parse().unwrap()));
            n.insert(&r["mutation_id"], [[0; 3]; 4]);
        }
        let mut rng = Rng::new(s ^ 0xDEA1);
        let put = |c: &mut [usize; 3], u: f64| {
            c[0] += (u < cut.0) as usize;
            c[1] += (u >= cut.0 && u < cut.1) as usize;
            c[2] += (u >= cut.0 && u < cut.2) as usize;
        };
        // 蓋到多個 SNV 的 read：整條一起分
        let whole = read("reads.tsv");
        let mut lot: Vec<f64> = vec![];
        for r in whole.lines().skip(1) {
            let f: Vec<&str> = r.split('\t').collect();
            let u = rng.unit();
            lot.push(u);
            for x in f[2].trim().split(',') {
                let (m, alt) = x.split_once(':').unwrap();
                let j = 2 * (f[1] == "HP2") as usize + (alt == "1") as usize;
                let l = left.get_mut(m).unwrap();
                l[j] = l[j].checked_sub(1).expect("reads.tsv 比 data_hp.tsv 多");
                put(&mut n.get_mut(m).unwrap()[j], u);
            }
        }
        // 其餘只蓋到一個 SNV 的 read
        for r in &t {
            let m = r["mutation_id"].as_str();
            for j in 0..4 {
                (0..left[m][j]).for_each(|_| put(&mut n.get_mut(m).unwrap()[j], rng.unit()));
            }
        }
        let own = |m: &str, h: &str, k: usize| {
            let j = 2 * (h == "HP2") as usize;
            (n[m][j + 1][k], n[m][j][k] + n[m][j + 1][k])
        };
        let found: BTreeMap<&str, (usize, usize, &str)> =
            t.iter().filter(|r| r["snv_hp"].starts_with("HP")).map(|r| (r["mutation_id"].as_str(), own(&r["mutation_id"], &r["snv_hp"], 0), r["snv_hp"].as_str())).filter(|x| x.1 .0 >= min).map(|x| (x.0, (x.1 .0, x.1 .1, x.2))).collect();
        let snv: Vec<(String, f64)> = found.iter().map(|(m, x)| (win[*m].clone(), x.0 as f64 / x.1 as f64)).collect();
        let want = (part * snv.len() as f64).round() as usize;
        let ok = |m: &str| found.contains_key(m);
        let head = read("data_hp.tsv").lines().next().unwrap().trim_end().to_string();
        let mut extra = vec![];
        for (o, name) in out.iter().enumerate() {
            let on = if o == 0 { HashSet::new() } else { choose(&snv, want, o == 2, &mut Rng::new(s ^ 0xA110C)) };
            let pick = |m: &str| ok(m) && (o == 0 || on.contains(&win[m]));
            let (k, end) = if o == 0 { (1, cut.1) } else { (2, cut.2) };
            let z = format!("{}/in", dir(&format!("{}{name}", a[1]), s));
            fs::create_dir_all(&z).unwrap();
            for f in ["pos.tsv", "truth.tsv"] {
                fs::write(format!("{z}/{f}"), keep(&read(f), 0, &ok)).unwrap();
            }
            let mut d = head.clone() + "\n";
            for r in t.iter().filter(|r| ok(&r["mutation_id"])) {
                let m = r["mutation_id"].as_str();
                let c: Vec<usize> = (0..4).map(|j| n[m][j][0] + if pick(m) { n[m][j][k] } else { 0 }).collect();
                let v: Vec<String> = head.split('\t').map(|h| match h {
                    "ref_counts" => (c[0] + c[2]).to_string(),
                    "alt_counts" => (c[1] + c[3]).to_string(),
                    h => COL.iter().position(|x| *x == h).map_or_else(|| r[h].trim().to_string(), |j| c[j].to_string()),
                }).collect();
                d += &(v.join("\t") + "\n");
            }
            fs::write(format!("{z}/data_hp.tsv"), d).unwrap();
            // 第一段的 read 看得到所有找到的 SNV；第二段的 read 只看得到加深的 SNV
            let some = |lo: f64, hi: f64| whole.lines().enumerate().filter(|(i, _)| *i == 0 || (lot[i - 1] >= lo && lot[i - 1] < hi)).map(|x| format!("{}\n", x.1)).collect::<String>();
            let two = trim_reads(&some(cut.0, end), &pick);
            fs::write(format!("{z}/reads.tsv"), trim_reads(&some(0.0, cut.0), &ok) + two.split_once('\n').map_or("", |x| x.1)).unwrap();
            fs::write(format!("{z}/truth_tree.tsv"), read("truth_tree.tsv")).unwrap();
            let f: String = found.iter().map(|(m, x)| format!("{m}\t{}\t1\n", x.1)).collect();
            fs::write(format!("{z}/found.tsv"), format!("mutation_id\tdepth\tincluded\n{f}")).unwrap();
            extra.push((found.keys().filter(|m| pick(m)).count(), found.iter().filter(|x| pick(x.0)).map(|(m, x)| own(m, x.2, k).1).sum::<usize>()));
        }
        (found.len(), extra)
    });
    let list: String = l.lines().enumerate().filter(|(i, x)| *i == 0 || seed.contains(&x.split('\t').next().unwrap().parse().unwrap())).map(|x| format!("{}\n", x.1)).collect();
    let (n, all) = (stat.len() as f64, stat.iter().map(|x| x.0).sum::<usize>() as f64);
    for (o, name) in out.iter().enumerate() {
        fs::write(format!("{DATA}/{}{name}/list.tsv", a[1]), &list).unwrap();
        println!("{}{name}: {n} trees, {:.1} SNVs found, {:.1} deepened per tree; second-pass reads per found SNV on its own haplotype {:.1}", a[1], all / n, stat.iter().map(|x| x.1[o].0).sum::<usize>() as f64 / n, stat.iter().map(|x| x.1[o].1).sum::<usize>() as f64 / all);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn chooses_whole_windows() {
        let v: Vec<(String, f64)> = [("w1", 0.9), ("w1", 0.95), ("w2", 0.2), ("w3", 0.92)].iter().map(|x| (x.0.to_string(), x.1)).collect();
        assert_eq!(choose(&v, 4, false, &mut Rng::new(1)).len(), 3);
        for s in 0..20 {
            assert!(choose(&v, 2, true, &mut Rng::new(s)).contains("w2"));
        }
    }
}
