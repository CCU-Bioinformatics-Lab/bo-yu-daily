//! target <發現用的組> <很深的組> <輸出組> [最少幾條突變 read 才算發現] [只做前 N 棵]
//! 兩段定序：第一段（例如 40×）找 SNV，第二段只對找到的 SNV 加深。兩組必須是同一批樹（同樣的 seed 與改法，只有深度不同）。
//! 只留第一段在自己 HP 上看到 ≥ N 條突變 read 的 SNV；`found.tsv` 記第一段的深度，讓似然知道「被看到」發生在第一段。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
use std::fs;

/// 留下指定欄在名單裡的列。
fn keep(text: &str, col: usize, ok: &dyn Fn(&str) -> bool) -> String {
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        if i == 0 || ok(l.split('\t').nth(col).unwrap_or("").trim()) {
            o += l;
            o.push('\n');
        }
    }
    o
}

/// reads.tsv 逐條 read 去掉不在名單的 SNV；只剩一個的仍算在 data_hp 的讀數裡，不必列。
fn trim_reads(text: &str, ok: &dyn Fn(&str) -> bool) -> String {
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        if i == 0 {
            o += &format!("{l}\n");
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        let v: Vec<&str> = f[2].trim().split(',').filter(|x| ok(x.split_once(':').unwrap().0)).collect();
        if v.len() > 1 {
            o += &format!("{}\t{}\t{}\n", f[0], f[1], v.join(","));
        }
    }
    o
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let min: usize = a.get(3).map_or(1, |x| x.parse().unwrap());
    let first: usize = a.get(4).map_or(usize::MAX, |x| x.parse().unwrap());
    let l = fs::read_to_string(format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    let seed: Vec<u64> = l.lines().skip(1).take(first).map(|x| x.split('\t').next().unwrap().parse().unwrap()).collect();
    let lost = parallel(&seed, 16, |&s| {
        let (x, y, z) = (format!("{}/in", dir(&a[0], s)), format!("{}/in", dir(&a[1], s)), format!("{}/in", dir(&a[2], s)));
        let read = |f: &str| fs::read_to_string(format!("{y}/{f}")).unwrap();
        assert_eq!(fs::read_to_string(format!("{x}/truth_tree.tsv")).unwrap(), read("truth_tree.tsv"), "不是同一棵樹");
        let mut found: HashMap<String, usize> = HashMap::new();
        for r in table(&format!("{x}/data_hp.tsv")).unwrap() {
            let h = match r["snv_hp"].as_str() {
                "HP1" => "hp1",
                "HP2" => "hp2",
                _ => continue,
            };
            let n = |c: &str| r[&format!("{c}_{h}")].parse::<f64>().unwrap() as usize;
            if n("alt") >= min {
                found.insert(r["mutation_id"].clone(), n("alt") + n("ref"));
            }
        }
        let ok = |m: &str| found.contains_key(m);
        fs::create_dir_all(&z).unwrap();
        let all = table(&format!("{y}/truth.tsv")).unwrap().len();
        for f in ["data_hp.tsv", "pos.tsv", "truth.tsv"] {
            let t = read(f);
            let col = t.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
            fs::write(format!("{z}/{f}"), keep(&t, col, &ok)).unwrap();
        }
        fs::write(format!("{z}/reads.tsv"), trim_reads(&read("reads.tsv"), &ok)).unwrap();
        fs::write(format!("{z}/truth_tree.tsv"), read("truth_tree.tsv")).unwrap();
        let mut v: Vec<_> = found.iter().collect();
        v.sort();
        let t: Vec<String> = v.iter().map(|x| format!("{}\t{}", x.0, x.1)).collect();
        fs::write(format!("{z}/found.tsv"), format!("mutation_id\tdepth\n{}\n", t.join("\n"))).unwrap();
        (all - found.len()) as f64
    });
    let list: String = l.lines().take(seed.len() + 1).map(|x| format!("{x}\n")).collect();
    fs::write(format!("{DATA}/{}/list.tsv", a[2]), list).unwrap();
    println!("{} trees; SNVs not found in the first pass: {:.1} per tree", seed.len(), lost.iter().sum::<f64>() / seed.len() as f64);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn drops_unseen_snvs() {
        let ok = |m: &str| m != "m2";
        assert_eq!(trim_reads("read_id\thap\tsnvs\nr1\tHP1\tm1:1,m2:0,m3:1\nr2\tHP1\tm1:1,m2:0\n", &ok), "read_id\thap\tsnvs\nr1\tHP1\tm1:1,m3:1\n");
        assert_eq!(keep("a\tb\nx\tm1\ny\tm2\n", 1, &ok), "a\tb\nx\tm1\n");
    }
}
