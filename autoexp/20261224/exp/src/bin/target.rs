//! target <發現用的組> <很深的組> <輸出組> [最少幾條突變 read 才算發現] [只做前 N 棵]
//! 兩段定序：第一段（例如 40×）找 SNV，第二段只對找到的 SNV 加深。兩組必須是同一批樹（同樣的 seed 與改法，只有深度不同）。
//! 只留第一段在自己 HP 上看到 ≥ N 條突變 read 的 SNV；`found.tsv` 記第一段的深度，讓似然知道「被看到」發生在第一段。
use exp::mix::*;
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
use std::fs;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let min: usize = a.get(3).map_or(1, |x| x.parse().unwrap());
    let first: usize = a.get(4).map_or(usize::MAX, |x| x.parse().unwrap());
    let l = fs::read_to_string(format!("{DATA}/{}/list.tsv", a[0])).unwrap();
    // 兩組拒絕的 seed 可能不同，只留兩邊都有的
    let deep = seeds(&a[1]).unwrap();
    let seed: Vec<u64> = seeds(&a[0]).unwrap().into_iter().filter(|s| deep.contains(s)).take(first).collect();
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
    let list: String = l.lines().enumerate().filter(|(i, x)| *i == 0 || seed.contains(&x.split('\t').next().unwrap().parse().unwrap())).map(|x| format!("{}\n", x.1)).collect();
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
