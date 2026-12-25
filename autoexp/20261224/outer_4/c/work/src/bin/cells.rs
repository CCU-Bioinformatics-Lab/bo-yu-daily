//! cells <HG008 資料夾>:<arm> <cand_calls.tsv.gz> <CCF 上限>：低 CCF 的 SNV 是「同一群細胞共有」（clone）還是各自散在不同細胞（尾巴）。
//! 單細胞只當驗證。兩個 SNV 的重疊＝共同細胞數 ÷ 較少那個的細胞數。
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
use tailtest::*;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (d, arm) = a[0].rsplit_once(':').unwrap();
    let top: f64 = a[2].parse().unwrap();
    let group: HashMap<String, String> = table(&format!("{d}/{arm}/clusters.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["cluster_id"].clone())).collect();
    let mut low: Vec<(String, String, f64)> = vec![];
    for r in table(&format!("{d}/in/data_hp.tsv")).unwrap() {
        let h = match r["snv_hp"].as_str() { "HP1" => "hp1", "HP2" => "hp2", _ => continue };
        let n = |c: &str| r[&format!("{c}_{h}")].parse::<f64>().unwrap();
        let f = n("alt") / (n("alt") + n("ref"));
        if f < top && f > 0.0 {
            let m = &r["mutation_id"];
            let v: Vec<&str> = m.split('_').collect();
            low.push((format!("{}\t{}", v[0], v[1]), group.get(m).cloned().unwrap_or("-".into()), f));
        }
    }
    let want: HashSet<&str> = low.iter().map(|x| x.0.as_str()).collect();
    let mut cells: HashMap<String, HashSet<String>> = HashMap::new();
    let mut z = Command::new("zcat").arg(&a[1]).stdout(Stdio::piped()).spawn().unwrap();
    for l in BufReader::new(z.stdout.take().unwrap()).lines().map_while(Result::ok) {
        let mut f = l.splitn(4, '\t');
        let (c, chr, pos) = (f.next().unwrap(), f.next().unwrap_or(""), f.next().unwrap_or(""));
        let k = format!("{chr}\t{pos}");
        if want.contains(k.as_str()) {
            cells.entry(k).or_default().insert(c.to_string());
        }
    }
    z.wait().unwrap();
    let v: Vec<&(String, String, f64)> = low.iter().filter(|x| cells.get(&x.0).is_some_and(|c| c.len() >= 3)).collect();
    println!("SNVs with CCF < {top}: {}, seen in >= 3 cells: {}", low.len(), v.len());
    let mut up: Vec<usize> = (0..v.len()).collect();
    fn find(up: &mut [usize], mut x: usize) -> usize { while up[x] != x { up[x] = up[up[x]]; x = up[x]; } x }
    let (mut same, mut nest, mut apart, mut mid) = (0, 0, 0, 0);
    for i in 0..v.len() {
        for j in 0..i {
            let (x, y) = (&cells[&v[i].0], &cells[&v[j].0]);
            let n = x.intersection(y).count() as f64;
            let (small, all) = (n / x.len().min(y.len()) as f64, n / x.union(y).count() as f64);
            if all >= 0.5 { same += 1; let (p, q) = (find(&mut up, i), find(&mut up, j)); up[p] = q } else if small >= 0.7 { nest += 1 } else if small <= 0.1 { apart += 1 } else { mid += 1 }
        }
    }
    println!("pairs: same cells {same}, nested {nest}, disjoint {apart}, in between {mid}");
    let mut by: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..v.len() { let r = find(&mut up, i); by.entry(r).or_default().push(i) }
    let mut g: Vec<Vec<usize>> = by.into_values().collect();
    g.sort_by_key(|x| std::cmp::Reverse(x.len()));
    for x in g.iter().take(12) {
        let mut c: HashMap<&str, usize> = HashMap::new();
        x.iter().for_each(|&i| *c.entry(&v[i].1).or_default() += 1);
        let mut c: Vec<_> = c.into_iter().collect();
        c.sort();
        println!("shared-cell set: {} SNVs, mean CCF {:.3}, mean cells {:.1}, bulk clusters {c:?}", x.len(), x.iter().map(|&i| v[i].2).sum::<f64>() / x.len() as f64, x.iter().map(|&i| cells[&v[i].0].len()).sum::<usize>() as f64 / x.len() as f64);
    }
    println!("sets of >= 5 SNVs hold {} SNVs, sets of 1-2 hold {}", g.iter().filter(|x| x.len() >= 5).map(|x| x.len()).sum::<usize>(), g.iter().filter(|x| x.len() <= 2).map(|x| x.len()).sum::<usize>());
}
