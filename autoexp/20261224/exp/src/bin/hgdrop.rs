//! hgdrop <bam[,bam…]> <data_hp.tsv> <het.tsv> <輸出.tsv> [同時幾個 samtools] [每幾個 SNV 取一個]
//! 從生殖系 het 量漏讀率：read 的單倍型用「其他」het 決定（≥ 2 個、≥ 70% 一致），再看這個 het 上讀到的是不是自己單倍型的鹼基。
//! 生殖系 het 每個細胞都有，和 clone 無關，所以量到的只有定序、比對與單倍型標錯。只讀 BAM；只看蓋到體細胞 SNV 的 read。
//! 分兩個方向：帶 ALT 的那條讀成 REF（對應體細胞突變漏讀）、帶 REF 的那條讀成 ALT。
use exp::{mix::dropout_from, *};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
#[path = "../bamline.rs"]
mod bamline;
use bamline::{bases, blocks};

/// 一條 read 在各 het 的投票（1、2 或 0）→ 每個 het 用其他 het 決定的單倍型
fn others(v: &[u8]) -> Vec<u8> {
    let n = [v.iter().filter(|x| **x == 1).count(), v.iter().filter(|x| **x == 2).count()];
    v.iter()
        .map(|&x| {
            let (a, b) = (n[0] - (x == 1) as usize, n[1] - (x == 2) as usize);
            let t = a + b;
            if x == 0 || t < 2 { 0 } else if a as f64 >= 0.7 * t as f64 { 1 } else if b as f64 >= 0.7 * t as f64 { 2 } else { 0 }
        })
        .collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(4).map_or(12, |x| x.parse().unwrap());
    let step: usize = a.get(5).map_or(1, |x| x.parse().unwrap());
    let mut snv: Vec<(String, i64)> = table(&a[1]).unwrap().iter().map(|r| {
        let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
        (f[3].to_string(), f[2].parse().unwrap())
    }).collect();
    snv.sort();
    let mut het: HashMap<String, Vec<(i64, u8, u8, bool)>> = HashMap::new(); // 位置、HP1、HP2、ALT 在 HP1
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (p, r, x) = (f[1].parse().unwrap(), f[2].as_bytes()[0], f[3].as_bytes()[0]);
        het.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (p, r, x, false) } else { (p, x, r, true) });
    }
    het.values_mut().for_each(|v| v.sort());
    let bam: Vec<&str> = a[0].split(',').collect();
    let work: Vec<(usize, &(String, i64))> = (0..bam.len()).flat_map(|b| snv.iter().step_by(step).map(move |s| (b, s))).collect();
    // (染色體, het 編號, 單倍型) → 每條 read 有沒有讀到自己的鹼基
    let out: Vec<Vec<(String, usize, u8, bool)>> = parallel(&work, jobs, |(b, (c, p))| {
        let h = &het[c];
        let mut o = vec![];
        let mut ch = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", bam[*b], &format!("{c}:{p}-{p}")]).stdout(Stdio::piped()).spawn().unwrap();
        for l in BufReader::new(ch.stdout.take().unwrap()).lines() {
            let l = l.unwrap();
            let f: Vec<&str> = l.splitn(12, '\t').collect();
            let start: i64 = f[3].parse().unwrap();
            let (bl, end) = blocks(start, f[5]);
            let (i, j) = (h.partition_point(|y| y.0 < start), h.partition_point(|y| y.0 < end));
            let v: Vec<u8> = bases(f[9].as_bytes(), &bl, h[i..j].iter().map(|y| y.0)).zip(&h[i..j]).map(|(q, y)| if q == Some(y.1) { 1 } else if q == Some(y.2) { 2 } else { 0 }).collect();
            for (k, hp) in others(&v).into_iter().enumerate().filter(|x| x.1 > 0) {
                o.push((format!("{b}:{}", f[0]), i + k, hp, v[k] == hp));
            }
        }
        assert!(ch.wait().unwrap().success());
        o
    });
    // 同一條 read 蓋到兩個取樣的 SNV 時只算一次
    let mut seen: HashSet<(&str, &str, usize)> = HashSet::new();
    let mut cnt: BTreeMap<(&str, usize, u8), (usize, usize)> = BTreeMap::new();
    for ((_, (c, _)), o) in work.iter().zip(&out) {
        for (name, i, hp, ok) in o {
            if seen.insert((c, name, *i)) {
                let x = cnt.entry((c, *i, *hp)).or_default();
                x.0 += *ok as usize;
                x.1 += 1;
            }
        }
    }
    let mut t = String::from("chr\tpos\thp\tcarries\town\ttotal\n");
    let mut by: [Vec<(usize, usize)>; 2] = [vec![], vec![]];
    for ((c, i, hp), (x, n)) in &cnt {
        let y = het[*c][*i];
        let alt = (*hp == 1) == y.3;
        t += &format!("{c}\t{}\t{hp}\t{}\t{x}\t{n}\n", y.0, ["REF", "ALT"][alt as usize]);
        by[alt as usize].push((*x, *n));
    }
    std::fs::write(&a[3], t).unwrap();
    for (k, v) in by.iter().enumerate() {
        let deep: Vec<(usize, usize)> = v.iter().copied().filter(|x| x.1 >= 10).collect();
        let n: usize = deep.iter().map(|x| x.1).sum();
        let low = deep.iter().filter(|x| (x.0 as f64) < 0.8 * x.1 as f64).count();
        let (m, s) = dropout_from(&deep);
        println!("haplotype carrying {}\tsites {}\treads {n}\tsites below 0.8 {low}\tdropout mean {m:.5} sd {s:.5}", ["REF", "ALT"][k], deep.len());
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_site_never_votes_for_itself() {
        // 三個 HP1、一個 HP2：HP2 那個由另外三個決定是 HP1；每個 HP1 剩 2 比 1 = 67% < 70%，不判
        assert_eq!(super::others(&[1, 1, 1, 2]), [0, 0, 0, 1]);
        assert_eq!(super::others(&[1, 1, 1, 0]), [1, 1, 1, 0]);
        assert_eq!(super::others(&[1, 2]), [0, 0]);
    }
}
