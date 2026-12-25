//! hgshare <tumor bam[,bam…]> <normal bam> <het.tsv> <hgreads 的 data_hp.tsv> <輸出.tsv> <最多幾個窗> <同時幾個>
//! 隨機的 1+1 窗（± 10 kb），每條 HP 只用甲基化分兩群；用正常組織的狀態定哪邊是衍生的，輸出衍生那邊的 read 比例。
//! 跟著 clone 走的話，比例應集中在子群的 CCF；同一個窗也印 SNV 的突變 read 比例當對照。
use exp::*;
#[path = "../bam.rs"]
mod bam;
#[path = "../methsplit.rs"]
mod methsplit;
use methsplit::*;
use std::collections::BTreeMap;

const WIN: i64 = 10_000;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (most, jobs) = (a[5].parse::<usize>().unwrap(), a[6].parse::<usize>().unwrap());
    let het = bam::het(&a[2]);
    let mut w: Vec<(String, i64)> = table(&a[3])
        .unwrap()
        .iter()
        .filter(|r| {
            let g = |c: &str| r[c].parse::<f64>().unwrap();
            g("ref_hp1") + g("alt_hp1") >= 10.0 && g("ref_hp2") + g("alt_hp2") >= 10.0
        })
        .map(|r| {
            let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
            (f[3].to_string(), f[2].parse().unwrap())
        })
        .collect();
    let mut g = Rng::new(11);
    for i in (1..w.len()).rev() {
        w.swap(i, g.below(i + 1));
    }
    w.truncate(most);
    let rows: Vec<Vec<String>> = parallel(&w, jobs, |(c, p)| {
        let v: Vec<bam::Read> = a[0].split(',').flat_map(|b| bam::region(b, c, p - WIN, p + WIN, &het)).collect();
        let mut normal: BTreeMap<i64, (usize, usize)> = BTreeMap::new();
        for x in bam::region(&a[1], c, p - WIN, p + WIN, &het) {
            for y in x.cpg.range(p - WIN..p + WIN).filter(|y| !(0.2..0.8).contains(y.1)) {
                let e = normal.entry(*y.0).or_default();
                e.0 += (*y.1 >= 0.8) as usize;
                e.1 += 1;
            }
        }
        let mut o = vec![];
        for hp in 1..=2u8 {
            let mut m: BTreeMap<i64, Call> = BTreeMap::new();
            for (i, x) in v.iter().enumerate().filter(|x| x.1.hp == hp) {
                x.cpg.range(p - WIN..p + WIN).filter(|y| !(0.2..0.8).contains(y.1)).for_each(|y| m.entry(*y.0).or_default().push((i, *y.1 >= 0.8)));
            }
            let covered = m.values().filter(|x| x.len() >= 12).count();
            m.retain(|_, x| two_state(x));
            let k: Vec<(i64, Call)> = m.into_iter().collect();
            let b = block(&k);
            let s = sides(&k, &b);
            // 正常組織裡一致的 CpG，和「那一邊」狀態相同的個數
            let (mut like, mut told) = (0, 0);
            for &(j, d) in &b {
                if let Some(&(x, n)) = normal.get(&k[j].0) {
                    if n >= 8 && (x * 5 >= n * 4 || x * 5 <= n) {
                        told += 1;
                        like += ((x * 2 > n) == d) as usize;
                    }
                }
            }
            let up = s.values().filter(|x| **x).count();
            // 多數 CpG 和正常相同的那邊＝祖先；衍生＝另一邊
            let derived = if told < 3 || (like * 5 < told * 4 && like * 5 > told) { -1.0 } else { (if like * 2 > told { s.len() - up } else { up }) as f64 / s.len() as f64 };
            o.push(format!("{c}\t{p}\t{hp}\t{covered}\t{}\t{}\t{}\t{told}\t{like}\t{derived:.3}", k.len(), b.len(), s.len()));
        }
        o
    });
    let rows: Vec<String> = rows.into_iter().flatten().collect();
    std::fs::write(&a[4], format!("chr\tpos\thp\tcpgs\ttwo_state\tblock\treads\ttold\tlike_normal\tderived\n{}\n", rows.join("\n"))).unwrap();
    let f: Vec<Vec<f64>> = rows.iter().map(|r| r.split('\t').skip(3).map(|x| x.parse().unwrap()).collect()).collect();
    let split: Vec<&Vec<f64>> = f.iter().filter(|x| x[2] >= 3.0 && x[3] >= 12.0).collect();
    let d: Vec<f64> = split.iter().map(|x| x[6]).filter(|x| *x >= 0.0).collect();
    println!("{} haplotype windows; {} have a split; direction known for {}", f.len(), split.len(), d.len());
    let hist = |v: &[f64]| (0..20).map(|i| v.iter().filter(|x| (**x * 20.0).min(19.0) as usize == i).count().to_string()).collect::<Vec<_>>().join(" ");
    println!("derived share, 20 bins 0-1: {}", hist(&d));
    let alt: Vec<f64> = table(&a[3])
        .unwrap()
        .iter()
        .filter_map(|r| {
            let h = match r["snv_hp"].as_str() { "HP1" => 1, "HP2" => 2, _ => return None };
            let g = |c: &str| r[&format!("{c}_hp{h}")].parse::<f64>().unwrap();
            let n = g("alt") + g("ref");
            (n >= 12.0).then(|| g("alt") / n)
        })
        .collect();
    println!("SNV alt share,  20 bins 0-1: {}", hist(&alt));
}
