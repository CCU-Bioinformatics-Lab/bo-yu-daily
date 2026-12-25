//! src1 <site_groups.tsv> <data_hp.tsv> <het.tsv> <bam> <輸出 tsv>
//! 真實 read：同一群 SNV 的突變比例為什麼比二項分布散？逐條 read 取出 股、起訖點、單倍型證據、SNV 位點的鹼基，分別算散度。
use std::collections::HashMap;
use std::io::Write;
use std::process::Command;
fn blocks(start: i64, cigar: &str) -> (Vec<(i64, usize, i64)>, i64) {
    let (mut q, mut r, mut n, mut o) = (0usize, start, 0i64, vec![]);
    for c in cigar.bytes() {
        if c.is_ascii_digit() { n = n * 10 + (c - b'0') as i64; continue; }
        match c {
            b'M' | b'=' | b'X' => { o.push((r, q, n)); q += n as usize; r += n; }
            b'I' | b'S' => q += n as usize,
            b'D' | b'N' => r += n,
            _ => {}
        }
        n = 0;
    }
    (o, r)
}
fn at(seq: &[u8], b: &[(i64, usize, i64)], p: i64) -> Option<u8> {
    let i = b.partition_point(|x| x.0 + x.2 <= p);
    (i < b.len() && b[i].0 <= p).then(|| seq[b[i].1 + (p - b[i].0) as usize])
}
struct R { rev: bool, s: i64, e: i64, alt: i8, h1: i32, h2: i32, dup: bool }
fn chi(v: &[(f64, f64)]) -> (f64, f64, f64, usize, f64) {
    let v: Vec<_> = v.iter().filter(|x| x.1 >= 5.0).collect();
    let (a, n) = v.iter().fold((0.0, 0.0), |s, x| (s.0 + x.0, s.1 + x.1));
    let p = a / n;
    let t: Vec<f64> = v.iter().map(|x| (x.0 - x.1 * p).powi(2) / (x.1 * p * (1.0 - p))).collect();
    let m = t.len() as f64;
    let c = t.iter().sum::<f64>() / (m - 1.0);
    let se = (t.iter().map(|x| (x - c).powi(2)).sum::<f64>() / m / (m - 1.0)).sqrt();
    (p, c, se, v.len(), n / m)
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let rd = |f: &str| std::fs::read_to_string(f).unwrap();
    let full = [8.0, 45.0, 18.0, 32.0, 16.0];
    let mut hp: HashMap<String, String> = HashMap::new();
    for l in rd(&a[1]).lines().skip(1) { let c: Vec<_> = l.split('\t').collect(); hp.insert(c[0].into(), c[8].into()); }
    let mut het: HashMap<String, Vec<(i64, u8, u8, u8)>> = HashMap::new();
    for l in rd(&a[2]).lines() {
        let c: Vec<_> = l.split('\t').collect();
        if c[2].len() == 1 && c[3].len() == 1 && (c[4] == "0|1" || c[4] == "1|0") {
            het.entry(c[0].into()).or_default().push((c[1].parse().unwrap(), c[2].as_bytes()[0], c[3].as_bytes()[0], if c[4] == "1|0" { 1 } else { 2 }));
        }
    }
    let mut out = std::fs::File::create(&a[4]).unwrap();
    writeln!(out, "snv\thp\trev\tstart\tend\talt\th1\th2\tdup").unwrap();
    let mut t: Vec<Vec<(f64, f64)>> = vec![vec![]; 9];
    let (mut opp, mut same, mut nr) = (0, 0, 0);
    let mut lens = vec![];
    for l in rd(&a[0]).lines().skip(1) {
        let c: Vec<_> = l.split('\t').collect();
        let n: Vec<f64> = (5..10).map(|i| c[i].trim().parse().unwrap()).collect();
        if n[1] < full[1] / 4.0 || (0..5).any(|i| i != 1 && n[i] >= full[i] / 4.0) { continue; }
        let id = format!("{}_{}_{}_{}", c[0], c[1], c[2], c[3]);
        let Some(h) = hp.get(&id).filter(|h| *h != "NA") else { continue };
        let pos: i64 = c[1].parse().unwrap();
        let o = Command::new("samtools").args(["view", "-F", "0x904", "-q", "20", &a[3], &format!("{}:{}-{}", c[0], pos, pos)]).output().unwrap().stdout;
        let hs = &het[c[0]];
        let mut rs: Vec<R> = vec![];
        for r in String::from_utf8(o).unwrap().lines() {
            let f: Vec<_> = r.splitn(12, '\t').collect();
            let (s, flag): (i64, u32) = (f[3].parse().unwrap(), f[1].parse().unwrap());
            let (b, e) = blocks(s, f[5]);
            let q = f[9].as_bytes();
            let (mut h1, mut h2) = (0, 0);
            for x in &hs[hs.partition_point(|x| x.0 < s)..hs.partition_point(|x| x.0 < e)] {
                if x.0 == pos { continue; }
                match at(q, &b, x.0) {
                    Some(y) if y == x.2 => if x.3 == 1 { h1 += 1 } else { h2 += 1 },
                    Some(y) if y == x.1 => if x.3 == 1 { h2 += 1 } else { h1 += 1 },
                    _ => {}
                }
            }
            let alt = match at(q, &b, pos) { Some(y) if y == c[3].as_bytes()[0] => 1, Some(y) if y == c[2].as_bytes()[0] => 0, None => -1, _ => -2 };
            rs.push(R { rev: flag & 16 > 0, s, e, alt, h1, h2, dup: false });
        }
        for i in 0..rs.len() { for j in 0..i {
            if (rs[i].s - rs[j].s).abs() <= 200 && (rs[i].e - rs[j].e).abs() <= 200 {
                if rs[i].rev != rs[j].rev { opp += 1 } else { same += 1 }
                rs[i].dup = true;
            }
        } }
        nr += rs.len();
        lens.extend(rs.iter().map(|r| r.e - r.s));
        for r in &rs { writeln!(out, "{id}\t{h}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.rev as u8, r.s, r.e, r.alt, r.h1, r.h2, r.dup as u8).unwrap(); }
        let one = h == "HP1";
        let own = |r: &R| if one { (r.h1, r.h2) } else { (r.h2, r.h1) };
        let loose = |r: &R| { let (x, y) = own(r); x + y >= 2 && x as f64 >= 0.7 * (x + y) as f64 };
        let strict = |r: &R| { let (x, y) = own(r); x + y >= 10 && x as f64 >= 0.95 * (x + y) as f64 };
        let cnt = |f: &dyn Fn(&R) -> bool| { let v: Vec<_> = rs.iter().filter(|r| r.alt >= 0 && f(r)).collect(); (v.iter().filter(|r| r.alt == 1).count() as f64, v.len() as f64) };
        t[0].push(cnt(&|_| true));
        t[1].push(cnt(&|r| loose(r)));
        t[2].push(cnt(&|r| strict(r)));
        t[3].push(cnt(&|r| loose(r) && !r.dup));
        t[4].push(cnt(&|r| loose(r) && !r.rev));
        t[5].push(cnt(&|r| loose(r) && r.rev));
        t[6].push(cnt(&|r| loose(r) && r.e - r.s >= 20000));
        t[7].push(cnt(&|r| loose(r) && r.e - r.s < 20000));
        // HP 平衡：突變那條 HP 的 read 占兩條 HP 的比例
        let (x, y) = (rs.iter().filter(|r| loose(r)).count() as f64, rs.iter().filter(|r| { let (x, y) = own(r); x + y >= 2 && y as f64 >= 0.7 * (x + y) as f64 }).count() as f64);
        t[8].push((x, x + y));
    }
    lens.sort();
    println!("reads {nr}\tmedian span {}\tpairs with both ends within 200 bp: opposite strand {opp}, same strand {same}", lens[lens.len() / 2]);
    println!("set\tVAF\tchi2/df\tSE\tSNVs\tmean depth");
    for (n, v) in ["all reads", "SNV HP loose", "SNV HP strict (>=10 het, 95%)", "loose, one read per molecule", "loose, forward", "loose, reverse", "loose, span >= 20 kb", "loose, span < 20 kb", "HP balance"].iter().zip(&t) {
        let r = chi(v);
        println!("{n}\t{:.3}\t{:.2}\t{:.2}\t{}\t{:.0}", r.0, r.1, r.2, r.3, r.4);
    }
    // 兩股的差異：每個 SNV 前向與反向比例的差，標準化後平方的平均（1 = 兩股一樣）
    let z: Vec<f64> = t[4].iter().zip(&t[5]).filter(|(f, r)| f.1 >= 5.0 && r.1 >= 5.0).filter_map(|(f, r)| { let p = (f.0 + r.0) / (f.1 + r.1); (p > 0.0 && p < 1.0).then(|| (f.0 / f.1 - r.0 / r.1).powi(2) / (p * (1.0 - p) * (1.0 / f.1 + 1.0 / r.1))) }).collect();
    println!("strand difference z^2 mean {:.2} over {} SNVs", z.iter().sum::<f64>() / z.len() as f64, z.len());
}
