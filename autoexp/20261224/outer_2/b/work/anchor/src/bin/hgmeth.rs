//! hgmeth <bam> <hgreads 的 data_hp.tsv> <het.tsv> <輸出.tsv> [最多幾個 SNV] [打亂次數] [同時幾個]
//! 子群 SNV 的同一條 HP 上，有突變與沒突變的 read，± 10 kb 內的 CpG 甲基化差多少（標記＝比例差 ≥ 0.8）。
//! 虛無：同一批 read 打亂「有沒有突變」（保留每條 read 自己的甲基化），所以 read 內的相關不會造成假標記。
//! MM／ML 解析改寫自開場提案 1（scratch_p1/methpilot），單倍型改用生殖系 het 判定。
use exp::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::process::Command;

const WIN: i64 = 10_000;
const MIN: usize = 5;

/// read 上每個鹼基的參考位置（沒有就 -1），與比對終點。
fn places(start: i64, cigar: &str, len: usize) -> (Vec<i64>, i64) {
    let mut o = vec![-1; len];
    let (mut q, mut r, mut n) = (0usize, start, 0usize);
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as usize;
            continue;
        }
        match c {
            b'M' | b'=' | b'X' => {
                (0..n).for_each(|i| o[q + i] = r + i as i64);
                q += n;
                r += n as i64;
            }
            b'I' | b'S' => q += n,
            b'D' | b'N' => r += n as i64,
            _ => {}
        }
        n = 0;
    }
    (o, r)
}

/// CpG 的參考位置（正股 C）→ 被修飾（5mC＋5hmC）的機率。
fn methyl(seq: &[u8], rev: bool, at: &[i64], mm: &str, ml: &str) -> BTreeMap<i64, f32> {
    let ml: Vec<f32> = ml.split(',').filter_map(|x| x.parse::<f32>().ok()).map(|x| (x + 0.5) / 256.0).collect();
    let cs: Vec<usize> = if rev { (0..seq.len()).rev().filter(|&i| seq[i] == b'G').collect() } else { (0..seq.len()).filter(|&i| seq[i] == b'C').collect() };
    let mut k = 0;
    let mut o = BTreeMap::new();
    for part in mm.split(';').filter(|p| !p.is_empty()) {
        let mut it = part.split(',');
        let head = it.next().unwrap();
        let take = head.starts_with("C+h") || head.starts_with("C+m");
        let mut c = 0;
        for d in it {
            c += d.parse::<usize>().unwrap();
            let Some(&p) = ml.get(k) else { return o };
            k += 1;
            if take && c < cs.len() && at[cs[c]] > 0 {
                *o.entry(at[cs[c]] - rev as i64).or_insert(0.0) += p;
            }
            c += 1;
        }
    }
    o
}

/// 每個 CpG：(read, 有沒有甲基化)；回傳 (可測的 CpG 數, 標記數)
fn score(cp: &[Vec<(usize, bool)>], lab: &[bool]) -> (usize, usize) {
    let (mut t, mut k) = (0, 0);
    for v in cp {
        let (mut n, mut m) = ([0usize; 2], [0usize; 2]);
        for &(i, x) in v {
            n[lab[i] as usize] += 1;
            m[lab[i] as usize] += x as usize;
        }
        if n[0] >= MIN && n[1] >= MIN {
            t += 1;
            k += ((m[0] as f64 / n[0] as f64 - m[1] as f64 / n[1] as f64).abs() >= 0.8) as usize;
        }
    }
    (t, k)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let arg = |i: usize, d: usize| a.get(i).map_or(d, |x| x.parse().unwrap());
    let (most, perms, jobs) = (arg(4, 400), arg(5, 100), arg(6, 10));
    let mut snv: Vec<(String, String, i64, u8, u8, u8)> = vec![];
    for r in table(&a[1]).unwrap() {
        let h = match r["snv_hp"].as_str() { "HP1" => 1u8, "HP2" => 2, _ => continue };
        let g = |c: &str, h: u8| -> f64 { r[&format!("{c}_hp{h}")].parse().unwrap() };
        let (x, n) = (g("alt", h), g("alt", h) + g("ref", h));
        if x >= 6.0 && n - x >= 6.0 && (0.15..=0.85).contains(&(x / n)) && g("alt", 3 - h) <= 1.0 {
            let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
            snv.push((r["mutation_id"].clone(), f[3].into(), f[2].parse().unwrap(), f[1].as_bytes()[0], f[0].as_bytes()[0], h));
        }
    }
    let all = snv.len();
    let mut g = Rng::new(20261224);
    for i in (1..snv.len()).rev() {
        snv.swap(i, g.below(i + 1));
    }
    snv.truncate(most);
    let mut het: HashMap<String, Vec<(i64, u8, u8)>> = HashMap::new();
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (r, x) = (f[2].as_bytes()[0], f[3].as_bytes()[0]);
        het.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (f[1].parse().unwrap(), r, x) } else { (f[1].parse().unwrap(), x, r) });
    }
    het.values_mut().for_each(|v| v.sort());
    let rows = parallel(&snv, jobs, |(id, c, pos, rf, al, own)| {
        let o = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", &a[0], &format!("{c}:{pos}-{pos}")]).output().unwrap();
        let mut seen = HashSet::new();
        let mut lab: Vec<bool> = vec![];
        let mut cp: BTreeMap<i64, Vec<(usize, bool)>> = BTreeMap::new();
        let mut other: BTreeMap<i64, (usize, usize)> = BTreeMap::new();
        for l in String::from_utf8_lossy(&o.stdout).lines() {
            let f: Vec<&str> = l.split('\t').collect();
            // 同一條 read 重複放進來的只算一次
            if !seen.insert(f[0].to_string()) {
                continue;
            }
            let seq = f[9].as_bytes();
            let (at, end) = places(f[3].parse().unwrap(), f[5], seq.len());
            let start: i64 = f[3].parse().unwrap();
            let map: HashMap<i64, u8> = at.iter().zip(seq).filter(|x| *x.0 > 0).map(|(p, b)| (*p, *b)).collect();
            let h = &het[c.as_str()];
            let (mut v1, mut v2) = (0, 0);
            for y in &h[h.partition_point(|y| y.0 < start)..h.partition_point(|y| y.0 < end)] {
                let b = map.get(&y.0);
                v1 += (b == Some(&y.1)) as u32;
                v2 += (b == Some(&y.2)) as u32;
            }
            let t = v1 + v2;
            let hp = if t < 2 { 0 } else if v1 as f64 >= 0.7 * t as f64 { 1 } else if v2 as f64 >= 0.7 * t as f64 { 2 } else { 0 };
            if hp == 0 {
                continue;
            }
            let tag = |k: &str| f[11..].iter().find_map(|t| t.strip_prefix(k)).unwrap_or("");
            let m: Vec<(i64, bool)> = methyl(seq, f[1].parse::<u32>().unwrap() & 16 != 0, &at, tag("MM:Z:"), tag("ML:B:C,"))
                .into_iter()
                .filter(|x| (x.0 - pos).abs() <= WIN && (x.0 - pos).abs() > 100 && (x.1 >= 0.8 || x.1 <= 0.2))
                .map(|x| (x.0, x.1 >= 0.8))
                .collect();
            if hp != *own {
                m.iter().for_each(|x| { let e = other.entry(x.0).or_default(); e.0 += x.1 as usize; e.1 += 1 });
                continue;
            }
            let x = match map.get(pos) { Some(b) if b == al => true, Some(b) if b == rf => false, _ => continue };
            m.iter().for_each(|y| cp.entry(y.0).or_default().push((lab.len(), y.1)));
            lab.push(x);
        }
        let alt = lab.iter().filter(|x| **x).count();
        let list: Vec<Vec<(usize, bool)>> = cp.values().cloned().collect();
        let obs = score(&list, &lab);
        // 每個 CpG 比三組 read 的甲基化比例：有突變、沒突變（同一條 HP）、另一條 HP
        // same＝沒突變和有突變一致、另一條 HP 不同（證明沒突變的 read 真的在這條 HP）
        // like＝沒突變和另一條 HP 一致、有突變不同；alone＝沒突變和兩者都不同
        let (mut same, mut like, mut alone) = (0, 0, 0);
        for (p, v) in &cp {
            let (o, r): (Vec<_>, Vec<_>) = v.iter().partition(|x| lab[x.0]);
            let f = |z: &[&(usize, bool)]| z.iter().filter(|x| x.1).count() as f64 / z.len().max(1) as f64;
            let Some(q) = other.get(p).filter(|q| q.1 >= MIN && o.len() >= MIN && r.len() >= MIN) else { continue };
            let (a, r, q) = (f(&o), f(&r), q.0 as f64 / q.1 as f64);
            if (a - r).abs() >= 0.8 {
                if (r - q).abs() < 0.5 { like += 1 } else { alone += 1 }
            } else if (a - r).abs() < 0.3 && (a - q).abs() >= 0.8 {
                same += 1;
            }
        }
        let mut g = Rng::new(*pos as u64);
        let mut l2 = lab.clone();
        let mut null = 0;
        for _ in 0..perms {
            for i in (1..l2.len()).rev() {
                l2.swap(i, g.below(i + 1));
            }
            null += score(&list, &l2).1;
        }
        format!("{id}\t{alt}\t{}\t{}\t{}\t{:.3}\t{same}\t{like}\t{alone}", lab.len() - alt, obs.0, obs.1, null as f64 / perms as f64)
    });
    std::fs::write(&a[3], format!("mutation_id\talt\tref\tcpg\tmarkers\tnull\tsame\tlike\talone\n{}\n", rows.join("\n"))).unwrap();
    let f = |i: usize| rows.iter().map(|r| r.split('\t').nth(i).unwrap().parse::<f64>().unwrap()).collect::<Vec<_>>();
    let (t, m, n, same, like, alone) = (f(3), f(4), f(5), f(6), f(7), f(8));
    let sum = |v: &[f64], ok: &dyn Fn(usize) -> bool| (0..v.len()).filter(|&i| ok(i)).map(|i| v[i]).sum::<f64>();
    let show = |name: &str, ok: &dyn Fn(usize) -> bool| {
        let k = (0..rows.len()).filter(|&i| ok(i)).count();
        let d = k.max(1) as f64;
        println!("{name}: {k} SNVs; testable CpGs {:.0}, markers {:.3} (shuffled {:.3}) per SNV; with a marker {}; ref reads like the other HP {:.3}, like neither {:.3}", sum(&t, ok) / d, sum(&m, ok) / d, sum(&n, ok) / d, (0..rows.len()).filter(|&i| ok(i) && m[i] > 0.0).count(), sum(&like, ok) / d, sum(&alone, ok) / d);
    };
    println!("{all} subclonal SNVs, {} read", rows.len());
    show("all", &|_| true);
    show("ref reads proven on the same HP (>= 3 HP-specific CpGs agree, and more than disagree)", &|i| same[i] >= 3.0 && same[i] > like[i]);
    show("ref reads look like the other HP (>= 3 CpGs, more than agree)", &|i| like[i] >= 3.0 && like[i] >= same[i]);
    show("cannot tell", &|i| same[i] < 3.0 && like[i] < 3.0);
}
