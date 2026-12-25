//! 原始 BAM 的一條 read：比對位置、單倍型、CpG 甲基化。給各個 bin 用 `#[path]` 引入。
#![allow(dead_code)]
use std::collections::{BTreeMap, HashMap};

/// 生殖系 het：染色體 → (位置, HP1 鹼基, HP2 鹼基)，照位置排
pub type Het = HashMap<String, Vec<(i64, u8, u8)>>;

pub fn het(path: &str) -> Het {
    let mut o: Het = HashMap::new();
    for l in std::fs::read_to_string(path).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (r, x) = (f[2].as_bytes()[0], f[3].as_bytes()[0]);
        let p = f[1].parse().unwrap();
        o.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (p, r, x) } else { (p, x, r) });
    }
    o.values_mut().for_each(|v| v.sort());
    o
}

pub struct Read {
    pub name: String,
    pub start: i64,
    pub end: i64,
    /// 0 = 判不出
    pub hp: u8,
    /// 蓋到幾個能判 HP 的 het、支持多數那條的比例
    pub hets: u32,
    pub agree: f64,
    /// 正股 C 的位置 → 被修飾的機率
    pub cpg: BTreeMap<i64, f32>,
    /// 參考位置 → 鹼基
    pub base: HashMap<i64, u8>,
}

/// 每個鹼基的參考位置（沒有就 -1），與比對終點。
pub fn places(start: i64, cigar: &str, len: usize) -> (Vec<i64>, i64) {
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
pub fn methyl(seq: &[u8], rev: bool, at: &[i64], mm: &str, ml: &str) -> BTreeMap<i64, f32> {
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

/// 一段區域的 read（主要比對、MAPQ ≥ 20；同名只算一次）。單倍型＝read 上的生殖系 het ≥ 2 個且 ≥ 70% 一致。
pub fn region(bam: &str, chr: &str, from: i64, to: i64, het: &Het) -> Vec<Read> {
    let o = std::process::Command::new("samtools").args(["view", "-F", "2308", "-q", "20", bam, &format!("{chr}:{from}-{to}")]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let none = vec![];
    let h = het.get(chr).unwrap_or(&none);
    let mut seen = std::collections::HashSet::new();
    let mut v = vec![];
    for l in String::from_utf8_lossy(&o.stdout).lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if !seen.insert(f[0].to_string()) {
            continue;
        }
        let seq = f[9].as_bytes();
        let start: i64 = f[3].parse().unwrap();
        let (at, end) = places(start, f[5], seq.len());
        let base: HashMap<i64, u8> = at.iter().zip(seq).filter(|x| *x.0 > 0).map(|(p, b)| (*p, *b)).collect();
        let (mut v1, mut v2) = (0, 0);
        for y in &h[h.partition_point(|y| y.0 < start)..h.partition_point(|y| y.0 < end)] {
            let b = base.get(&y.0);
            v1 += (b == Some(&y.1)) as u32;
            v2 += (b == Some(&y.2)) as u32;
        }
        let t = v1 + v2;
        let hp = if t < 2 { 0 } else if v1 as f64 >= 0.7 * t as f64 { 1 } else if v2 as f64 >= 0.7 * t as f64 { 2 } else { 0 };
        let tag = |k: &str| f[11..].iter().find_map(|t| t.strip_prefix(k)).unwrap_or("");
        let cpg = methyl(seq, f[1].parse::<u32>().unwrap() & 16 != 0, &at, tag("MM:Z:"), tag("ML:B:C,"));
        v.push(Read { name: f[0].into(), start, end, hp, hets: t, agree: v1.max(v2) as f64 / t.max(1) as f64, cpg, base });
    }
    v
}

/// 嚴格的 HP：≥ 10 個 het、≥ 95% 一致；不夠的改成判不出。排除「HP 分錯的 read 假造出兩群」。
pub fn strict(v: &mut [Read]) {
    v.iter_mut().filter(|x| x.hets < 10 || x.agree < 0.95).for_each(|x| x.hp = 0);
}
