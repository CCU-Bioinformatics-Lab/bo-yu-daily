//! hpratio <bam> <het.tsv> <chr,chr,…> <step bp> <threads>：每隔 step 取一個點，數蓋到該點的 read 屬於 HP1／HP2，
//! 量「HP1 佔比」在 10／30 Mb 區塊之間的變動比二項抽樣大多少。
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};
type Het = HashMap<String, Vec<(i64, u8, u8)>>;
fn het(p: &str) -> Het {
    let mut o: Het = HashMap::new();
    for l in std::fs::read_to_string(p).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (r, x) = (f[2].as_bytes()[0], f[3].as_bytes()[0]);
        let q = f[1].parse().unwrap();
        o.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (q, r, x) } else { (q, x, r) });
    }
    o.values_mut().for_each(|v| v.sort());
    o
}
fn one(bam: &str, chr: &str, step: i64, h: &[(i64, u8, u8)]) -> Vec<(i64, u32, u32)> {
    // 只在附近 20 kb 內有 ≥ 5 個 het 的點取樣，兩條 HP 都分得出來
    let last = h.last().unwrap().0;
    let pts: Vec<i64> = (1..last / step).map(|i| i * step).filter(|p| h.partition_point(|y| y.0 < p + 10000) - h.partition_point(|y| y.0 < p - 10000) >= 5).collect();
    let bed = format!("{}/bed.{}.{}.{chr}.bed", std::env::var("OUT").unwrap(), std::process::id(), step);
    let mut f = std::fs::File::create(&bed).unwrap();
    pts.iter().for_each(|p| writeln!(f, "{chr}\t{}\t{}", p - 1, p).unwrap());
    let mut c = Command::new("samtools").args(["view", "-M", "-L", &bed, "-F", "2308", "-q", "20", "-x", "MM", "-x", "ML", bam]).stdout(Stdio::piped()).spawn().unwrap();
    let mut n: HashMap<i64, (u32, u32)> = HashMap::new();
    let mut seen = std::collections::HashSet::new();
    let mut rd = BufReader::with_capacity(1 << 20, c.stdout.take().unwrap());
    let mut l = Vec::new();
    while rd.read_until(b'\n', &mut l).unwrap() > 0 {
        let s = std::str::from_utf8(&l).unwrap();
        let f: Vec<&str> = s.splitn(11, '\t').collect();
        let (st, seq) = (f[3].parse::<i64>().unwrap(), f[9].as_bytes());
        let (mut q, mut r, mut k) = (0usize, st, 0usize);
        let mut i = h.partition_point(|y| y.0 < st);
        let (mut a, mut b) = (0, 0);
        for ch in f[5].bytes() {
            if ch.is_ascii_digit() { k = k * 10 + (ch - b'0') as usize; continue; }
            match ch {
                b'M' | b'=' | b'X' => {
                    while i < h.len() && h[i].0 < r + k as i64 {
                        if h[i].0 >= r {
                            let x = seq[q + (h[i].0 - r) as usize];
                            a += (x == h[i].1) as u32;
                            b += (x == h[i].2) as u32;
                        }
                        i += 1;
                    }
                    q += k; r += k as i64;
                }
                b'I' | b'S' => q += k,
                b'D' | b'N' => r += k as i64,
                _ => {}
            }
            k = 0;
        }
        let t = a + b;
        let hp = if t < 2 { 0 } else if a as f64 >= 0.8 * t as f64 { 1 } else if b as f64 >= 0.8 * t as f64 { 2 } else { 0 };
        if hp > 0 && seen.insert(f[0].to_string()) {
            // 一條 read 只算在它蓋到的第一個點
            if let Some(p) = pts.get(pts.partition_point(|p| *p < st)) {
                let e = n.entry(*p).or_default();
                if hp == 1 { e.0 += 1 } else { e.1 += 1 }
            }
        }
        l.clear();
    }
    assert!(c.wait().unwrap().success());
    pts.iter().map(|p| { let e = n.get(p).copied().unwrap_or_default(); (*p, e.0, e.1) }).collect()
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let h = het(&a[1]);
    let chrs: Vec<&str> = a[2].split(',').collect();
    let step: i64 = a[3].parse().unwrap();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out = std::sync::Mutex::new(vec![]);
    std::thread::scope(|s| {
        for _ in 0..a[4].parse::<usize>().unwrap() {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= chrs.len() { break }
                let v = one(&a[0], chrs[i], step, &h[chrs[i]]);
                out.lock().unwrap().push((i, v));
            });
        }
    });
    let mut o = out.into_inner().unwrap();
    o.sort_by_key(|x| x.0);
    for mb in [10i64, 30] {
        println!("== {mb} Mb blocks: chr start_Mb n_HP1 n_HP2 HP1_share binomial_SD low/high-1");
        for (i, v) in &o {
            let mut g: std::collections::BTreeMap<i64, (f64, f64)> = Default::default();
            v.iter().for_each(|x| { let e = g.entry(x.0 / (mb * 1_000_000)).or_default(); e.0 += x.1 as f64; e.1 += x.2 as f64; });
            let g: Vec<_> = g.into_iter().filter(|(_, x)| x.0 + x.1 >= 40.0 * mb as f64).collect();
            let f: Vec<(f64, f64)> = g.iter().map(|(_, x)| { let n = x.0 + x.1; let p = x.0 / n; (p, p * (1.0 - p) / n) }).collect();
            if mb == 30 { for ((b, x), y) in g.iter().zip(&f) { println!("{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.3}", chrs[*i], b * mb, x.0, x.1, y.0, y.1.sqrt(), 1.0 - x.0.min(x.1) / x.0.max(x.1)); } }
            // 二項抽樣以外的變動（以全染色體平均為中心）
            let m = f.iter().map(|y| y.0).sum::<f64>() / f.len() as f64;
            let var = f.iter().map(|y| (y.0 - m).powi(2)).sum::<f64>() / (f.len() as f64 - 1.0).max(1.0);
            let bin = f.iter().map(|y| y.1).sum::<f64>() / f.len() as f64;
            println!("# {}\tblocks {}\tmean {:.4}\tSD {:.4}\tbinomial {:.4}\textra {:.4}", chrs[*i], f.len(), m, var.sqrt(), bin.sqrt(), (var - bin).max(0.0).sqrt());
        }
    }
}
