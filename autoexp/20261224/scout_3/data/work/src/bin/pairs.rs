//! 純腫瘤 t50_n00：同一段 CN 裡相鄰兩個 SNV 在同一條 read 上是 cis 還是互斥，依 ASCAT 狀態分。
use std::collections::{BTreeMap, HashMap, HashSet};
use std::process::Command;
use std::sync::{atomic::{AtomicUsize, Ordering}, Mutex};

const CRAM: &str = "/big8_disk/boyu114/hcc1395_hp_split/tagged_t50_n00.cram";
const R: &str = "/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta";
const VCF: &str = "/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz";
const SEG: &str = "/big8_disk/boyu114/hcc1395_ascat_5khz/HCC1395_5khz.segments.txt";

#[derive(Clone, Debug)]
struct S { c: String, p: i64, r: u8, a: u8, vaf: f64 }

/// 位置 p 的鹼基與品質；缺失為 None
fn at(start: i64, cigar: &str, seq: &[u8], q: &[u8], p: i64) -> Option<(u8, u8)> {
    let (mut i, mut r, mut n) = (0usize, start, 0i64);
    for b in cigar.bytes() {
        if b.is_ascii_digit() { n = n * 10 + (b - b'0') as i64; continue; }
        match b {
            b'M' | b'=' | b'X' => { if p < r + n { let k = i + (p - r) as usize; return (p >= r).then(|| (seq[k], q[k] - 33)); } i += n as usize; r += n }
            b'I' | b'S' => i += n as usize,
            b'D' | b'N' => { r += n; if p < r { return None } }
            _ => {}
        }
        n = 0;
    }
    None
}

fn main() {
    let cap: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    let mut seg: HashMap<String, Vec<(i64, i64, String)>> = HashMap::new();
    for l in std::fs::read_to_string(SEG).unwrap().lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        seg.entry(format!("chr{}", f[1])).or_default().push((f[2].parse().unwrap(), f[3].parse().unwrap(), format!("{}+{}", f[4], f[5])));
    }
    let o = Command::new("zcat").arg(VCF).output().unwrap();
    let mut by: BTreeMap<String, Vec<(String, usize, S)>> = BTreeMap::new(); // 狀態 → (chr, 段, SNV)
    for l in String::from_utf8_lossy(&o.stdout).lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[3].len() != 1 || f[4].len() != 1 || !f[6].contains("HighConf") { continue; }
        let p: i64 = f[1].parse().unwrap();
        let Some(v) = f[7].split(';').find_map(|x| x.strip_prefix("TVAF=")) else { continue };
        let Some((i, s)) = seg.get(f[0]).and_then(|v| v.iter().enumerate().find(|(_, s)| s.0 <= p && p <= s.1)) else { continue };
        if s.1 - s.0 < 1_000_000 { continue; }
        by.entry(s.2.clone()).or_default().push((f[0].into(), i, S { c: f[0].into(), p, r: f[3].as_bytes()[0], a: f[4].as_bytes()[0], vaf: v.parse().unwrap() }));
    }
    let mut job: Vec<(String, S, S)> = vec![];
    for (st, lo, hi) in [("2+0", 0.3, 0.7), ("3+0", 0.2, 0.8), ("1+1", 0.05, 0.4), ("2+1", 0.05, 0.27)] {
        let v = &by[st];
        let part: Vec<_> = v.iter().filter(|x| x.2.vaf >= lo && x.2.vaf <= hi).collect();
        let near = |d: i64| (0..part.len()).filter(|&i| [i.wrapping_sub(1), i + 1].iter().any(|&j| part.get(j).is_some_and(|y| y.0 == part[i].0 && y.1 == part[i].1 && (y.2.p - part[i].2.p).abs() <= d && (y.2.p - part[i].2.p).abs() > 50))).count();
        let pr: Vec<_> = part.windows(2).filter(|w| w[0].0 == w[1].0 && w[0].1 == w[1].1 && (51..=15_000).contains(&(w[1].2.p - w[0].2.p))).collect();
        println!("{st}: HighConf SNV in segments >=1Mb = {}, partial TVAF {lo}-{hi} = {} ({:.1}%), of these with a partial neighbour <=15kb {} <=50kb {}; pairs {}", v.len(), part.len(), 100.0 * part.len() as f64 / v.len() as f64, near(15_000), near(50_000), pr.len());
        let k = pr.len().min(cap);
        for i in 0..k { let w = pr[i * pr.len() / k]; job.push((st.into(), w[0].2.clone(), w[1].2.clone())); }
    }
    let (next, out) = (AtomicUsize::new(0), Mutex::new(vec![]));
    std::thread::scope(|s| for _ in 0..4 { s.spawn(|| loop {
        let i = next.fetch_add(1, Ordering::Relaxed);
        let Some((st, a, b)) = job.get(i) else { break };
        let o = Command::new("samtools").env("REF_PATH", "/nonexistent").env("REF_CACHE", "/nonexistent")
            .args(["view", "-F", "2308", "-q", "20", "--input-fmt-option", "decode_md=0", "-T", R, CRAM, &format!("{}:{}-{}", a.c, a.p, a.p)]).output().unwrap();
        if !o.status.success() { out.lock().unwrap().push((i, st.clone(), format!("FAIL {}", String::from_utf8_lossy(&o.stderr).lines().next().unwrap_or("")), String::new())); continue; }
        let (mut seen, mut n) = (HashSet::new(), [[0usize; 4]; 3]); // HP × (11,10,01,00)
        for l in String::from_utf8_lossy(&o.stdout).lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if !seen.insert(f[0].to_string()) { continue; }
            let g = |s: &S| at(f[3].parse().unwrap(), f[5], f[9].as_bytes(), f[10].as_bytes(), s.p).filter(|x| x.1 >= 10).and_then(|x| if x.0 == s.a { Some(true) } else if x.0 == s.r { Some(false) } else { None });
            let (Some(x), Some(y)) = (g(a), g(b)) else { continue };
            let hp = f[11..].iter().find_map(|t| t.strip_prefix("HP:i:")).and_then(|x| x.parse::<usize>().ok()).unwrap_or(0);
            n[hp.min(2)][match (x, y) { (true, true) => 0, (true, false) => 1, (false, true) => 2, _ => 3 }] += 1;
        }
        // LOH：全部 read；有兩條 HP：只看 alt 最多的那條 HP，兩個 SNV 的 alt 要在同一條
        let loh = st.ends_with("+0");
        let k = if loh { (0..4).map(|j| n[0][j] + n[1][j] + n[2][j]).collect::<Vec<_>>() } else {
            let top = |j: usize| if n[1][0] + n[1][j] >= n[2][0] + n[2][j] { 1 } else { 2 };
            if top(1) != top(2) { out.lock().unwrap().push((i, st.clone(), "diffHP".into(), format!("{a:?} {b:?} {n:?}"))); continue; }
            n[top(1)].to_vec()
        };
        let (y, z) = (|x: usize| x >= 3, |x: usize| x <= 1);
        let c = if k.iter().sum::<usize>() < 10 { "few" } else if y(k[1]) && y(k[2]) && z(k[0]) { "exclusive" } else if y(k[0]) && z(k[1]) && z(k[2]) { if y(k[3]) { "cis" } else { "all11" } } else if y(k[0]) && (y(k[1]) && z(k[2]) || y(k[2]) && z(k[1])) { "nested" } else if y(k[0]) && y(k[1]) && y(k[2]) { "four/three" } else { "unclear" };
        out.lock().unwrap().push((i, st.clone(), c.into(), format!("{}:{}-{} d={} TVAF={:.2},{:.2} 11/10/01/00={:?}", a.c, a.p, b.p, b.p - a.p, a.vaf, b.vaf, k)));
    }); });
    let mut v = out.into_inner().unwrap();
    v.sort();
    let mut t: BTreeMap<(String, String), usize> = BTreeMap::new();
    v.iter().for_each(|x| *t.entry((x.1.clone(), if x.2.starts_with("FAIL") { "FAIL".into() } else { x.2.clone() })).or_default() += 1);
    println!("\nclass counts"); t.iter().for_each(|(k, n)| println!("{}\t{}\t{n}", k.0, k.1));
    println!("\npairs"); v.iter().for_each(|x| println!("{}\t{}\t{}", x.1, x.2, x.3));
}
