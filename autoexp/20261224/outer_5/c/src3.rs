//! src3（src2 修正：兩端 20 bp 內才算同一分子、兩條都要通過單倍型檢查、加同股對照） <site_groups.tsv> <labels.tsv> <data_hp.tsv> <het.tsv> <bam> [bam …]
//! 同一個分子的兩股被當成兩條 read：占多少、讓計數散多少、兩股對同一個 SNV 的答案一不一致。標籤只用來挑位點。
use std::collections::HashMap;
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
#[derive(Clone, Copy)]
struct R { rev: bool, s: i64, e: i64, alt: i8, own: i32, oth: i32, mate: usize }
const NO: usize = usize::MAX;
struct Site { chr: String, pos: i64, r: u8, a: u8, one: bool, lab: u8, g45: bool }
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let rd = |f: &str| std::fs::read_to_string(f).unwrap();
    let full = [8.0, 45.0, 18.0, 32.0, 16.0];
    let g45: std::collections::HashSet<String> = rd(&a[0]).lines().skip(1).filter_map(|l| {
        let c: Vec<_> = l.split('\t').collect();
        let n: Vec<f64> = (5..10).map(|i| c[i].trim().parse().unwrap()).collect();
        (n[1] >= full[1] / 4.0 && !(0..5).any(|i| i != 1 && n[i] >= full[i] / 4.0)).then(|| format!("{}_{}_{}_{}", c[0], c[1], c[2], c[3]))
    }).collect();
    let lt = rd(&a[1]);
    let lab: HashMap<&str, u8> = lt.lines().skip(1).filter_map(|l| {
        let (m, r) = l.split_once('\t')?;
        let p: Vec<&str> = r.split('\t').nth(1).unwrap_or("").split(',').filter(|x| !x.is_empty()).collect();
        Some((m, if p.len() == 8 { 1 } else if p.len() == 7 && !p.contains(&"3E4") { 2 } else { 0 }))
    }).collect();
    let mut het: HashMap<String, Vec<(i64, u8, u8, u8)>> = HashMap::new();
    for l in rd(&a[3]).lines() {
        let c: Vec<_> = l.split('\t').collect();
        if c[2].len() == 1 && c[3].len() == 1 && (c[4] == "0|1" || c[4] == "1|0") {
            het.entry(c[0].into()).or_default().push((c[1].parse().unwrap(), c[2].as_bytes()[0], c[3].as_bytes()[0], if c[4] == "1|0" { 1 } else { 2 }));
        }
    }
    let sites: Vec<Site> = rd(&a[2]).lines().skip(1).filter_map(|l| {
        let c: Vec<_> = l.split('\t').collect();
        let m: Vec<_> = c[0].split('_').collect();
        (c[8] != "NA").then(|| Site { chr: m[0].into(), pos: m[1].parse().unwrap(), r: m[2].as_bytes()[0], a: m[3].as_bytes()[0], one: c[8] == "HP1", lab: *lab.get(c[0]).unwrap_or(&0), g45: g45.contains(c[0]) })
    }).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let bams = &a[4..];
    let got = std::sync::Mutex::new(vec![vec![]; sites.len()]);
    std::thread::scope(|sc| { for _ in 0..5 { sc.spawn(|| loop {
        let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let Some(x) = sites.get(k) else { break };
        let empty = vec![];
        let hs = het.get(&x.chr).unwrap_or(&empty);
        let mut all: Vec<Vec<R>> = vec![];
        for bam in bams {
            let o = Command::new("samtools").args(["view", "-F", "0x904", "-q", "20", bam, &format!("{}:{}-{}", x.chr, x.pos, x.pos)]).output().unwrap().stdout;
            let mut rs: Vec<R> = vec![];
            for r in std::str::from_utf8(&o).unwrap().lines() {
                let f: Vec<_> = r.splitn(12, '\t').collect();
                let (s, flag): (i64, u32) = (f[3].parse().unwrap(), f[1].parse().unwrap());
                let (b, e) = blocks(s, f[5]);
                let q = f[9].as_bytes();
                let mut h = [0, 0];
                for y in &hs[hs.partition_point(|y| y.0 < s)..hs.partition_point(|y| y.0 < e)] {
                    if y.0 == x.pos { continue; }
                    match at(q, &b, y.0) {
                        Some(z) if z == y.2 => h[y.3 as usize - 1] += 1,
                        Some(z) if z == y.1 => h[2 - y.3 as usize] += 1,
                        _ => {}
                    }
                }
                let alt = match at(q, &b, x.pos) { Some(y) if y == x.a => 1, Some(y) if y == x.r => 0, None => -1, _ => -2 };
                let (own, oth) = if x.one { (h[0], h[1]) } else { (h[1], h[0]) };
                rs.push(R { rev: flag & 16 > 0, s, e, alt, own, oth, mate: NO });
            }
            for i in 0..rs.len() { for j in 0..i {
                if rs[i].mate == NO && rs[j].mate == NO && rs[i].rev != rs[j].rev && (rs[i].s - rs[j].s).abs() <= 20 && (rs[i].e - rs[j].e).abs() <= 20 {
                    rs[i].mate = j;
                    rs[j].mate = i;
                }
            } }
            all.push(rs);
        }
        got.lock().unwrap()[k] = all;
    }); } });
    let got = got.into_inner().unwrap();
    let loose = |o: i32, t: i32| o + t >= 2 && o as f64 >= 0.7 * (o + t) as f64;
    let strict = |o: i32, t: i32| o + t >= 5 && o as f64 >= 0.95 * (o + t) as f64;
    let ctl: (usize, usize) = got.iter().flat_map(|x| x.iter()).fold((0, 0), |c, rs| { let mut c = c; for i in 0..rs.len() { for j in 0..i { if (rs[i].s - rs[j].s).abs() <= 20 && (rs[i].e - rs[j].e).abs() <= 20 { if rs[i].rev == rs[j].rev { c.1 += 1 } else { c.0 += 1 } } } } c });
    println!("pairs with both ends within 20 bp: opposite strand {}, same strand {}", ctl.0, ctl.1);
    println!("data\tcounted\tunits\tset\tfraction\tchi2/df\tSE\tSNVs\tmean depth");
    for d in 0..=bams.len() {
        let name = if d < bams.len() { format!("bam{d}") } else { "all bams".into() };
        for one in [false, true] {
            let (mut bal, mut g, mut last) = (vec![], vec![], (String::new(), 0i64));
            let mut nu = 0;
            for (k, x) in sites.iter().enumerate() {
                let pick: Vec<&Vec<R>> = if d < bams.len() { vec![&got[k][d]] } else { got[k].iter().collect() };
                let (mut o, mut t, mut m, mut n) = (0.0, 0.0, 0.0, 0.0);
                for rs in pick { for (i, r) in rs.iter().enumerate() {
                    if one && r.mate != NO && r.mate < i { continue; }
                    nu += 1;
                    if loose(r.own, r.oth) { o += 1.0; t += 1.0; if r.alt >= 0 { n += 1.0; m += r.alt as f64; } } else if loose(r.oth, r.own) { t += 1.0; }
                } }
                if x.g45 { g.push((m, n)); }
                if !["chr2", "chr10", "chrX"].contains(&x.chr.as_str()) && (x.chr != last.0 || (x.pos - last.1).abs() >= 50_000) && t >= 20.0 && (0.2..=0.8).contains(&(o / t)) {
                    bal.push(if x.one { (o, t) } else { (t - o, t) });
                    last = (x.chr.clone(), x.pos);
                }
            }
            for (s, v) in [("HP1 share, 1+1", &bal), ("G4_45 SNV fraction", &g)] {
                let r = chi(v);
                println!("{name}\t{}\t{nu}\t{s}\t{:.3}\t{:.3}\t{:.3}\t{}\t{:.0}", if one { "molecule" } else { "read" }, r.0, r.1, r.2, r.3, r.4);
            }
        }
    }
    println!("data\tlabel\tSNVs\tsingle reads\tREF share\ttwo-strand molecules\tboth ALT\tdisagree\tboth REF\tSNVs with both REF");
    for d in 0..bams.len() { for (l, n) in [(1, "all8"), (2, "no-3E4")] {
        let (mut ns, mut one, mut refs, mut c, mut w) = (0, 0, 0, [0usize; 3], 0);
        for (k, _) in sites.iter().enumerate().filter(|x| x.1.lab == l) {
            let rs = &got[k][d];
            let v: Vec<&R> = rs.iter().filter(|r| r.alt >= 0 && strict(r.own, r.oth)).collect();
            let m = v.iter().filter(|r| r.alt == 1).count();
            if v.len() < 8 || (m as f64) < 0.6 * v.len() as f64 { continue; }
            ns += 1;
            let before = c[2];
            for (i, r) in rs.iter().enumerate().filter(|r| r.1.alt >= 0 && strict(r.1.own, r.1.oth)) {
                if r.mate == NO { one += 1; refs += (r.alt == 0) as usize; }
                else if r.mate < i && rs[r.mate].alt >= 0 && strict(rs[r.mate].own, rs[r.mate].oth) { c[2 - (r.alt + rs[r.mate].alt) as usize] += 1; }
            }
            w += (c[2] > before) as usize;
        }
        println!("bam{d}\t{n}\t{ns}\t{one}\t{:.4}\t{}\t{}\t{}\t{}\t{w}", refs as f64 / one as f64, c.iter().sum::<usize>(), c[0], c[1], c[2]);
    } }
}
