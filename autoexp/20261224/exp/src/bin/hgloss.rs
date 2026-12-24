//! hgloss <tumor bam[,bam…]> <het.tsv> <輸出.tsv> <同時幾個> <區間 chr:起-訖:名稱,…> [窗間距 kb]
//! 有約一半細胞丟失一條 HP 的染色體：丟失那條 HP 剩下的 read 只來自沒丟的支系，甲基化分群若來自 clone 就該變少。
//! 每個窗 ± 10 kb，兩條 HP 先抽成一樣多 read，再各自只用甲基化分兩群。大群＝較小那邊 ≥ 0.3。
//! 丟失的是哪一條 HP 不事先指定：每個區間由 read 數比較決定（少的那條）。
use exp::*;
#[path = "../bam.rs"]
mod bam;
#[path = "../methsplit.rs"]
mod methsplit;
use methsplit::*;
use std::collections::BTreeMap;

const WIN: i64 = 10_000;

fn ln_fact(n: usize) -> f64 {
    (2..=n).map(|i| (i as f64).ln()).sum()
}
/// 雙尾 Fisher：a／n1 對 b／n2
fn fisher(a: usize, n1: usize, b: usize, n2: usize) -> f64 {
    let c = a + b;
    let p = |x: usize| (ln_fact(n1) + ln_fact(n2) + ln_fact(c) + ln_fact(n1 + n2 - c) - ln_fact(n1 + n2) - ln_fact(x) - ln_fact(n1 - x) - ln_fact(c - x) - ln_fact(n2 + x - c)).exp();
    let q = p(a);
    (c.saturating_sub(n2)..=n1.min(c)).map(p).filter(|x| *x <= q * (1.0 + 1e-9)).sum::<f64>().min(1.0)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs = a[3].parse::<usize>().unwrap();
    let step = a.get(5).map_or(400, |x| x.parse::<i64>().unwrap()) * 1000;
    let strict = a.last().unwrap() == "strict";
    let het = bam::het(&a[1]);
    let mut w = vec![];
    for r in a[4].split(',') {
        let f: Vec<&str> = r.split(':').collect();
        let (s, e) = f[1].split_once('-').unwrap();
        let (s, e): (i64, i64) = (s.parse::<i64>().unwrap() * 1_000_000, e.parse::<i64>().unwrap() * 1_000_000);
        (0..(e - s) / step).for_each(|i| w.push((f[2].to_string(), f[0].to_string(), s + i * step + step / 2)));
    }
    let rows: Vec<Vec<(String, u8, usize, usize, usize, f64)>> = parallel(&w, jobs, |(name, c, p)| {
        let mut v: Vec<bam::Read> = a[0].split(',').flat_map(|b| bam::region(b, c, p - WIN, p + WIN, &het)).collect();
        if strict {
            bam::strict(&mut v);
        }
        // 要蓋到窗的一半以上，兩條 HP 才比得公平
        let mut by: Vec<Vec<&bam::Read>> = (1..=2u8).map(|h| v.iter().filter(|x| x.hp == h && x.end.min(p + WIN) - x.start.max(p - WIN) >= WIN).collect()).collect();
        let n = [by[0].len(), by[1].len()];
        let m = n[0].min(n[1]);
        let mut g = Rng::new(*p as u64);
        by.iter_mut()
            .enumerate()
            .map(|(h, r)| {
                for i in (1..r.len()).rev() {
                    r.swap(i, g.below(i + 1));
                }
                r.truncate(m);
                let mut k: BTreeMap<i64, Call> = BTreeMap::new();
                for (i, x) in r.iter().enumerate() {
                    x.cpg.range(p - WIN..p + WIN).filter(|y| !(0.2..0.8).contains(y.1)).for_each(|y| k.entry(*y.0).or_default().push((i, *y.1 >= 0.8)));
                }
                let covered = k.values().filter(|x| x.len() >= 12).count();
                k.retain(|_, x| two_state(x));
                let k: Vec<(i64, Call)> = k.into_iter().collect();
                let b = block(&k);
                let s = sides(&k, &b);
                let up = s.values().filter(|x| **x).count();
                let minor = if b.len() >= 3 && s.len() >= 12 { up.min(s.len() - up) as f64 / s.len() as f64 } else { -1.0 };
                (format!("{name}\t{c}\t{p}"), h as u8 + 1, n[h], m, covered, minor)
            })
            .collect()
    });
    let mut o = String::from("region\tchr\tpos\thp\treads\tused\tcpgs\tminor_share\n");
    rows.iter().flatten().for_each(|x| o += &format!("{}\t{}\t{}\t{}\t{}\t{:.3}\n", x.0, x.1, x.2, x.3, x.4, x.5));
    std::fs::write(&a[2], o).unwrap();
    let mut names: Vec<String> = w.iter().map(|x| x.0.clone()).collect();
    names.dedup();
    let (mut all, mut other) = ([0usize; 3], [0usize; 3]);
    for name in names {
        let q: Vec<&Vec<_>> = rows.iter().filter(|r| r[0].0.starts_with(&format!("{name}\t")) && r[0].3 >= 12 && r[0].4 >= 20 && r[1].4 >= 20).collect();
        let n = q.len();
        let depth = |h: usize| q.iter().map(|r| r[h].2).sum::<usize>() as f64 / n.max(1) as f64;
        let low = (depth(1) < depth(0)) as usize;
        let c = |h: usize, lo: f64| q.iter().filter(|r| r[h].5 >= lo).count();
        let (l, k) = (low, 1 - low);
        println!("{name}: {n} windows; reads per window HP{} {:.1} (fewer), HP{} {:.1}", l + 1, depth(l), k + 1, depth(k));
        println!("   any split   fewer-read HP {}  other HP {}  p {:.2e}", c(l, 0.0), c(k, 0.0), fisher(c(l, 0.0), n, c(k, 0.0), n));
        println!("   large split fewer-read HP {}  other HP {}  p {:.2e}", c(l, 0.3), c(k, 0.3), fisher(c(l, 0.3), n, c(k, 0.3), n));
        println!("   small split fewer-read HP {}  other HP {}", c(l, 0.0) - c(l, 0.3), c(k, 0.0) - c(k, 0.3));
        let s = if name.starts_with("loss") { &mut all } else { &mut other };
        s[0] += c(l, 0.3);
        s[1] += c(k, 0.3);
        s[2] += n;
    }
    for (t, s) in [("loss regions", all), ("control regions", other)] {
        println!("{t} together: large split {} vs {} of {}  p {:.2e}", s[0], s[1], s[2], fisher(s[0], s[2], s[1], s[2]));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn fisher_by_hand() {
        assert!((super::fisher(3, 4, 1, 4) - 34.0 / 70.0).abs() < 1e-9);
        assert!((super::fisher(5, 10, 5, 10) - 1.0).abs() < 1e-9);
    }
}
