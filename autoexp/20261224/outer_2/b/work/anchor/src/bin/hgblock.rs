//! hgblock <bam> <het.tsv> <hgreads 的 data_hp.tsv> [最多幾個窗] [打亂次數] [同時幾個] [mix]
//! 不看 SNV：同一條 HP 上，甲基化自己能不能把 read 分成兩群，而且相隔 ≥ 2 kb 的位置分法一致。
//! 窗＝兩條 HP 都有 ≥ 10 條 read 的 SNV 位置 ± 10 kb（只借位置，不看 SNV 的突變 read）。
//! 雙峰 1 kb 格＝≥ 90% 的 read 平均甲基化 < 0.25 或 > 0.75，而且少數那邊 ≥ 20% 且 ≥ 4 條。
//! 一致＝兩格的 2×2 表至少有一格是 0（同一條或相容的分枝）且 Fisher p < 0.001。虛無：把其中一格的 read 標籤打亂。
use exp::*;
#[path = "../bam.rs"]
mod bam;
use std::collections::BTreeMap;

const WIN: i64 = 10_000;

fn ln_fact(n: usize) -> f64 {
    (2..=n).map(|i| (i as f64).ln()).sum()
}
/// 2×2 表的雙尾 Fisher 精確檢定。
fn fisher(t: [usize; 4]) -> f64 {
    let (r1, r2, c1) = (t[0] + t[1], t[2] + t[3], t[0] + t[2]);
    let n = r1 + r2;
    let p = |a: usize| (ln_fact(r1) + ln_fact(r2) + ln_fact(c1) + ln_fact(n - c1) - ln_fact(n) - ln_fact(a) - ln_fact(r1 - a) - ln_fact(c1 - a) - ln_fact(r2 + a - c1)).exp();
    let q = p(t[0]);
    (c1.saturating_sub(r2)..=r1.min(c1)).map(p).filter(|x| *x <= q * (1.0 + 1e-9)).sum::<f64>().min(1.0)
}
fn agree(a: &BTreeMap<usize, bool>, b: &BTreeMap<usize, bool>) -> Option<bool> {
    let mut t = [0; 4];
    a.iter().filter_map(|(r, x)| b.get(r).map(|y| (*x, *y))).for_each(|(x, y)| t[(x as usize) * 2 + y as usize] += 1);
    let (r, c) = ((t[0] + t[1]).min(t[2] + t[3]), (t[0] + t[2]).min(t[1] + t[3]));
    // 兩格都還要看得到兩群（各 ≥ 3 條）才算能測
    (r >= 3 && c >= 3).then(|| t.contains(&0) && fisher(t) < 0.001)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let arg = |i: usize, d: usize| a.get(i).map_or(d, |x| x.parse().unwrap());
    let (most, perms, jobs) = (arg(3, 200), arg(4, 20), arg(5, 8));
    let mix = a.last().is_some_and(|x| x == "mix");
    let het = bam::het(&a[1]);
    let mut w: Vec<(String, i64)> = table(&a[2])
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
    let mut g = Rng::new(7);
    for i in (1..w.len()).rev() {
        w.swap(i, g.below(i + 1));
    }
    w.truncate(most);
    // 每個窗：(可測格, 雙峰格, 可測對, 一致對, 打亂後一致對, 雙峰格的少數比例)
    let r = parallel(&w, jobs, |(c, p)| {
        let v = bam::region(&a[0], c, p - WIN, p + WIN, &het);
        let mut o = (0usize, 0usize, 0usize, 0usize, 0usize, vec![], vec![]);
        // 陽性對照 mix：兩條 HP 混在一起，HP 之間不同的位置應該出現雙峰
        for hp in if mix { 0..=0u8 } else { 1..=2 } {
            let mut bins: BTreeMap<i64, BTreeMap<usize, bool>> = BTreeMap::new();
            for b in 0..2 * WIN / 1000 {
                let lo = p - WIN + b * 1000;
                let m: Vec<(usize, f32)> = v.iter().enumerate().filter(|x| if mix { x.1.hp > 0 } else { x.1.hp == hp }).filter_map(|(i, x)| {
                    let q: Vec<f32> = x.cpg.range(lo..lo + 1000).map(|y| *y.1).collect();
                    (q.len() >= 5).then(|| (i, q.iter().sum::<f32>() / q.len() as f32))
                }).collect();
                if m.len() < 10 {
                    continue;
                }
                o.0 += 1;
                let e: BTreeMap<usize, bool> = m.iter().filter(|x| !(0.25..=0.75).contains(&x.1)).map(|x| (x.0, x.1 > 0.75)).collect();
                // 每格中間值 read 的比例，看門檻是不是太嚴
                o.6.push(1.0 - e.len() as f64 / m.len() as f64);
                let hi = e.values().filter(|x| **x).count();
                let few = hi.min(e.len() - hi);
                if e.len() as f64 >= 0.9 * m.len() as f64 && few >= 4 && few as f64 >= 0.2 * e.len() as f64 {
                    o.1 += 1;
                    o.5.push(few as f64 / e.len() as f64);
                    bins.insert(b, e);
                }
            }
            let k: Vec<_> = bins.iter().collect();
            let mut g = Rng::new(*p as u64 + hp as u64);
            for i in 0..k.len() {
                for j in i + 1..k.len() {
                    if k[j].0 - k[i].0 < 3 {
                        continue;
                    }
                    let Some(x) = agree(k[i].1, k[j].1) else { continue };
                    o.2 += 1;
                    o.3 += x as usize;
                    let id: Vec<usize> = k[j].1.keys().copied().collect();
                    for _ in 0..perms {
                        let mut l: Vec<bool> = k[j].1.values().copied().collect();
                        (1..l.len()).rev().for_each(|a| l.swap(a, g.below(a + 1)));
                        o.4 += agree(k[i].1, &id.iter().copied().zip(l).collect()).unwrap_or(false) as usize;
                    }
                }
            }
        }
        o
    });
    let s = |f: &dyn Fn(&(usize, usize, usize, usize, usize, Vec<f64>, Vec<f64>)) -> usize| r.iter().map(f).sum::<usize>();
    let (bins, two, pairs, ok, null) = (s(&|x| x.0), s(&|x| x.1), s(&|x| x.2), s(&|x| x.3), s(&|x| x.4));
    println!("{} windows; 1-kb bins with >= 10 reads on one haplotype {bins}; two-state bins {two} ({:.2} per Mb of one haplotype)", r.len(), two as f64 / bins as f64 * 1000.0);
    println!("bin pairs >= 2 kb apart, both two-state {pairs}; consistent split {ok} ({:.1}%); shuffled {:.1}%", 100.0 * ok as f64 / pairs.max(1) as f64, 100.0 * null as f64 / (pairs * perms).max(1) as f64);
    println!("windows with a consistent pair {}", r.iter().filter(|x| x.3 > 0).count());
    let f: Vec<f64> = r.iter().flat_map(|x| x.5.clone()).collect();
    println!("minor share of two-state bins, 0.2-0.5 in steps of 0.05: {:?}", (0..6).map(|i| f.iter().filter(|x| ((*x - 0.2) / 0.05 + 1e-9) as usize == i || (i == 5 && **x >= 0.5)).count()).collect::<Vec<_>>());
    let m: Vec<f64> = r.iter().flat_map(|x| x.6.clone()).collect();
    println!("share of reads with intermediate methylation per bin, 0-1 in steps of 0.1: {:?}", (0..10).map(|i| m.iter().filter(|x| ((**x * 10.0) as usize).min(9) == i).count()).collect::<Vec<_>>());
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fisher_and_agreement() {
        // 3+1／1+3：手算 p = 34/70
        assert!((fisher([3, 1, 1, 3]) - 34.0 / 70.0).abs() < 1e-9);
        assert!((fisher([5, 0, 0, 5]) - 2.0 / 252.0).abs() < 1e-9);
        let a: BTreeMap<usize, bool> = (0..20).map(|i| (i, i < 8)).collect();
        assert_eq!(agree(&a, &a), Some(true));
        let b = (0..20).map(|i| (i, i % 2 == 0)).collect();
        assert_eq!(agree(&a, &b), Some(false));
        assert_eq!(agree(&a, &(0..20).map(|i| (i, true)).collect()), None);
    }
}
