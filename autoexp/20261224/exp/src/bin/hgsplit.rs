//! hgsplit <bam[,bam…]> <het.tsv> <hgreads 的 data_hp.tsv> <輸出.tsv> <打亂次數> <同時幾個>
//! 子群 SNV 附近 ± 10 kb：只用甲基化把同一條 HP 的 read 分成兩群（不看 SNV），再和 SNV 的有／沒有突變比。
//! 分法＝互相一致的 CpG（相隔 ≥ 500 bp、同向或反向 ≥ 90%）連成的最大一組，read 依多數決歸邊；組裡最遠的兩個 CpG 要相隔 ≥ 2 kb。
//! 合得來＝2×2 表有一格是 0（同一枝、祖孫、或兄弟），而且 Fisher p < 0.01。虛無＝打亂 SNV 標籤。
//! 像另一條 HP＝組裡的 CpG，其中一邊的 read 和另一條 HP 的多數狀態相同、另一邊相反：可能只是 HP 分錯。
use exp::*;
#[path = "../bam.rs"]
mod bam;
use std::collections::BTreeMap;

const WIN: i64 = 10_000;
type Call = Vec<(usize, bool)>;

fn ln_fact(n: usize) -> f64 {
    (2..=n).map(|i| (i as f64).ln()).sum()
}
fn fisher(t: [usize; 4]) -> f64 {
    let (r1, r2, c1) = (t[0] + t[1], t[2] + t[3], t[0] + t[2]);
    let n = r1 + r2;
    let p = |a: usize| (ln_fact(r1) + ln_fact(r2) + ln_fact(c1) + ln_fact(n - c1) - ln_fact(n) - ln_fact(a) - ln_fact(r1 - a) - ln_fact(c1 - a) - ln_fact(r2 + a - c1)).exp();
    let q = p(t[0]);
    (c1.saturating_sub(r2)..=r1.min(c1)).map(p).filter(|x| *x <= q * (1.0 + 1e-9)).sum::<f64>().min(1.0)
}
/// Some(true)＝同向一致、Some(false)＝反向一致、None＝不一致或不能測
fn link(a: &Call, b: &Call) -> Option<bool> {
    let m: BTreeMap<usize, bool> = a.iter().copied().collect();
    let mut t = [0usize; 4];
    b.iter().filter_map(|(r, y)| m.get(r).map(|x| (*x, *y))).for_each(|(x, y)| t[(x as usize) * 2 + y as usize] += 1);
    let n: usize = t.iter().sum();
    let few = (t[0] + t[1]).min(t[2] + t[3]).min(t[0] + t[2]).min(t[1] + t[3]);
    if n < 10 || few < 3 {
        return None;
    }
    let s = t[0] + t[3];
    if s as f64 >= 0.9 * n as f64 { Some(true) } else if s as f64 <= 0.1 * n as f64 { Some(false) } else { None }
}
/// 最大的一組互相一致的 CpG：回傳 (CpG 編號, 方向)。
fn block(k: &[(i64, Call)]) -> Vec<(usize, bool)> {
    let mut adj: Vec<Vec<(usize, bool)>> = vec![vec![]; k.len()];
    for i in 0..k.len() {
        for j in i + 1..k.len() {
            if k[j].0 - k[i].0 >= 500 {
                if let Some(s) = link(&k[i].1, &k[j].1) {
                    adj[i].push((j, s));
                    adj[j].push((i, s));
                }
            }
        }
    }
    let mut seen = vec![false; k.len()];
    let mut best = vec![];
    for i in 0..k.len() {
        if seen[i] {
            continue;
        }
        seen[i] = true;
        let (mut c, mut at) = (vec![(i, true)], 0);
        while at < c.len() {
            let (x, d) = c[at];
            for &(y, s) in &adj[x] {
                if !seen[y] {
                    seen[y] = true;
                    c.push((y, d == s));
                }
            }
            at += 1;
        }
        let span = c.iter().map(|x| k[x.0].0).max().unwrap() - c.iter().map(|x| k[x.0].0).min().unwrap();
        if span >= 2000 && c.len() > best.len() {
            best = c;
        }
    }
    best
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (perms, jobs) = (a[4].parse::<usize>().unwrap(), a[5].parse::<usize>().unwrap());
    let strict = a.last().unwrap() == "strict";
    let het = bam::het(&a[1]);
    let mut w = vec![];
    for r in table(&a[2]).unwrap() {
        let h = match r["snv_hp"].as_str() { "HP1" => 1u8, "HP2" => 2, _ => continue };
        let g = |c: &str, h: u8| -> f64 { r[&format!("{c}_hp{h}")].parse().unwrap() };
        let (x, n) = (g("alt", h), g("alt", h) + g("ref", h));
        // 另一條 HP 還在（≥ 5 條），才是 1+1；VAF 在 0.15–0.85 才是子群
        if x >= 4.0 && n - x >= 4.0 && n >= 12.0 && (0.15..=0.85).contains(&(x / n)) && g("alt", 3 - h) <= 1.0 && g("ref", 3 - h) >= 5.0 {
            let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
            w.push((r["mutation_id"].clone(), f[3].to_string(), f[2].parse::<i64>().unwrap(), f[1].as_bytes()[0], f[0].as_bytes()[0], h));
        }
    }
    let rows = parallel(&w, jobs, |(id, c, p, rf, al, own)| {
        let mut v: Vec<bam::Read> = a[0].split(',').flat_map(|b| bam::region(b, c, p - WIN, p + WIN, &het)).collect();
        if strict {
            bam::strict(&mut v);
        }
        let mut m: BTreeMap<i64, Call> = BTreeMap::new();
        let mut other: BTreeMap<i64, (usize, usize)> = BTreeMap::new();
        for (i, x) in v.iter().enumerate().filter(|x| x.1.hp > 0) {
            for y in x.cpg.range(p - WIN..p + WIN).filter(|y| !(0.2..0.8).contains(y.1)) {
                if x.hp == *own {
                    m.entry(*y.0).or_default().push((i, *y.1 >= 0.8));
                } else {
                    let e = other.entry(*y.0).or_default();
                    e.0 += (*y.1 >= 0.8) as usize;
                    e.1 += 1;
                }
            }
        }
        m.retain(|_, x| {
            let k = x.iter().filter(|y| y.1).count();
            let few = k.min(x.len() - k);
            x.len() >= 12 && few >= 4 && few as f64 >= 0.15 * x.len() as f64
        });
        let k: Vec<(i64, Call)> = m.into_iter().collect();
        let b = block(&k);
        let mut vote: BTreeMap<usize, i64> = BTreeMap::new();
        for &(j, d) in &b {
            k[j].1.iter().for_each(|(r, x)| *vote.entry(*r).or_default() += if *x == d { 1 } else { -1 });
        }
        // 兩邊各自和另一條 HP 多像
        let (mut like, mut told) = ([0usize; 2], 0usize);
        for &(j, d) in &b {
            if let Some(&(x, n)) = other.get(&k[j].0) {
                if n >= 5 && (x * 5 >= n * 4 || x * 5 <= n) {
                    told += 1;
                    like[((x * 2 > n) == d) as usize] += 1;
                }
            }
        }
        let side: BTreeMap<usize, bool> = vote.iter().filter(|x| *x.1 != 0).map(|x| (*x.0, *x.1 > 0)).collect();
        let mut snv: Vec<(usize, bool)> = vec![];
        for (i, x) in v.iter().enumerate().filter(|x| x.1.hp == *own) {
            match x.base.get(p) {
                Some(q) if q == al => snv.push((i, true)),
                Some(q) if q == rf => snv.push((i, false)),
                _ => {}
            }
        }
        let tab = |s: &[(usize, bool)]| {
            let mut t = [0usize; 4];
            s.iter().filter_map(|(r, x)| side.get(r).map(|y| (*x, *y))).for_each(|(x, y)| t[(x as usize) * 2 + y as usize] += 1);
            t
        };
        let fit = |t: [usize; 4]| t.contains(&0) && fisher(t) < 0.01;
        let t = tab(&snv);
        let mut g = Rng::new(*p as u64);
        let mut l = snv.clone();
        let clash = |t: [usize; 4]| t.iter().all(|x| *x >= 2);
        let (mut null, mut null4) = (0, 0);
        for _ in 0..perms {
            for a in (1..l.len()).rev() {
                let b = g.below(a + 1);
                let y = l[a].1;
                l[a].1 = l[b].1;
                l[b].1 = y;
            }
            let t = tab(&l);
            null += fit(t) as usize;
            null4 += clash(t) as usize;
        }
        let n = side.len().max(1) as f64;
        format!(
            "{id}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{:.2e}\t{}\t{:.4}\t{:.2}\t{}\t{:.4}",
            k.len(),
            b.len(),
            side.values().filter(|x| **x).count() as f64 / n,
            t[3],
            t[2],
            t[1],
            t[0],
            fisher(t),
            fit(t) as u8,
            null as f64 / perms as f64,
            if told < 5 { -1.0 } else { like[0].max(like[1]) as f64 / told as f64 },
            clash(t) as u8,
            null4 as f64 / perms as f64
        )
    });
    std::fs::write(&a[3], format!("mutation_id\tcpg_two_state\tblock_cpgs\tshare_a\talt_a\talt_b\tref_a\tref_b\tp\tfits\tnull\tlike_other_hp\tclash\tclash_null\n{}\n", rows.join("\n"))).unwrap();
    let f: Vec<Vec<f64>> = rows.iter().map(|r| r.split('\t').skip(1).map(|x| x.parse().unwrap()).collect()).collect();
    let has: Vec<&Vec<f64>> = f.iter().filter(|x| x[1] >= 3.0 && x[3] + x[4] + x[5] + x[6] >= 10.0).collect();
    let sum = |v: &[&Vec<f64>], i: usize| v.iter().map(|x| x[i]).sum::<f64>();
    println!("{} subclonal SNVs with the other haplotype present; {} have a methylation split (>= 3 CpGs over >= 2 kb) covered by >= 10 of the SNV's reads", f.len(), has.len());
    println!("split fits the SNV (a zero cell and p < 0.01): {} ; expected after shuffling {:.1}", sum(&has, 8), sum(&has, 9));
    println!("split contradicts the SNV (all four cells >= 2): {} ; expected after shuffling {:.1}", sum(&has, 11), sum(&has, 12));
    let clean: Vec<&Vec<f64>> = has.iter().filter(|x| x[10] >= 0.0 && x[10] < 0.8).copied().collect();
    println!("of those, splits that do NOT look like the other haplotype: {} ; fit {} ; shuffled {:.1}", clean.len(), sum(&clean, 8), sum(&clean, 9));
    println!("    contradict {} ; shuffled {:.1}", sum(&clean, 11), sum(&clean, 12));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn largest_block() {
        let s = |f: &dyn Fn(usize) -> bool| -> Call { (0..20).map(|i| (i, f(i))).collect() };
        let k = vec![(0, s(&|i| i < 8)), (1000, s(&|i| i >= 8)), (2500, s(&|i| i < 8)), (3000, s(&|i| i % 2 == 0))];
        let b = block(&k);
        assert_eq!(b, vec![(0, true), (1, false), (2, true)]);
        assert_eq!(link(&k[0].1, &k[3].1), None);
        assert!((fisher([3, 1, 1, 3]) - 34.0 / 70.0).abs() < 1e-9);
    }
}
