//! meth <T.bam> <N.bam> <het.tsv> <data_hp.tsv> <幾個窗> <執行緒> <輸出.tsv>
//! 腫瘤細胞和正常細胞的 read，只看 CpG 甲基化分不分得開？（標籤＝來自哪個 BAM，只用來訓練／評分）
//! 兩個 BAM 抽成 purity 0.6 的混合。
//! (a) 有標籤：逐 CpG 的甲基化率由其他 4/5 的 read 估，單純貝氏給剩下 1/5 打分。
//! (b) 沒標籤：同一個窗、同一條 HP 的 read 用兩成分 Bernoulli 混合（EM）分兩群；方向不知道，所以取 max(AUC, 1-AUC)，
//!     並用隨機標籤做同樣的事當對照。
use exp::*;
#[path = "../../../../../exp/src/bam.rs"]
mod bam;
use std::collections::BTreeMap;

const HALF: i64 = 15_000;

fn auc(t: &[f64], n: &[f64]) -> f64 {
    let mut s = 0.0;
    for a in t {
        for b in n {
            s += if a > b { 1.0 } else if a == b { 0.5 } else { 0.0 };
        }
    }
    s / (t.len() * n.len()) as f64
}

/// read 的二元呼叫：(CpG, 甲基化)
type Bits = Vec<(i64, bool)>;

fn rate(v: &[(&Bits, f64)]) -> BTreeMap<i64, (f64, f64)> {
    let mut m: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
    for (b, w) in v {
        for (p, x) in b.iter() {
            let e = m.entry(*p).or_default();
            e.0 += w * *x as u8 as f64;
            e.1 += w;
        }
    }
    m
}

fn llr(b: &Bits, t: &BTreeMap<i64, (f64, f64)>, n: &BTreeMap<i64, (f64, f64)>) -> f64 {
    let q = |m: &BTreeMap<i64, (f64, f64)>, p: &i64, x: bool| {
        let (k, z) = m.get(p).copied().unwrap_or((0.0, 0.0));
        let f = (k + 0.5) / (z + 1.0);
        (if x { f } else { 1.0 - f }).ln()
    };
    b.iter().map(|(p, x)| q(t, p, *x) - q(n, p, *x)).sum()
}

/// 兩成分混合，回傳每條 read 的分數（成分 1 對成分 2 的對數比）
fn em(v: &[&Bits], r: &mut Rng) -> Vec<f64> {
    let mut best = (f64::NEG_INFINITY, vec![0.0; v.len()]);
    for _ in 0..8 {
        let mut z: Vec<f64> = v.iter().map(|_| r.unit()).collect();
        let mut s = vec![0.0; v.len()];
        let mut fit = 0.0;
        for _ in 0..30 {
            let a = rate(&v.iter().zip(&z).map(|(b, w)| (*b, *w)).collect::<Vec<_>>());
            let b = rate(&v.iter().zip(&z).map(|(b, w)| (*b, 1.0 - *w)).collect::<Vec<_>>());
            let w = z.iter().sum::<f64>() / z.len() as f64;
            let prior = (w.clamp(0.05, 0.95) / (1.0 - w.clamp(0.05, 0.95))).ln();
            s = v.iter().map(|x| llr(x, &a, &b)).collect();
            z = s.iter().map(|x| 1.0 / (1.0 + (-(x + prior)).exp())).collect();
            fit = s.iter().map(|x| (x + prior).abs()).sum::<f64>();
        }
        if fit > best.0 {
            best = (fit, s);
        }
    }
    best.1
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (most, jobs) = (a[4].parse::<usize>().unwrap(), a[5].parse::<usize>().unwrap());
    let het = bam::het(&a[2]);
    let mut w: Vec<(String, i64)> = table(&a[3]).unwrap().iter().map(|r| {
        let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
        (f[3].to_string(), f[2].parse().unwrap())
    }).collect();
    let mut g = Rng::new(5);
    for i in (1..w.len()).rev() {
        w.swap(i, g.below(i + 1));
    }
    w.truncate(most);
    let out: Vec<(String, Vec<(f64, bool, usize)>, Vec<[f64; 3]>)> = parallel(&w, jobs, |(c, p)| {
        let mut r = Rng::new(*p as u64);
        let mut v: Vec<(bool, u8, Bits)> = vec![];
        let get = |b: &str| bam::region(b, c, p - HALF, p + HALF, &het);
        let (mut t, n) = (get(&a[0]), get(&a[1]));
        // purity 0.6：腫瘤 read 數 = 1.5 × 正常 read 數
        for i in (1..t.len()).rev() {
            t.swap(i, r.below(i + 1));
        }
        t.truncate((n.len() as f64 * 1.5) as usize);
        for (l, x) in t.iter().map(|x| (true, x)).chain(n.iter().map(|x| (false, x))) {
            let b: Bits = x.cpg.iter().filter(|y| !(0.2..0.8).contains(y.1)).map(|y| (*y.0, *y.1 >= 0.8)).collect();
            if b.len() >= 10 {
                v.push((l, x.hp, b));
            }
        }
        for i in (1..v.len()).rev() {
            v.swap(i, r.below(i + 1));
        }
        // (a)
        let mut sup = vec![];
        for f in 0..5 {
            let side = |l: bool| rate(&v.iter().enumerate().filter(|(i, x)| i % 5 != f && x.0 == l).map(|(_, x)| (&x.2, 1.0)).collect::<Vec<_>>());
            let (t, n) = (side(true), side(false));
            for (_, x) in v.iter().enumerate().filter(|(i, _)| i % 5 == f) {
                sup.push((llr(&x.2, &t, &n), x.0, x.2.len()));
            }
        }
        // (b)
        let mut un = vec![];
        for h in 1..=2u8 {
            let q: Vec<&(bool, u8, Bits)> = v.iter().filter(|x| x.1 == h).collect();
            let (t, n) = (q.iter().filter(|x| x.0).count(), q.iter().filter(|x| !x.0).count());
            if t < 8 || n < 8 {
                continue;
            }
            let s = em(&q.iter().map(|x| &x.2).collect::<Vec<_>>(), &mut r);
            let split = |lab: &[bool]| {
                let k = |l: bool| s.iter().zip(lab).filter(|x| *x.1 == l).map(|x| *x.0).collect::<Vec<f64>>();
                let x = auc(&k(true), &k(false));
                x.max(1.0 - x)
            };
            let mut lab: Vec<bool> = q.iter().map(|x| x.0).collect();
            let real = split(&lab);
            for i in (1..lab.len()).rev() {
                lab.swap(i, r.below(i + 1));
            }
            un.push([real, split(&lab), q.len() as f64]);
        }
        (format!("{c}\t{p}"), sup, un)
    });
    let part = |v: &[(f64, bool, usize)]| {
        let k = |l: bool| v.iter().filter(|x| x.1 == l).map(|x| x.0).collect::<Vec<f64>>();
        (k(true), k(false))
    };
    let med = |mut v: Vec<f64>| { v.sort_by(f64::total_cmp); if v.is_empty() { f64::NAN } else { v[v.len() / 2] } };
    let all: Vec<(f64, bool, usize)> = out.iter().flat_map(|x| x.1.clone()).collect();
    let (t, n) = part(&all);
    println!("{} windows; reads tumour {} normal {}", out.len(), t.len(), n.len());
    println!("(a) labelled, pooled AUC {:.3}; per window median {:.3}", auc(&t, &n), med(out.iter().map(|x| part(&x.1)).filter(|x| !x.0.is_empty() && !x.1.is_empty()).map(|x| auc(&x.0, &x.1)).collect()));
    for (lo, hi) in [(10, 50), (50, 100), (100, 200), (200, 100000)] {
        let (t, n) = part(&all.iter().filter(|x| (lo..hi).contains(&x.2)).copied().collect::<Vec<_>>());
        if !t.is_empty() && !n.is_empty() {
            println!("    CpG {lo}-{hi}: AUC {:.3} ({} + {})", auc(&t, &n), t.len(), n.len());
        }
    }
    let mut s = n.clone();
    s.sort_by(|a, b| b.total_cmp(a));
    for f in [0.01, 0.05, 0.1] {
        let c = s[(s.len() as f64 * f) as usize];
        println!("    normal kept {f}: tumour kept {:.3}", t.iter().filter(|x| **x > c).count() as f64 / t.len() as f64);
    }
    let u: Vec<[f64; 3]> = out.iter().flat_map(|x| x.2.clone()).collect();
    println!("(b) unlabelled, {} window x HP: median AUC {:.3}, random labels {:.3}; AUC >= 0.9 in {}, random {}", u.len(), med(u.iter().map(|x| x[0]).collect()), med(u.iter().map(|x| x[1]).collect()), u.iter().filter(|x| x[0] >= 0.9).count(), u.iter().filter(|x| x[1] >= 0.9).count());
    let rows: String = out.iter().map(|x| format!("{}\t{}\t{}\n", x.0, x.1.len(), x.2.iter().map(|y| format!("{:.3}/{:.3}", y[0], y[1])).collect::<Vec<_>>().join(","))).collect();
    std::fs::write(&a[6], rows).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn auc_and_em() {
        assert_eq!(auc(&[2.0, 3.0], &[1.0, 2.0]), 0.875);
        let x: Bits = (0..20).map(|i| (i, true)).collect();
        let y: Bits = (0..20).map(|i| (i, false)).collect();
        let v: Vec<&Bits> = vec![&x, &x, &x, &y, &y];
        let s = em(&v, &mut Rng::new(1));
        assert!(s[0].signum() == s[2].signum() && s[0].signum() != s[3].signum());
    }
}
