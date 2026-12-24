//! hglink <bam> <het.tsv> <hgreads 的 data_hp.tsv> <最多幾個窗> <打亂次數> <同時幾個> [mix]
//! 不看 SNV：同一條 HP 上，相隔 ≥ 2 kb 的兩個 CpG，把 read 分成的兩群一不一致。clone 造成的分法會一致；隨機的甲基化變動不會。
//! 可用的 CpG：≥ 12 條 read 有明確狀態（≥ 0.8 或 ≤ 0.2），少數那邊 ≥ 4 條且 ≥ 20%。
//! 一致＝共同 read ≥ 10 條、兩邊各 ≥ 3 條、同向（或反向）≥ 90%。虛無＝打亂其中一個 CpG 的 read 標籤。
//! mix：兩條 HP 混在一起當陽性對照，HP 之間不同的 CpG 會造出一致的分法。
use exp::*;
#[path = "../bam.rs"]
mod bam;
use std::collections::BTreeMap;

const WIN: i64 = 10_000;

/// 兩個 CpG 都有狀態的 read 有多一致；不能測就是 None。
fn same(a: &[(usize, bool)], b: &[(usize, bool)]) -> Option<bool> {
    let (mut i, mut j, mut t) = (0, 0, [0usize; 4]);
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            _ => {
                t[(a[i].1 as usize) * 2 + b[j].1 as usize] += 1;
                i += 1;
                j += 1;
            }
        }
    }
    let n: usize = t.iter().sum();
    let few = (t[0] + t[1]).min(t[2] + t[3]).min(t[0] + t[2]).min(t[1] + t[3]);
    (n >= 10 && few >= 3).then(|| (t[0] + t[3]).max(t[1] + t[2]) as f64 >= 0.9 * n as f64)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let arg = |i: usize| a[i].parse::<usize>().unwrap();
    let (most, perms, jobs, mix) = (arg(3), arg(4), arg(5), a.last().unwrap() == "mix");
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
    // 每個窗的每條 HP：(看過的 CpG, 可用的 CpG, 可測對, 一致對, 打亂後一致對)
    let r = parallel(&w, jobs, |(c, p)| {
        let v = bam::region(&a[0], c, p - WIN, p + WIN, &het);
        let mut o = vec![];
        for hp in if mix { 0..=0u8 } else { 1..=2 } {
            let mut m: BTreeMap<i64, Vec<(usize, bool)>> = BTreeMap::new();
            for (i, x) in v.iter().enumerate().filter(|x| if mix { x.1.hp > 0 } else { x.1.hp == hp }) {
                x.cpg.range(p - WIN..p + WIN).filter(|y| !(0.2..0.8).contains(y.1)).for_each(|y| m.entry(*y.0).or_default().push((i, *y.1 >= 0.8)));
            }
            m.retain(|_, x| x.len() >= 12);
            let all = m.len();
            m.retain(|_, x| {
                let k = x.iter().filter(|y| y.1).count();
                let few = k.min(x.len() - k);
                few >= 4 && few as f64 >= 0.2 * x.len() as f64
            });
            let k: Vec<_> = m.iter().collect();
            let mut g = Rng::new(*p as u64 + hp as u64);
            let (mut t, mut ok, mut null) = (0, 0, 0);
            for i in 0..k.len() {
                for j in i + 1..k.len() {
                    if k[j].0 - k[i].0 < 2000 {
                        continue;
                    }
                    let Some(x) = same(k[i].1, k[j].1) else { continue };
                    t += 1;
                    ok += x as usize;
                    let mut l = k[j].1.clone();
                    for _ in 0..perms {
                        for a in (1..l.len()).rev() {
                            let b = g.below(a + 1);
                            let y = l[a].1;
                            l[a].1 = l[b].1;
                            l[b].1 = y;
                        }
                        null += same(k[i].1, &l).unwrap_or(false) as usize;
                    }
                }
            }
            o.push((all, k.len(), t, ok, null));
        }
        o
    });
    let v: Vec<_> = r.into_iter().flatten().collect();
    let s = |f: &dyn Fn(&(usize, usize, usize, usize, usize)) -> usize| v.iter().map(f).sum::<usize>();
    let (all, use_, t, ok, null) = (s(&|x| x.0), s(&|x| x.1), s(&|x| x.2), s(&|x| x.3), s(&|x| x.4));
    println!("{} haplotype windows of 20 kb; CpGs {all}, with two states {use_} ({:.1}%)", v.len(), 100.0 * use_ as f64 / all.max(1) as f64);
    println!("CpG pairs >= 2 kb apart {t}; consistent {ok} ({:.3}%); shuffled {:.3}%", 100.0 * ok as f64 / t.max(1) as f64, 100.0 * null as f64 / (t * perms).max(1) as f64);
    println!("windows with >= 1 / >= 5 / >= 20 consistent pairs: {} / {} / {}", v.iter().filter(|x| x.3 > 0).count(), v.iter().filter(|x| x.3 >= 5).count(), v.iter().filter(|x| x.3 >= 20).count());
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn same_split() {
        let a: Vec<(usize, bool)> = (0..20).map(|i| (i, i < 8)).collect();
        let flip: Vec<(usize, bool)> = a.iter().map(|x| (x.0, !x.1)).collect();
        assert_eq!((same(&a, &a), same(&a, &flip)), (Some(true), Some(true)));
        assert_eq!(same(&a, &(0..20).map(|i| (i, i % 2 == 0)).collect::<Vec<_>>()), Some(false));
        // 共同 read 不到 10 條
        assert_eq!(same(&a[..9], &a), None);
    }
}
