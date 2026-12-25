//! 只用甲基化把同一條 HP 的 read 分成兩群：互相一致的 CpG 連成一組，read 依多數決歸邊。
use std::collections::BTreeMap;

/// 一個 CpG：(read 編號, 甲基化了沒)
pub type Call = Vec<(usize, bool)>;

/// Some(true)＝同向一致、Some(false)＝反向一致、None＝不一致或不能測
pub fn link(a: &Call, b: &Call) -> Option<bool> {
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
pub fn block(k: &[(i64, Call)]) -> Vec<(usize, bool)> {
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

/// 只留兩種狀態都夠多的 CpG（≥ 12 條 read、少數那邊 ≥ 4 條且 ≥ 15%）。
pub fn two_state(x: &Call) -> bool {
    let k = x.iter().filter(|y| y.1).count();
    let few = k.min(x.len() - k);
    x.len() >= 12 && few >= 4 && few as f64 >= 0.15 * x.len() as f64
}
/// 每條 read 在分法的哪一邊（平手的不算）。
pub fn sides(k: &[(i64, Call)], b: &[(usize, bool)]) -> BTreeMap<usize, bool> {
    let mut vote: BTreeMap<usize, i64> = BTreeMap::new();
    for &(j, d) in b {
        k[j].1.iter().for_each(|(r, x)| *vote.entry(*r).or_default() += if *x == d { 1 } else { -1 });
    }
    vote.into_iter().filter(|x| x.1 != 0).map(|x| (x.0, x.1 > 0)).collect()
}
