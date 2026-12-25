//! 每個群數的邊際似然：樹、clone 細胞比例、群大小都對先驗積分（SMC，從先驗逐步加溫到後驗）。
//! 先驗：樹＝所有以主幹為根的樹等機率；細胞比例與群大小＝均勻的 Dirichlet(1)。
use crate::mix::*;
use crate::*;

#[derive(Clone)]
pub struct Particle {
    pub t: Theta,
    pub l: f64,
    /// 第二段加溫時，只看單 SNV 的對數似然
    s: f64,
    /// 樣式表：只換群大小時不用重算
    tab: std::rc::Rc<Tables>,
}

#[derive(Clone, Copy, Debug)]
pub struct Opt {
    pub particles: usize,
    pub sweeps: usize,
    pub kmin: usize,
    pub kmax: usize,
    pub reps: usize,
    pub seed: u64,
    pub trunk: Trunk,
    /// 多一個中性尾巴成分（資料要先 `set_tail`）
    pub tail: bool,
    /// 細胞比例的 Dirichlet 參數（1＝均勻）
    pub alpha: f64,
}

/// 讀 `post.tsv`：第 i 格是 i＋1 群的對數邊際似然；沒算到的群數是負無限大。
pub fn read_post(text: &str) -> Vec<f64> {
    let mut v = vec![];
    for l in text.lines().skip(1).filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        let k: usize = f[0].parse().unwrap();
        if v.len() < k {
            v.resize(k, f64::NEG_INFINITY);
        }
        v[k - 1] = f[1].parse().unwrap();
    }
    v
}

pub fn logsum(x: &[f64]) -> f64 {
    let m = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if m == f64::NEG_INFINITY { m } else { m + x.iter().map(|v| (v - m).exp()).sum::<f64>().ln() }
}

fn simplex(k: usize, r: &mut Rng) -> Vec<f64> {
    let x: Vec<f64> = (0..k).map(|_| r.exp().max(1e-12)).collect();
    let s: f64 = x.iter().sum();
    x.iter().map(|v| v / s).collect()
}

/// 群的 SNV 比例怎麼給先驗。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Trunk {
    /// 所有群一視同仁：均勻 Dirichlet。群數越多，主幹佔大半就越不可能
    Same,
    /// 主幹比例自己一個均勻先驗、和群數無關；其餘各群均勻 Dirichlet
    Free,
    /// 主幹比例固定（只給上限用：模擬器的設定）
    Fixed(f64),
}

/// 相對於「細胞比例與 SNV 比例都是均勻 Dirichlet」的先驗對數密度（差一個只和群數有關的常數，抽樣起點已含）。
fn lnp(t: &Theta, o: &Opt) -> f64 {
    let k = t.pi.len();
    let mut l = 0.0;
    if o.trunk == Trunk::Free && k > 2 {
        l -= (k - 2) as f64 * (1.0 - t.w[0]).max(1e-300).ln();
    }
    if o.alpha != 1.0 {
        l += (o.alpha - 1.0) * t.pi.iter().map(|x| x.max(1e-300).ln()).sum::<f64>();
    }
    l
}

/// 從先驗抽群的 SNV 比例。
fn shares(k: usize, o: &Opt, r: &mut Rng) -> Vec<f64> {
    let w0 = match o.trunk {
        Trunk::Same => return simplex(k, r),
        _ if k == 1 => return vec![1.0],
        Trunk::Free => r.unit().clamp(1e-9, 1.0 - 1e-9),
        Trunk::Fixed(x) => x,
    };
    std::iter::once(w0).chain(simplex(k - 1, r).into_iter().map(|x| x * (1.0 - w0))).collect()
}

/// 從 Dirichlet(alpha) 抽細胞比例；只支援 1 與 0.5（0.5 的 gamma ＝ 常態平方的一半）。
fn cells(k: usize, o: &Opt, r: &mut Rng) -> Vec<f64> {
    if o.alpha == 1.0 {
        return simplex(k, r);
    }
    assert!(o.alpha == 0.5, "alpha must be 1 or 0.5");
    let x: Vec<f64> = (0..k).map(|_| (0.5 * r.normal().powi(2)).max(1e-12)).collect();
    let s: f64 = x.iter().sum();
    x.iter().map(|v| v / s).collect()
}

/// 均勻抽一棵有標籤、以 0 為根的樹（Prüfer）。
fn tree(k: usize, r: &mut Rng) -> Vec<usize> {
    if k == 1 {
        return vec![ROOT];
    }
    let code: Vec<usize> = (0..k - 2).map(|_| r.below(k)).collect();
    let mut deg = vec![1; k];
    code.iter().for_each(|&c| deg[c] += 1);
    let mut adj = vec![vec![]; k];
    for &c in &code {
        let leaf = (0..k).find(|&x| deg[x] == 1).unwrap();
        adj[leaf].push(c);
        adj[c].push(leaf);
        deg[leaf] = 0;
        deg[c] -= 1;
    }
    let e: Vec<usize> = (0..k).filter(|&x| deg[x] == 1).collect();
    adj[e[0]].push(e[1]);
    adj[e[1]].push(e[0]);
    let mut par = vec![ROOT; k];
    let mut todo = vec![0];
    while let Some(x) = todo.pop() {
        for &y in &adj[x] {
            if y != par[x] {
                par[y] = x;
                todo.push(y);
            }
        }
    }
    par
}

fn below(par: &[usize], v: usize, mut x: usize) -> bool {
    while x != ROOT {
        if x == v {
            return true;
        }
        x = par[x];
    }
    false
}

/// 把 `v` 裡的量在兩個位置之間搬（加總不變、對稱）。
fn shift(v: &mut [f64], r: &mut Rng, wide: bool) -> bool {
    let (i, j) = (r.below(v.len()), r.below(v.len() - 1));
    let j = if j >= i { j + 1 } else { j };
    let s = v[i] + v[j];
    let x = if wide { r.unit() * s } else { v[i] + 0.2 * 10f64.powf(-2.5 * r.unit()) * r.normal() };
    if x <= 1e-12 || x >= s - 1e-12 {
        return false;
    }
    v[i] = x;
    v[j] = s - x;
    true
}

/// 從先驗抽 purity：常態（截在 0.05–1），標準差 0 就是固定值。
fn purity(d: &Data, r: &mut Rng) -> f64 {
    loop {
        let x = d.purity + d.purity_sd * r.normal();
        if d.purity_sd == 0.0 || (0.05..=1.0).contains(&x) {
            return x;
        }
    }
}

/// 換 purity：8 = CCF 不變，9 = 主幹以外每群的期望比例（CCF × purity）不變。回傳先驗比值加 Jacobian 的對數。
fn move_purity(d: &Data, t: &mut Theta, kind: usize, r: &mut Rng) -> Option<f64> {
    let new = t.rho + 0.05 * 10f64.powf(-2.0 * r.unit()) * r.normal();
    if !(0.05..=1.0).contains(&new) {
        return None;
    }
    let z = |x: f64| -0.5 * ((x - d.purity) / d.purity_sd).powi(2);
    let mut l = z(new) - z(t.rho);
    if kind == 9 {
        let s = t.rho / new;
        t.pi[1..].iter_mut().for_each(|x| *x *= s);
        t.pi[0] = 1.0 - t.pi[1..].iter().sum::<f64>();
        if t.pi[0] <= 1e-12 {
            return None;
        }
        l += (t.pi.len() - 1) as f64 * s.ln();
    }
    t.rho = new;
    Some(l)
}

/// 提一個新的參數；回傳 false 表示提案不合法。所有提案都是對稱的，先驗是均勻的，所以只比似然。
fn propose(t: &mut Theta, kind: usize, r: &mut Rng) -> bool {
    let k = t.pi.len();
    let two = |r: &mut Rng| {
        let (i, j) = (1 + r.below(k - 1), 1 + r.below(k - 2));
        (i, if j >= i { j + 1 } else { j })
    };
    match kind {
        0 => shift(&mut t.pi, r, false),
        1 => shift(&mut t.w, r, false),
        2 => shift(&mut t.pi, r, true),
        3 => shift(&mut t.w, r, true),
        // 換親代：4 = 細胞比例不變，5 = 每群的 CCF 不變
        4 | 5 if k > 2 => {
            let v = 1 + r.below(k - 1);
            let ok: Vec<usize> = (0..k).filter(|&x| !below(&t.par, v, x)).collect();
            let (p, q) = (t.par[v], ok[r.below(ok.len())]);
            if p == q {
                return false;
            }
            if kind == 5 {
                let c = t.ccf()[v];
                t.pi[p] += c;
                t.pi[q] -= c;
                if t.pi[q] <= 1e-12 {
                    return false;
                }
            }
            t.par[v] = q;
            true
        }
        6 if k > 2 => {
            let (i, j) = two(r);
            t.w.swap(i, j);
            true
        }
        7 if k > 2 => {
            let (i, j) = two(r);
            t.pi.swap(i, j);
            true
        }
        _ => false,
    }
}

fn particle(d: &Data, t: Theta) -> Particle {
    let tab = std::rc::Rc::new(d.tables(&t));
    Particle { l: d.with(&t, &tab), s: 0.0, t, tab }
}

/// 回傳 (對數邊際似然, 後驗粒子)。
/// 有 `pre`（同一份資料、不看整條 read 樣式）時分兩段加溫：先驗 → 只看單 SNV 的後驗（便宜）→ 完整後驗。
/// 兩段的對數邊際似然相加，和直接從先驗加溫是同一個量。
pub fn run(d: &Data, k: usize, o: &Opt, r: &mut Rng) -> (f64, Vec<Particle>) {
    if k == 1 && d.purity_sd == 0.0 && !o.tail {
        let t = Theta { pi: vec![1.0], w: vec![1.0], par: vec![ROOT], rho: d.purity };
        let l = d.fast(&t);
        return (l, vec![particle(d, t)]);
    }
    let first = d.pre.as_deref().unwrap_or(d);
    let mut p: Vec<Particle> = (0..o.particles)
        .map(|_| {
            let t = Theta { pi: cells(k, o, r), w: if o.tail { simplex(k + 1, r) } else { shares(k, o, r) }, par: tree(k, r), rho: purity(d, r) };
            particle(first, t)
        })
        .collect();
    let mut z = stage(None, first, &mut p, o, r);
    if d.pre.is_some() {
        p = p
            .into_iter()
            .map(|x| {
                let y = particle(d, x.t);
                Particle { s: x.l, ..y }
            })
            .collect();
        z += stage(Some(first), d, &mut p, o, r);
    }
    (z, p)
}

/// 從「先驗 × a 的似然」加溫到「先驗 × d 的似然」；回傳兩者邊際似然的對數比。粒子的 `l` 是 d、`s` 是 a 的對數似然（沒有 a 就是 0）。
fn stage(a: Option<&Data>, d: &Data, p: &mut Vec<Particle>, o: &Opt, r: &mut Rng) -> f64 {
    let n = p.len();
    let k = p[0].t.pi.len();
    let (mut b, mut z) = (0.0, 0.0);
    while b < 1.0 {
        // 下一個溫度：有效粒子數剩 60%
        let ess = |x: f64| {
            let w: Vec<f64> = p.iter().map(|q| x * (q.l - q.s)).collect();
            let v: Vec<f64> = w.iter().map(|a| 2.0 * a).collect();
            (2.0 * logsum(&w) - logsum(&v)).exp()
        };
        let mut step = 1.0 - b;
        if ess(step) < 0.6 * n as f64 {
            let (mut lo, mut hi) = (0.0, step);
            for _ in 0..50 {
                let m = 0.5 * (lo + hi);
                if ess(m) < 0.6 * n as f64 { hi = m } else { lo = m }
            }
            step = lo.max(1e-9);
        }
        b = (b + step).min(1.0);
        let w: Vec<f64> = p.iter().map(|q| step * (q.l - q.s)).collect();
        let s = logsum(&w);
        z += s - (n as f64).ln();
        // 系統重抽
        let (mut u, mut c, mut i) = (r.unit() / n as f64, (w[0] - s).exp(), 0);
        let mut q = Vec::with_capacity(n);
        for _ in 0..n {
            while u > c && i + 1 < n {
                i += 1;
                c += (w[i] - s).exp();
            }
            q.push(p[i].clone());
            u += 1.0 / n as f64;
        }
        *p = q;
        let extra = if b >= 1.0 { 3 } else { 1 };
        for x in p.iter_mut() {
            for _ in 0..o.sweeps * extra {
                let base = if k > 1 { k } else { 0 };
                let kinds = (0..base).map(|_| 0).chain((0..base.max(o.tail as usize)).map(|_| 1)).chain(if k > 1 { 2..8 } else if o.tail { 3..4 } else { 0..0 }).chain(if d.purity_sd > 0.0 { 8..10 } else { 0..0 });
                for kind in kinds {
                    let mut t = x.t.clone();
                    let prior = if kind < 8 { propose(&mut t, kind, r).then_some(0.0) } else { move_purity(d, &mut t, kind, r) };
                    let Some(prior) = prior else { continue };
                    if matches!(o.trunk, Trunk::Fixed(_)) && t.w[0] != x.t.w[0] {
                        continue;
                    }
                    let prior = prior + lnp(&t, o) - lnp(&x.t, o);
                    let s = a.map_or(0.0, |a| a.fast(&t));
                    // 1、3、6 只換群大小
                    let tab = if matches!(kind, 1 | 3 | 6) { x.tab.clone() } else { std::rc::Rc::new(d.tables(&t)) };
                    let l = d.with(&t, &tab);
                    if (b * (l - x.l) + (1.0 - b) * (s - x.s) + prior).exp() > r.unit() {
                        *x = Particle { t, l, s, tab };
                    }
                }
            }
        }
    }
    z
}

/// 一棵樹的完整答案。
pub struct Fit {
    /// (群數, 對數邊際似然, 重複之間的差)
    pub z: Vec<(usize, f64, f64)>,
    pub particles: Vec<Vec<Particle>>,
}

/// 群數從 `kmin` 起往上算；連續兩個群數比目前最好的低 12 以上就停。
pub fn fit(d: &Data, o: &Opt) -> Fit {
    let (mut z, mut ps): (Vec<(usize, f64, f64)>, Vec<Vec<Particle>>) = (vec![], vec![]);
    let mut low = 0;
    for k in o.kmin..=o.kmax {
        let mut r = Rng::new(o.seed.wrapping_mul(1000) + k as u64);
        let (mut one, mut all) = (vec![], vec![]);
        for _ in 0..if k == 1 && !o.tail { 1 } else { o.reps } {
            let (a, p) = run(d, k, o, &mut r);
            one.push(a);
            all.extend(p);
        }
        let v = logsum(&one) - (one.len() as f64).ln();
        let spread = one.iter().copied().fold(f64::NEG_INFINITY, f64::max) - one.iter().copied().fold(f64::INFINITY, f64::min);
        let top = z.iter().map(|x: &(usize, f64, f64)| x.1).fold(f64::NEG_INFINITY, f64::max);
        z.push((k, v, spread));
        ps.push(all);
        low = if v < top - 12.0 { low + 1 } else { 0 };
        if low == 2 {
            break;
        }
    }
    Fit { z, particles: ps }
}

impl Fit {
    /// 群數的後驗（各群數先驗相等）。
    pub fn posterior(&self) -> Vec<f64> {
        let z: Vec<f64> = self.z.iter().map(|x| x.1).collect();
        let s = logsum(&z);
        z.iter().map(|x| (x - s).exp()).collect()
    }
    /// 群數 `k` 裡最常見的樹形，和這個樹形裡似然最高的參數。
    pub fn best(&self, k: usize) -> (&Theta, f64) {
        let p = &self.particles[self.z.iter().position(|x| x.0 == k).unwrap()];
        let mut n: BTreeMap<String, usize> = BTreeMap::new();
        p.iter().for_each(|x| *n.entry(x.t.shape()).or_default() += 1);
        let (s, c) = n.iter().max_by_key(|x| x.1).unwrap();
        let t = p.iter().filter(|x| &x.t.shape() == s).max_by(|a, b| a.l.total_cmp(&b.l)).unwrap();
        (&t.t, *c as f64 / p.len() as f64)
    }
}

/// 後驗抽一次標籤，哪些群有 ≥ `min` 個 SNV（只用各 SNV 自己的讀數；相連的 read 不影響個數多少）。
fn visible(d: &Data, t: &Theta, min: usize, r: &mut Rng) -> Vec<bool> {
    let (k, v) = (t.pi.len(), t.vaf());
    let m = t.w.len();
    // 有尾巴時兩邊要用同一份讀數（含相連的 read）才能比
    let d = if m > k { d.pre.as_deref().unwrap_or(d) } else { d };
    let w = d.share(t, &v);
    let tail = d.tail_all(t);
    let mut n = vec![0; m];
    let mut p = vec![0.0; m];
    for i in 0..d.len() {
        (0..k).for_each(|j| p[j] = w[j] * d.fits(i, v[j]));
        if m > k {
            p[k] = w[k] * tail[i];
        }
        let mut u = r.unit() * p.iter().sum::<f64>();
        let j = (0..m - 1).find(|&j| { u -= p[j]; u < 0.0 }).unwrap_or(m - 1);
        n[j] += 1;
    }
    n[..k].iter().enumerate().map(|(j, x)| j == 0 || *x >= min).collect()
}

impl Fit {
    /// 後驗樣本：(權重, 主幹以外、至少有 `min` 個 SNV 的群的 CCF)。權重加總是 1（省略機率 < 1e-4 的群數）。
    pub fn draws(&self, d: &Data, min: usize, seed: u64) -> Vec<(f64, Vec<f64>)> {
        let mut r = Rng::new(seed ^ 0xD4A5);
        let mut o = vec![];
        for (p, q) in self.posterior().iter().zip(&self.particles).filter(|x| *x.0 > 1e-4) {
            for x in q {
                let on = visible(d, &x.t, min, &mut r);
                o.push((p / q.len() as f64, x.t.ccf().into_iter().zip(on).skip(1).filter(|c| c.1).map(|c| c.0).collect()));
            }
        }
        let s: f64 = o.iter().map(|x: &(f64, Vec<f64>)| x.0).sum();
        o.iter_mut().for_each(|x| x.0 /= s);
        o
    }
    /// 「有 ≥ `min` 個 SNV 的群有幾個」的後驗，和每個個數下最好的參數（最常見的樹形裡似然最高的，小群已拿掉）。
    pub fn seen(&self, d: &Data, min: usize, seed: u64) -> Vec<(usize, f64, Theta)> {
        let mut r = Rng::new(seed ^ 0x5EED);
        // 個數 -> 樹形 -> (機率, 最高似然, 參數)
        let mut m: BTreeMap<usize, BTreeMap<String, (f64, f64, Theta)>> = BTreeMap::new();
        for (p, q) in self.posterior().iter().zip(&self.particles) {
            if *p < 1e-6 {
                continue;
            }
            for x in q {
                let t = x.t.reduce(&visible(d, &x.t, min, &mut r));
                let e = m.entry(t.pi.len()).or_default().entry(t.shape()).or_insert((0.0, f64::NEG_INFINITY, t.clone()));
                e.0 += p / q.len() as f64;
                if x.l > e.1 {
                    (e.1, e.2) = (x.l, t);
                }
            }
        }
        m.into_iter().map(|(k, s)| (k, s.values().map(|x| x.0).sum(), s.into_values().max_by(|a, b| a.0.total_cmp(&b.0)).unwrap().2)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn posterior_rows_go_by_cluster_number() {
        // 從 3 群算起的檔案：第 3 格才是 3 群
        let v = read_post("k\tlnz\tspread\n3\t-10\t0\n4\t-8.5\t0\n# secs\t1\n");
        assert_eq!(v, vec![f64::NEG_INFINITY, f64::NEG_INFINITY, -10.0, -8.5]);
        assert_eq!(read_post("k\tlnz\n1\t-3\n2\t-2\n"), vec![-3.0, -2.0]);
    }

    #[test]
    fn trees_are_uniform() {
        let mut r = Rng::new(3);
        let mut n: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
        for _ in 0..16_000 {
            *n.entry(tree(4, &mut r)).or_default() += 1;
        }
        assert_eq!(n.len(), 16); // Cayley：4 個有標籤節點有 16 棵
        assert!(n.values().all(|&x| x > 850 && x < 1150));
    }

    /// purity 有誤差時：積分出來的似然要等於「對 purity 先驗再積一次」。
    #[test]
    fn purity_is_integrated() {
        let key: Vec<(usize, usize, usize)> = (0..6).map(|i| (9 + i % 3, 20, 20)).collect();
        let mut d = Data::new((0..6).map(|i| i.to_string()).collect(), 0.6, key, vec![(0, 0); 6], vec![], &(0..6).collect::<Vec<_>>(), 1e-6);
        d.purity_sd = 0.08;
        let one = |rho: f64| d.lnl(&Theta { pi: vec![1.0], w: vec![1.0], par: vec![ROOT], rho });
        let (mut v, mut s) = (vec![], vec![]);
        for i in 0..2000 {
            let x = 0.05 + 0.95 * (i as f64 + 0.5) / 2000.0;
            let p = -0.5 * ((x - 0.6) / 0.08f64).powi(2);
            v.push(p + one(x));
            s.push(p);
        }
        let want = logsum(&v) - logsum(&s);
        let f = fit(&d, &Opt { particles: 400, sweeps: 3, kmin: 1, kmax: 1, reps: 4, seed: 2, trunk: Trunk::Same, tail: false, alpha: 1.0 });
        assert!((f.z[0].1 - want).abs() < 0.1, "{} {want}", f.z[0].1);
    }

    /// 換先驗後的邊際似然，要等於格點上「似然 × 先驗密度」的平均（3 群，樹固定時對每棵樹平均）。
    #[test]
    fn trunk_and_alpha_priors_match_grid_integration() {
        let key: Vec<(usize, usize, usize)> = (0..10).map(|i| if i < 8 { (15, 15, 15) } else { (5 + i % 2, 15, 15) }).collect();
        let d = Data::new((0..10).map(|i| i.to_string()).collect(), 1.0, key, vec![(0, 0); 10], vec![], &(0..10).collect::<Vec<_>>(), 1e-6);
        let n = 24;
        let grid: Vec<[f64; 3]> = (0..n).flat_map(|a| (0..n).map(move |b| (a, b))).filter(|(a, b)| a + b < n).map(|(a, b)| { let (x, y) = ((a as f64 + 1.0 / 3.0) / n as f64, (b as f64 + 1.0 / 3.0) / n as f64); [1.0 - x - y, x, y] }).filter(|x| x[0] > 0.0).collect();
        for (trunk, alpha) in [(Trunk::Free, 1.0), (Trunk::Same, 0.5), (Trunk::Free, 0.5)] {
            let o = Opt { particles: 400, sweeps: 3, kmin: 3, kmax: 3, reps: 6, seed: 9, trunk, tail: false, alpha };
            let (mut num, mut den) = (vec![], vec![]);
            for par in [vec![ROOT, 0, 0], vec![ROOT, 0, 1], vec![ROOT, 2, 0]] {
                for pi in &grid {
                    for w in &grid {
                        let t = Theta { pi: pi.to_vec(), w: w.to_vec(), par: par.clone(), rho: 1.0 };
                        let p = lnp(&t, &o);
                        num.push(p + d.lnl(&t));
                        den.push(p);
                    }
                }
            }
            let want = logsum(&num) - logsum(&den);
            let f = fit(&d, &o);
            assert!((f.z[0].1 - want).abs() < 0.25, "{trunk:?} {alpha}: {} {want}", f.z[0].1);
        }
    }

    /// 分兩段加溫只是換路徑，邊際似然要和一段加溫相同。
    #[test]
    fn two_stages_give_the_same_marginal_likelihood() {
        // 8 個 SNV 兩兩相連，兩個兄弟群（10 與 01，沒有 11）
        let names: Vec<String> = (0..8).map(|i| i.to_string()).collect();
        let order: Vec<usize> = (0..8).collect();
        let groups = || (0..4).map(|i| Group { snv: vec![2 * i, 2 * i + 1], count: vec![(1, 4.0), (2, 3.0), (0, 5.0)] }).collect::<Vec<_>>();
        let key: Vec<(usize, usize, usize)> = (0..8).map(|i| (if i % 2 == 0 { 3 } else { 2 }, 8, 20)).collect();
        let all: Vec<(usize, usize, usize)> = (0..8).map(|i| (if i % 2 == 0 { 7 } else { 5 }, 20, 20)).collect();
        let mut d = Data::new(names.clone(), 1.0, key, vec![(0, 0); 8], groups(), &order, 1e-6);
        let o = Opt { particles: 400, sweeps: 3, kmin: 2, kmax: 4, reps: 6, seed: 5, trunk: Trunk::Same, tail: false, alpha: 1.0 };
        let one = fit(&d, &o);
        d.pre = Some(Box::new(Data::new(names, 1.0, all, vec![(0, 0); 8], vec![], &order, 1e-6)));
        let two = fit(&d, &o);
        for (x, y) in one.z.iter().zip(&two.z) {
            assert!((x.1 - y.1).abs() < 0.3, "{x:?} {y:?}");
        }
    }

    /// 2 群、只有單獨的 SNV：參數只有 CCF（均勻）與群大小（均勻），可以直接做格點積分。
    #[test]
    fn marginal_likelihood_matches_grid_integration() {
        let key: Vec<(usize, usize, usize)> = (0..12).map(|i| if i < 7 { (18, 18, 18) } else { (6 + i % 3, 16, 16) }).collect();
        let d = Data::new((0..12).map(|i| i.to_string()).collect(), 1.0, key, vec![(0, 0); 12], vec![], &(0..12).collect::<Vec<_>>(), 1e-6);
        let n = 400;
        let mut v = vec![];
        for a in 0..n {
            for b in 0..n {
                let (c, w) = ((a as f64 + 0.5) / n as f64, (b as f64 + 0.5) / n as f64);
                v.push(d.lnl(&Theta { pi: vec![1.0 - c, c], w: vec![1.0 - w, w], par: vec![ROOT, 0], rho: 1.0 }));
            }
        }
        let want = logsum(&v) - 2.0 * (n as f64).ln();
        let o = Opt { particles: 400, sweeps: 3, kmin: 1, kmax: 3, reps: 4, seed: 1, trunk: Trunk::Same, tail: false, alpha: 1.0 };
        let f = fit(&d, &o);
        assert!((f.z[1].1 - want).abs() < 0.15, "{} {want}", f.z[1].1);
        assert!(f.posterior()[1] > 0.5);
    }
}
