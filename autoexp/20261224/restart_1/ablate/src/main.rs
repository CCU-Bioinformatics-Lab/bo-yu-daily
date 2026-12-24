//! 從頭做的精確貝氏分群：每條 read 來自一個細胞（正常或某個 clone），沒有讀錯，所以 read 的樣式就是「那個細胞帶哪些 SNV」。
//! 用跨維度 MCMC（加平行溫度）同時走遍 1–6 個 clone 的所有樹形、clone 比例、SNV 比例與 purity；SNV 歸屬與 read 所屬細胞都精確加總掉。
//! 答案取「群數對」機率最高的群數，再取該群數下機率最高的樹形。
//! 用法：restart1 <set> <arm> <第幾棵起> <第幾棵止> <執行緒> <每溫度移動次數> <獨立次數> <gen|sim> [seed]
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::sync::Mutex;

/// 消融開關（R1_OFF 裡的字）：atom＝purity 剛好是 1 的那一半機率；alpha＝clone 比例 α 0.5 的那一半；hit＝答案同時押「≥ 5 個」與「≥ 1 個 SNV」兩種群數定義
fn off(x: &str) -> bool { std::env::var("R1_OFF").is_ok_and(|v| v.split(',').any(|y| y == x)) }

const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224";
const KMAX: usize = 6;
const M: usize = 8;
const SD: f64 = 0.04;
const FLOOR: f64 = 1e-290;

// ---------- 亂數 ----------
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn u(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn below(&mut self, n: usize) -> usize {
        ((self.u() * n as f64) as usize).min(n - 1)
    }
    fn normal(&mut self) -> f64 {
        (-2.0 * self.u().ln()).sqrt() * (2.0 * std::f64::consts::PI * self.u()).cos()
    }
    /// ln Gamma(a, 1) 的抽樣
    fn ln_gamma(&mut self, a: f64) -> f64 {
        if a < 1.0 {
            return self.ln_gamma(a + 1.0) + self.u().ln() / a;
        }
        let d = a - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let v = (1.0 + c * x).powi(3);
            if v > 0.0 && self.u().ln() < 0.5 * x * x + d - d * v + d * v.ln() {
                return (d * v).ln();
            }
        }
    }
}

fn phi(x: f64) -> f64 {
    // 常態累積機率（誤差 < 1e-7）
    let t = 1.0 / (1.0 + 0.2316419 * x.abs());
    let p = 0.3989422804014327 * (-0.5 * x * x).exp() * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    if x > 0.0 { 1.0 - p } else { p }
}

fn lse(v: &[f64]) -> f64 {
    let m = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if m == f64::NEG_INFINITY { return m; }
    m + v.iter().map(|x| (x - m).exp()).sum::<f64>().ln()
}

// ---------- 資料 ----------
struct Pair { s: usize, t: usize, c: [f64; 4] } // 11,10,01,00
struct Multi { snv: Vec<(usize, bool)>, c: f64 }
struct Comp { ids: Vec<usize>, a: Vec<usize>, r: Vec<usize>, n: Vec<usize>, pairs: Vec<Pair>, multi: Vec<Multi>, /** 樹狀相連時的消去順序：（葉, 接到誰, 第幾對, 葉是不是 s） */ elim: Vec<(usize, usize, usize, bool)> }
struct Data {
    ids: Vec<String>,
    /// 沒有和別的 SNV 共讀的 SNV：（alt, ref）相同的合在一起
    uniq: Vec<(usize, usize, f64)>,
    single: Vec<(usize, usize, usize)>, // snv, alt, ref
    comps: Vec<Comp>,
    amax: usize, rmax: usize,
    depth: f64,
    tc: f64,
}

fn rows(p: &str) -> (HashMap<String, usize>, Vec<Vec<String>>) {
    let t = fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let mut l = t.lines();
    let h = l.next().unwrap().split('\t').enumerate().map(|(i, c)| (c.to_string(), i)).collect();
    (h, l.map(|x| x.split('\t').map(String::from).collect()).collect())
}

fn load(d: &str) -> Data {
    let (h, v) = rows(&format!("{d}/in/data_hp.tsv"));
    let mut ids = vec![]; let (mut a, mut r) = (vec![], vec![]);
    let mut tc = 1.0;
    for x in &v {
        let hp = &x[h["snv_hp"]];
        if hp == "NA" { continue; }
        let i = if hp == "HP1" { "1" } else { "2" };
        ids.push(x[h["mutation_id"]].clone());
        a.push(x[h[&format!("alt_hp{i}")]].parse::<usize>().unwrap());
        r.push(x[h[&format!("ref_hp{i}")]].parse::<usize>().unwrap());
        tc = x[h["tumour_content"]].parse().unwrap();
    }
    let at: HashMap<&str, usize> = ids.iter().enumerate().map(|(i, m)| (m.as_str(), i)).collect();
    let n: Vec<usize> = a.iter().zip(&r).map(|(x, y)| x + y).collect();
    let depth = n.iter().sum::<usize>() as f64 / n.len() as f64;
    let (h, v) = rows(&format!("{d}/in/reads.tsv"));
    let mut pat: BTreeMap<Vec<(usize, bool)>, usize> = BTreeMap::new();
    for x in &v {
        let mut s: Vec<(usize, bool)> = x[h["snvs"]].split(',').map(|y| y.split_once(':').unwrap()).map(|(m, b)| (at[m], b == "1")).collect();
        s.sort();
        *pat.entry(s).or_default() += 1;
    }
    let mut up: Vec<usize> = (0..ids.len()).collect();
    fn find(u: &mut Vec<usize>, i: usize) -> usize { let mut i = i; while u[i] != i { u[i] = u[u[i]]; i = u[i]; } i }
    let mut linked = vec![false; ids.len()];
    let (mut ra, mut rr) = (a.clone(), r.clone());
    for (s, c) in &pat {
        for (i, b) in s {
            linked[*i] = true;
            if *b { ra[*i] -= c } else { rr[*i] -= c }
            let (p, q) = (find(&mut up, *i), find(&mut up, s[0].0));
            up[p] = q;
        }
    }
    let mut group: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut single = vec![];
    for i in 0..ids.len() {
        if linked[i] { let g = find(&mut up, i); group.entry(g).or_default().push(i) } else { single.push((i, a[i], r[i])) }
    }
    let mut comps = vec![];
    for g in group.values() {
        assert!(g.len() <= 9, "{d}: component of {}", g.len());
        let loc: HashMap<usize, usize> = g.iter().enumerate().map(|(j, i)| (*i, j)).collect();
        let mut pm: BTreeMap<(usize, usize), [f64; 4]> = BTreeMap::new();
        let mut multi = vec![];
        for (s, c) in &pat {
            if !loc.contains_key(&s[0].0) { continue; }
            if s.len() == 2 {
                let k = match (s[0].1, s[1].1) { (true, true) => 0, (true, false) => 1, (false, true) => 2, _ => 3 };
                pm.entry((loc[&s[0].0], loc[&s[1].0])).or_default()[k] += *c as f64;
            } else {
                multi.push(Multi { snv: s.iter().map(|(i, b)| (loc[i], *b)).collect(), c: *c as f64 });
            }
        }
        comps.push(Comp {
            ids: g.clone(), a: g.iter().map(|i| ra[*i]).collect(), r: g.iter().map(|i| rr[*i]).collect(), n: g.iter().map(|i| n[*i]).collect(),
            pairs: pm.into_iter().map(|((s, t), c)| Pair { s, t, c }).collect(), multi, elim: vec![],
        });
    }
    for c in comps.iter_mut().filter(|c: &&mut Comp| c.multi.is_empty() && c.pairs.len() + 1 == c.ids.len()) {
        let mut left: Vec<usize> = (0..c.pairs.len()).collect();
        while !left.is_empty() {
            let deg = |x: usize| left.iter().filter(|e| c.pairs[**e].s == x || c.pairs[**e].t == x).count();
            let at = (0..left.len()).find(|i| { let q = &c.pairs[left[*i]]; deg(q.s) == 1 || deg(q.t) == 1 }).unwrap();
            let q = &c.pairs[left[at]];
            let is_s = deg(q.s) == 1;
            let e = if is_s { (q.s, q.t, left[at], true) } else { (q.t, q.s, left[at], false) };
            c.elim.push(e);
            left.remove(at);
        }
    }
    let mut m: BTreeMap<(usize, usize), f64> = BTreeMap::new();
    single.iter().for_each(|x| *m.entry((x.1, x.2)).or_default() += 1.0);
    let top = *n.iter().max().unwrap() + 1;
    Data { ids, uniq: m.into_iter().map(|((a, r), w)| (a, r, w)).collect(), single, comps, amax: top, rmax: top, depth, tc }
}

// ---------- 樹形 ----------
/// 第 0 個 clone 是主幹；par[0] 沒用到。
fn canon(par: &[Option<usize>]) -> String {
    fn f(i: Option<usize>, p: &[Option<usize>]) -> String {
        let mut c: Vec<String> = (0..p.len()).filter(|j| p[*j] == i).map(|j| f(Some(j), p)).collect();
        c.sort();
        format!("({})", c.concat())
    }
    f(None, par)
}

/// 模擬器的樹形分布（隨機二元樹再剪葉），只給上限估計用。
fn sim_shape(k: usize, r: &mut Rng) -> String {
    let mut par: Vec<Option<usize>> = vec![];
    fn grow(n: usize, up: Option<usize>, par: &mut Vec<Option<usize>>, r: &mut Rng) {
        par.push(up);
        let me = par.len() - 1;
        if n > 1 { let l = 1 + r.below(n - 1); grow(l, Some(me), par, r); grow(n - l, Some(me), par, r); }
    }
    grow(k, None, &mut par, r);
    while par.len() > k {
        let leaf: Vec<usize> = (0..par.len()).filter(|i| !par.contains(&Some(*i))).collect();
        let x = leaf[r.below(leaf.len())];
        par.remove(x);
        for p in par.iter_mut().flatten() { if *p > x { *p -= 1; } }
    }
    canon(&par)
}

fn code(s: &St) -> usize { (1..s.k).fold(0, |c, i| c * KMAX + s.par[i]) }

// ---------- 模型 ----------
#[derive(Clone, Copy)]
struct St { k: usize, par: [usize; M], u: [f64; M], p: [f64; M], t: f64, a1: bool }

struct Prior { sim: bool, m1: f64, cont: f64, clamp: bool, tc: f64, tree: Vec<Vec<f64>>, lg: [[f64; M]; 2], one: bool }

fn ln_gamma_fn(x: f64) -> f64 {
    let (mut x, mut c) = (x, 0.0);
    while x < 10.0 { c -= x.ln(); x += 1.0; }
    c + (x - 0.5) * x.ln() - x + 0.9189385332046727 + 1.0 / (12.0 * x) - 1.0 / (360.0 * x.powi(3))
}

/// 每個有標籤的樹的先驗：群數均勻、同群數內各樹形均勻（sim：模擬器的樹形分布、群數只有 3–5）。
fn tree_prior(sim: bool) -> Vec<Vec<f64>> {
    let mut r = Rng(99);
    let mut out = vec![vec![]; KMAX + 1];
    for k in 1..=KMAX {
        out[k] = vec![f64::NEG_INFINITY; KMAX.pow(k as u32 - 1)];
        if sim && !(3..=5).contains(&k) { continue; }
        let mut names: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for c in 0..out[k].len() {
            let mut par = vec![None; k];
            let mut x = c;
            for i in (1..k).rev() { par[i] = Some(x % KMAX); x /= KMAX; }
            if (1..k).any(|i| { let (mut j, mut n) = (i, 0); while j != 0 && n <= k { j = par[j].unwrap(); if j >= k { return true; } n += 1; } n > k }) { continue; }
            names.entry(canon(&par)).or_default().push(c);
        }
        let mut w: HashMap<String, f64> = HashMap::new();
        if sim { for _ in 0..50000 { *w.entry(sim_shape(k, &mut r)).or_default() += 1.0 / 50000.0; } }
        let ns = names.len() as f64;
        for (n, v) in &names {
            let p = if sim { w.get(n).copied().unwrap_or(0.0) } else { 1.0 / ns };
            for c in v { out[k][*c] = (p / v.len() as f64).ln(); }
        }
    }
    out
}

impl Prior {
    fn new(tc: f64, sim: bool) -> Self {
        let clamp = tc >= 0.99995;
        let (d, c) = if clamp { (0.25, 0.5 * SD * 0.39894) } else {
            let z = (1.0 - tc) / SD;
            (0.5 * 0.39894 / SD * (-0.5 * z * z).exp(), 0.5 * (phi(z) - phi(-tc / SD)))
        };
        let mut lg = [[0.0; M]; 2];
        for k in 1..=KMAX { for (i, a) in [1.0, 0.5].iter().enumerate() { lg[i][k] = ln_gamma_fn(k as f64 * a) - k as f64 * ln_gamma_fn(*a); } }
        let d = if off("atom") { 0.0 } else { d };
        Prior { sim, m1: d / (d + c), cont: c / (d + c), clamp, tc, tree: tree_prior(sim), lg, one: off("alpha") }
    }
    /// purity 的潛在值 t；t ≥ 1 代表 purity 恰為 1
    fn ln_t(&self, t: f64) -> f64 {
        if t <= 0.01 || t >= 1.0 + SD { return f64::NEG_INFINITY; }
        if t >= 1.0 { return (self.m1 / SD).ln(); }
        if self.clamp { (self.cont * phi((t - 1.0) / SD) / (SD * 0.39894)).max(1e-300).ln() } else {
            let z = (t - self.tc) / SD;
            (self.cont / phi((1.0 - self.tc) / SD) * 0.39894 / SD).ln() - 0.5 * z * z
        }
    }
    fn draw(&self, r: &mut Rng) -> St {
        let mut s = St { k: 3, par: [0; M], u: [0.0; M], p: [0.0; M], t: self.tc.min(0.9999), a1: true };
        for i in 1..3 { s.par[i] = r.below(i); }
        for i in 0..3 { s.u[i] = r.ln_gamma(1.0).exp(); s.p[i] = r.ln_gamma(1.0).exp(); }
        let (a, b): (f64, f64) = (s.u.iter().sum(), if self.sim { s.p[1] + s.p[2] } else { s.p.iter().sum() });
        for i in 0..3 { s.u[i] /= a; s.p[i] /= b; }
        s
    }
    fn alpha(&self, s: &St, a1: bool) -> f64 {
        if self.one && !a1 { return f64::NEG_INFINITY; }
        let w: f64 = if self.one { 1.0 } else if self.sim { 0.6 } else { 0.5 };
        if a1 { w.ln() + self.lg[0][s.k] } else { (1.0 - w).ln() + self.lg[1][s.k] - 0.5 * s.u[..s.k].iter().map(|x| x.ln()).sum::<f64>() }
    }
    fn ln(&self, s: &St) -> f64 {
        if s.k < 1 || s.k > KMAX { return f64::NEG_INFINITY; }
        let from = usize::from(self.sim);
        if s.u[..s.k].iter().chain(&s.p[from..s.k]).any(|x| !(*x > 0.0)) { return f64::NEG_INFINITY; }
        let n = if self.sim { s.k - 1 } else { s.k };
        self.ln_t(s.t) + self.tree[s.k][code(s)] + self.alpha(s, s.a1) + (1..n).map(|x| (x as f64).ln()).sum::<f64>()
    }
}

/// 一組參數攤開後的量
struct Par { k: usize, anc: [u32; M], f: [f64; M], lf: [f64; M], lq: [f64; M], lp: [f64; M], p: [f64; M], w: [f64; M], w0: f64 }

fn anc(s: &St) -> [u32; M] {
    let mut a = [0; M];
    for i in 0..s.k { let mut j = i; a[i] = 1; while j != 0 { a[i] |= 1 << j; j = s.par[j]; } }
    a
}

/// 每個 clone 的 CCF
fn ccf(s: &St) -> [f64; M] {
    let a = anc(s);
    let mut f = [0.0; M];
    for c in 0..s.k { for i in 0..s.k { if a[c] >> i & 1 == 1 { f[i] += s.u[c]; } } }
    f
}

fn unpack(s: &St, sim: bool, depth: f64) -> Par {
    let k = s.k;
    let rho = s.t.min(1.0);
    let mut o = Par { k, anc: anc(s), f: [0.0; M], lf: [0.0; M], lq: [0.0; M], lp: [0.0; M], p: [0.0; M], w: [0.0; M], w0: 1.0 - rho };
    for i in 0..k { o.w[i] = s.u[i] * rho; }
    for c in 0..k { for i in 0..k { if o.anc[c] >> i & 1 == 1 { o.f[i] += o.w[c]; } } }
    o.f[0] = rho; // 避免 purity 1 時的捨入
    for i in 0..k { o.p[i] = s.p[i]; }
    if sim { for i in 1..k { o.p[i] *= 0.5; } o.p[0] = 0.5; }
    let mut sd = 0.0;
    // 看不到 alt 的 SNV 不在表裡，所以 SNV 比例要乘上看得到的機率
    for i in 0..k { o.p[i] *= 1.0 - (-depth * o.f[i]).exp(); sd += o.p[i]; }
    for i in 0..k {
        o.p[i] = (o.p[i] / sd).max(1e-300);
        o.lp[i] = o.p[i].ln();
        o.f[i] = o.f[i].max(1e-12);
        o.lf[i] = o.f[i].ln();
        o.lq[i] = if o.f[i] >= 1.0 { -1e4 } else { (-o.f[i]).ln_1p() };
    }
    o
}

struct Work { fp: Vec<[f64; M]>, qp: Vec<[f64; M]>, t: Vec<[f64; 4]> }

fn tables(p: &Par, d: &Data, w: &mut Work) {
    let k = p.k;
    w.fp.resize(d.amax + 1, [0.0; M]); w.qp.resize(d.rmax + 1, [0.0; M]);
    w.fp[0] = [1.0; M]; w.qp[0] = [1.0; M];
    for a in 1..=d.amax { for i in 0..M { w.fp[a][i] = w.fp[a - 1][i] * p.f[i]; } }
    let mut q = [0.0; M];
    for i in 0..k { q[i] = if p.f[i] >= 1.0 { 0.0 } else { 1.0 - p.f[i] }; }
    for a in 1..=d.rmax { for i in 0..M { w.qp[a][i] = w.qp[a - 1][i] * q[i]; } }
    w.t.resize(M * M, [0.0; 4]);
    for i in 0..k { for j in 0..k {
        let mut c = [0.0, 0.0, 0.0, p.w0];
        for x in 0..k {
            let (a, b) = (p.anc[x] >> i & 1, p.anc[x] >> j & 1);
            c[(3 - 2 * a - b) as usize] += p.w[x];
        }
        w.t[i * M + j] = c.map(|v| if v > 1e-300 { v.ln() } else { -1e4 });
    } }
}

fn site(c: &Comp, s: usize, p: &Par, w: &Work) -> [f64; M] {
    let mut g = [-1e9; M];
    for i in 0..p.k { g[i] = p.lp[i] + c.a[s] as f64 * p.lf[i] + c.r[s] as f64 * p.lq[i] - (1.0 - w.qp[c.n[s]][i]).max(1e-300).ln(); }
    g
}

fn joint(c: &Comp, z: &[usize], g: &[[f64; M]], p: &Par, w: &Work) -> f64 {
    let mut l = 0.0;
    for (s, x) in z.iter().enumerate() { l += g[s][*x]; }
    for q in &c.pairs { let t = &w.t[z[q.s] * M + z[q.t]]; for i in 0..4 { l += q.c[i] * t[i]; } }
    if l < -3000.0 { return l; }
    for m in &c.multi {
        let mut v = if m.snv.iter().all(|x| !x.1) { p.w0 } else { 0.0 };
        for x in 0..p.k { if m.snv.iter().all(|(s, b)| (p.anc[x] >> z[*s] & 1 == 1) == *b) { v += p.w[x]; } }
        l += m.c * if v > 1e-300 { v.ln() } else { -1e4 };
    }
    l
}

fn each(q: usize, k: usize, mut f: impl FnMut(&[usize])) {
    let mut z = vec![0usize; q];
    loop {
        f(&z);
        let mut i = 0;
        while i < q { z[i] += 1; if z[i] < k { break; } z[i] = 0; i += 1; }
        if i == q { return; }
    }
}

/// 逐一給 SNV 指定 clone 並累加；部分和已經小到沒有貢獻就不往下走（等同全部列舉）。
fn dfs(c: &Comp, i: usize, l: f64, z: &mut [usize; 9], g: &[[f64; M]; 9], p: &Par, w: &Work, v: &mut f64) {
    let q = c.ids.len();
    if i == q {
        let mut l = l;
        for m in &c.multi {
            let mut v = if m.snv.iter().all(|x| !x.1) { p.w0 } else { 0.0 };
            for x in 0..p.k { if m.snv.iter().all(|(s, b)| (p.anc[x] >> z[*s] & 1 == 1) == *b) { v += p.w[x]; } }
            l += m.c * if v > 1e-300 { v.ln() } else { -1e4 };
        }
        if l > -660.0 { *v += l.exp(); }
        return;
    }
    for x in 0..p.k {
        z[i] = x;
        let mut e = l + g[i][x];
        for a in c.pairs.iter().filter(|a| a.s.max(a.t) == i) { let t = &w.t[z[a.s] * M + z[a.t]]; for j in 0..4 { e += a.c[j] * t[j]; } }
        if e > -800.0 { dfs(c, i + 1, e, z, g, p, w, v); }
    }
}

/// 相連成樹狀的一組 SNV：從葉子往內消去，等同全部列舉。回傳 ln 概似。
fn chain(c: &Comp, g: &[[f64; M]; 9], p: &Par, w: &Work) -> f64 {
    let (k, mut h, mut scale) = (p.k, [[0.0; M]; 9], 0.0);
    let put = |l: &[f64; M], scale: &mut f64| { let m = l[..k].iter().cloned().fold(f64::NEG_INFINITY, f64::max); *scale += m; let mut o = [0.0; M]; for i in 0..k { o[i] = (l[i] - m).exp(); } o };
    for i in 0..c.ids.len() { h[i] = put(&g[i], &mut scale); }
    let mut last = 0;
    for &(a, b, e, is_s) in &c.elim {
        let q = &c.pairs[e].c;
        let mut m = [0.0; M];
        for j in 0..k {
            for i in 0..k {
                let t = if is_s { &w.t[i * M + j] } else { &w.t[j * M + i] };
                m[j] += h[a][i] * (q[0] * t[0] + q[1] * t[1] + q[2] * t[2] + q[3] * t[3]).exp();
            }
        }
        for j in 0..k { m[j] = (h[b][j] * m[j]).max(1e-300).ln(); }
        h[b] = put(&m, &mut scale);
        last = b;
    }
    scale + h[last][..k].iter().sum::<f64>().ln()
}

fn loglik(s: &St, d: &Data, sim: bool, w: &mut Work) -> f64 {
    let k = s.k;
    let p = unpack(s, sim, d.depth);
    tables(&p, d, w);
    let mut l = 0.0;
    for &(a, r, c) in &d.uniq {
        let (x, y, z) = (&w.fp[a], &w.qp[r], &w.qp[a + r]);
        let mut v = 0.0;
        for i in 0..k { v += p.p[i] * x[i] * y[i] / (1.0 - z[i]).max(1e-300); }
        l += c * v.max(FLOOR).ln();
    }
    let mut g = [[0.0; M]; 9];
    for c in &d.comps {
        for i in 0..c.ids.len() { g[i] = site(c, i, &p, w); }
        if c.ids.len() > 2 && !c.elim.is_empty() { l += chain(c, &g, &p, w).max(FLOOR.ln()); continue; }
        let mut v = 0.0;
        if c.ids.len() == 2 && c.multi.is_empty() && c.pairs.len() == 1 {
            let q = &c.pairs[0];
            for i in 0..k { for j in 0..k {
                let t = &w.t[i * M + j];
                let e = g[q.s][i] + g[q.t][j] + q.c[0] * t[0] + q.c[1] * t[1] + q.c[2] * t[2] + q.c[3] * t[3];
                if e > -660.0 { v += e.exp(); }
            } }
        } else {
            dfs(c, 0, 0.0, &mut [0; 9], &g, &p, w, &mut v);
        }
        l += v.max(FLOOR).ln();
    }
    l
}

// ---------- 移動 ----------
fn split_density(s: f64) -> f64 { 0.6 + 0.08 * s.powf(-0.6) + 0.08 * (1.0 - s).powf(-0.6) }
fn split_draw(r: &mut Rng) -> f64 {
    let (k, u) = (r.u(), r.u());
    if k < 0.6 { u } else if k < 0.8 { u.powf(2.5) } else { 1.0 - u.powf(2.5) }
}
fn share_density(x: f64) -> f64 { 0.6 + 0.2 / x.sqrt() }
fn share_draw(r: &mut Rng) -> f64 { let u = r.u(); if r.u() < 0.6 { u } else { u * u } }

/// 提出一步。回傳（新狀態, ln 提案與 Jacobian 修正）；None 代表這步不成立。
fn step(s: &St, r: &mut Rng, sim: bool) -> Option<(St, f64)> {
    let (k, mut n, m) = (s.k, *s, r.u());
    let from = usize::from(sim);
    if m < 0.34 {
        if k == 1 { return None; }
        // 兩個 clone 之間移動細胞比例；一半的時候挑親子（只改子代的 CCF）
        let i = r.below(k);
        let j = if i != 0 && r.u() < 0.6 { s.par[i] } else { r.below(k) };
        if i == j { return None; }
        return shift(&mut n.u, i, j, r).map(|a| (n, a)).map(|(_, a)| { let mut o = *s; o.u = n.u; (o, a) });
    }
    if m < 0.45 {
        if k <= from + 1 { return None; }
        let (i, j) = (from + r.below(k - from), from + r.below(k - from));
        if i == j { return None; }
        let a = shift(&mut n.p, i, j, r)?;
        return Some((n, a));
    }
    if m < 0.50 {
        n.t += r.normal() * [0.0005, 0.003, 0.01, 0.05][r.below(4)];
        if n.t <= 0.0 { return None; }
        if r.u() < 0.4 && k > 1 {
            // 其他 clone 的 read 比例不變，只動主幹
            let c = s.t.min(1.0) / n.t.min(1.0);
            let rest: f64 = s.u[1..k].iter().sum::<f64>() * c;
            if rest >= 1.0 { return None; }
            for i in 1..k { n.u[i] *= c; }
            n.u[0] = 1.0 - rest;
            return Some((n, (k - 1) as f64 * c.ln()));
        }
        return Some((n, 0.0));
    }
    if m < 0.63 {
        // 整支換親代；七成的時候保持每個 clone 的 CCF 不變
        if k < 3 { return None; }
        let v = 1 + r.below(k - 1);
        let a = anc(s);
        let to: Vec<usize> = (0..k).filter(|x| a[*x] >> v & 1 == 0 && *x != s.par[v]).collect();
        if to.is_empty() { return None; }
        let q = to[r.below(to.len())];
        n.par[v] = q;
        if r.u() < 0.7 {
            let f = ccf(s)[v];
            n.u[s.par[v]] += f;
            n.u[q] -= f;
            if n.u[q] <= 0.0 { return None; }
        }
        return Some((n, 0.0));
    }
    if m < 0.70 {
        if k < 2 { return None; }
        let (i, j) = (r.below(k), r.below(k));
        if i == j { return None; }
        let z = r.below(3);
        if z != 1 && i >= from && j >= from { n.p.swap(i, j); }
        if z != 0 { n.u.swap(i, j); }
        return Some((n, 0.0));
    }
    let near = |f: &[f64; M], x: f64, k: usize, r: &mut Rng, skip: usize| -> usize {
        // 依 CCF 接近的程度挑一個 clone（出生與死亡用同一個機率，互相抵消）
        let w: Vec<f64> = (0..k).map(|i| if i < from || i == skip { 0.0 } else { (-(f[i] - x).abs() / 0.07).exp() + 0.05 }).collect();
        let mut c = r.u() * w.iter().sum::<f64>();
        for (i, y) in w.iter().enumerate() { c -= y; if c < 0.0 && *y > 0.0 { return i; } }
        (0..k).rev().find(|i| w[*i] > 0.0).unwrap()
    };
    if m < 0.85 {
        if k == KMAX { return None; }
        let q = r.below(k);
        let mut c = 0;
        for i in 1..k { if s.par[i] == q { c += 1; if r.u() < 0.5 { n.par[i] = k; } } }
        let (x, y) = (split_draw(r), share_draw(r));
        n.k = k + 1;
        n.par[k] = q;
        n.u[k] = s.u[q] * x;
        n.u[q] = s.u[q] * (1.0 - x);
        let f = ccf(&n);
        let j = near(&f, f[k], k, r, usize::MAX);
        n.p[k] = s.p[j] * y;
        n.p[j] = s.p[j] * (1.0 - y);
        let a = s.u[q].ln() - split_density(x).ln() + s.p[j].ln() - share_density(y).ln() + (k as f64).ln() + c as f64 * std::f64::consts::LN_2;
        return Some((n, a));
    }
    // 死亡：拿掉一個 clone，子代接給親代，細胞併進親代，SNV 併進 CCF 接近的 clone
    if k == from + 1 { return None; }
    let v = 1 + r.below(k - 1);
    let q = s.par[v];
    let f = ccf(s);
    let j = near(&f, f[v], k, r, v);
    let (uu, pp) = (s.u[q] + s.u[v], s.p[j] + s.p[v]);
    let (x, y) = (s.u[v] / uu, s.p[v] / pp);
    n.u[q] = uu;
    n.p[j] = pp;
    for i in 1..k { if s.par[i] == v { n.par[i] = q; } }
    let c = (1..k).filter(|i| *i != v && n.par[*i] == q).count();
    // 用最後一個補上空位
    let l = k - 1;
    n.u[v] = n.u[l]; n.p[v] = n.p[l]; n.par[v] = n.par[l];
    for i in 1..l { if n.par[i] == l { n.par[i] = v; } }
    n.u[l] = 0.0; n.p[l] = 0.0; n.par[l] = 0;
    n.k = l;
    let a = -(uu.ln() - split_density(x).ln() + pp.ln() - share_density(y).ln() + (l as f64).ln() + c as f64 * std::f64::consts::LN_2);
    Some((n, a))
}

/// 在兩個分量之間移動，總和不變。
fn shift(u: &mut [f64; M], i: usize, j: usize, r: &mut Rng) -> Option<f64> {
    let sum = u[i] + u[j];
    if r.u() < 0.7 {
        let e = r.normal() * [0.002, 0.007, 0.02, 0.08][r.below(4)];
        u[i] += e; u[j] = sum - u[i];
        return if u[i] > 0.0 && u[j] > 0.0 { Some(0.0) } else { None };
    }
    let v0 = u[i] / sum;
    let v1 = 1.0 / (1.0 + (-((v0 / (1.0 - v0)).ln() + r.normal() * [0.3, 1.0, 2.5][r.below(3)])).exp());
    if !(v0 > 0.0 && v0 < 1.0 && v1 > 0.0 && v1 < 1.0) { return None; }
    u[i] = sum * v1; u[j] = sum * (1.0 - v1);
    Some((v1 * (1.0 - v1)).ln() - (v0 * (1.0 - v0)).ln())
}

/// 給定參數，抽一次（或取最大）SNV 歸屬。
fn assign(s: &St, d: &Data, sim: bool, w: &mut Work, mut r: Option<&mut Rng>) -> Vec<usize> {
    let k = s.k;
    let p = unpack(s, sim, d.depth);
    tables(&p, d, w);
    let mut z = vec![0; d.ids.len()];
    let mut pick = |l: &[f64]| -> usize {
        let top = (0..l.len()).max_by(|a, b| l[*a].total_cmp(&l[*b])).unwrap();
        if let Some(r) = r.as_deref_mut() { let t = lse(l); let mut u = r.u(); for (i, x) in l.iter().enumerate() { u -= (x - t).exp(); if u < 0.0 { return i; } } }
        top
    };
    let ld: Vec<[f64; M]> = w.qp.iter().map(|q| q.map(|x| (1.0 - x).max(1e-300).ln())).collect();
    for &(i, a, r) in &d.single {
        let mut l = [0.0; M];
        for c in 0..k { l[c] = p.lp[c] + a as f64 * p.lf[c] + r as f64 * p.lq[c] - ld[a + r][c]; }
        z[i] = pick(&l[..k]);
    }
    for c in &d.comps {
        let g: Vec<[f64; M]> = (0..c.ids.len()).map(|i| site(c, i, &p, w)).collect();
        let (mut l, mut all) = (vec![], vec![]);
        each(c.ids.len(), k, |x| { l.push(joint(c, x, &g, &p, w)); all.push(x.to_vec()); });
        let b = pick(&l);
        for (i, x) in c.ids.iter().zip(&all[b]) { z[*i] = *x; }
    }
    z
}

/// 拿掉 SNV 少於 m 個的 clone；回傳留下的 clone 與它們的親代。
fn cut(s: &St, n: &[usize], m: usize) -> (Vec<usize>, Vec<Option<usize>>) {
    let keep: Vec<usize> = (0..s.k).filter(|i| n[*i] >= m).collect();
    let par = keep.iter().map(|i| {
        let mut i = *i;
        while i > 0 { i = s.par[i]; if let Some(p) = keep.iter().position(|x| *x == i) { return Some(p); } }
        None
    }).collect();
    (keep, par)
}

const TEMP: [f64; 9] = [1.0, 0.68, 0.46, 0.3, 0.19, 0.11, 0.06, 0.03, 0.012];
const THIN: usize = 25;

#[derive(Default)]
struct Tally {
    n: f64,
    /// 狀態本身的 clone 數
    raw: BTreeMap<usize, f64>,
    /// （≥5 個 SNV 的群數, ≥1 個的群數）
    kk: BTreeMap<(usize, usize), f64>,
    /// （群數, 門檻, 樹形）-> 次數、最好的狀態與歸屬
    best: BTreeMap<(usize, usize, String), (f64, f64, Option<St>, Vec<usize>)>,
}

fn run(d: &Data, pr: &Prior, iters: usize, r: &mut Rng, w: &mut Work, out: &mut Tally) {
    let nt = TEMP.len();
    let mut s: Vec<St> = (0..nt).map(|_| pr.draw(r)).collect();
    let mut ll: Vec<f64> = s.iter().map(|x| loglik(x, d, pr.sim, w)).collect();
    let mut lp: Vec<f64> = s.iter().map(|x| pr.ln(x)).collect();
    let burn = iters / 4;
    for it in 0..iters {
        for c in 0..nt {
            if it % 16 == 0 {
                // 比例的集中度：直接抽
                let (a, b) = (pr.alpha(&s[c], true), pr.alpha(&s[c], false));
                s[c].a1 = r.u() < 1.0 / (1.0 + (b - a).exp());
                lp[c] = pr.ln(&s[c]);
            }
            let Some((n, adj)) = step(&s[c], r, pr.sim) else { continue };
            let np = pr.ln(&n);
            if !np.is_finite() { continue; }
            let nl = loglik(&n, d, pr.sim, w);
            if r.u().ln() < TEMP[c] * (nl - ll[c]) + np - lp[c] + adj { s[c] = n; ll[c] = nl; lp[c] = np; }
        }
        for _ in 0..3 {
            let c = r.below(nt - 1);
            if r.u().ln() < (TEMP[c] - TEMP[c + 1]) * (ll[c + 1] - ll[c]) { s.swap(c, c + 1); ll.swap(c, c + 1); lp.swap(c, c + 1); }
        }
        if it >= burn && it % THIN == 0 {
            let x = &s[0];
            let z = assign(x, d, pr.sim, w, Some(r));
            let mut c = vec![0; x.k];
            z.iter().for_each(|y| c[*y] += 1);
            let (a, b) = (cut(x, &c, 5), cut(x, &c, 1));
            out.n += 1.0;
            *out.raw.entry(x.k).or_default() += 1.0;
            *out.kk.entry((a.0.len(), b.0.len())).or_default() += 1.0;
            for (m, y) in [(5, &a), (1, &b)] {
                if m == 1 && a.0.len() == b.0.len() { continue; }
                let e = out.best.entry((y.0.len(), m, canon(&y.1))).or_insert((0.0, f64::NEG_INFINITY, None, vec![]));
                e.0 += 1.0;
                if ll[0] + lp[0] > e.1 { e.1 = ll[0] + lp[0]; e.2 = Some(*x); e.3 = z.clone(); }
            }
        }
    }
}

fn solve(set: &str, seed: u64, arm: &str, iters: usize, reps: usize, sim: bool, extra: u64) -> String {
    let t0 = std::time::Instant::now();
    let dir = format!("{DATA}/{set}/s{seed}");
    let d = load(&dir);
    let pr = Prior::new(d.tc, sim);
    let mut r = Rng(seed.wrapping_mul(7919).wrapping_add(extra * 104729 + 13));
    let mut w = Work { fp: vec![], qp: vec![], t: vec![] };
    let mut t = Tally::default();
    let mut part = vec![];
    for _ in 0..reps {
        let before = (t.n, t.raw.clone());
        run(&d, &pr, iters, &mut r, &mut w, &mut t);
        part.push((1..=KMAX).map(|k| (t.raw.get(&k).unwrap_or(&0.0) - before.1.get(&k).unwrap_or(&0.0)) / (t.n - before.0)).collect::<Vec<f64>>());
    }
    let strict = off("hit");
    let hit = |k: usize| t.kk.iter().filter(|x| x.0 .0 == k || (!strict && x.0 .1 == k)).map(|x| x.1).sum::<f64>() / t.n;
    let near = |k: usize| t.kk.iter().filter(|x| x.0 .0.abs_diff(k) <= 1 || x.0 .1.abs_diff(k) <= 1).map(|x| x.1).sum::<f64>() / t.n;
    let k = (1..=KMAX).max_by(|a, b| (hit(*a) + 0.3 * near(*a)).total_cmp(&(hit(*b) + 0.3 * near(*b)))).unwrap();
    let (key, e) = t.best.iter().filter(|x| x.0 .0 == k).max_by(|a, b| a.1 .0.total_cmp(&b.1 .0)).unwrap();
    let sh = e.2.as_ref().unwrap();
    let finish = |z: &[usize]| { let mut c = vec![0; sh.k]; z.iter().for_each(|x| c[*x] += 1); cut(sh, &c, key.1) };
    let mut z = assign(sh, &d, sim, &mut w, None);
    let mut kp = finish(&z);
    if kp.0.len() != k || canon(&kp.1) != key.2 { z = e.3.clone(); kp = finish(&z); }
    let place = |mut x: usize| loop {
        if let Some(i) = kp.0.iter().position(|y| *y == x) { return i; }
        if x == 0 { return 0; }
        x = sh.par[x];
    };
    let o = std::env::var("R1_OUT").map_or(format!("{dir}/{arm}"), |x| format!("{x}/{set}/s{seed}"));
    fs::create_dir_all(&o).unwrap();
    let rowsv: String = d.ids.iter().zip(&z).map(|(m, x)| format!("{m}\t{}\n", place(*x))).collect();
    fs::write(format!("{o}/clusters.tsv"), format!("mutation_id\tcluster_id\n{rowsv}")).unwrap();
    let tree: String = kp.1.iter().enumerate().map(|(i, p)| format!("{i}\t{}\n", p.map_or("root".to_string(), |p| p.to_string()))).collect();
    fs::write(format!("{o}/tree.tsv"), format!("clone\tparent\n{tree}")).unwrap();
    let mut post = String::from("what\tvalue\n");
    for (k, p) in &t.raw { post += &format!("raw_k{k}\t{:.4}\n", p / t.n); }
    for ((a, b), p) in &t.kk { post += &format!("k5_{a}_k1_{b}\t{:.4}\n", p / t.n); }
    for ((k, m, s), v) in &t.best { post += &format!("tree_{k}_min{m}_{s}\t{:.4}\n", v.0 / t.n); }
    // 獨立幾次之間的差（總變異距離的最大值）
    let gap = part.iter().flat_map(|a| part.iter().map(move |b| 0.5 * a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>())).fold(0.0, f64::max);
    post += &format!("p_k\t{:.4}\np_near\t{:.4}\np_tree\t{:.4}\ngap\t{gap:.4}\n", hit(k), near(k), e.0 / t.n);
    let f = ccf(sh);
    for i in 0..sh.k { post += &format!("clone{i}\t{:.4}\n", f[i]); }
    fs::write(format!("{o}/post.tsv"), post).unwrap();
    format!("{seed}\t{k}\t{:.4}\t{:.4}\t{:.4}\t{gap:.4}\t{:.1}", hit(k), near(k), e.0 / t.n, t0.elapsed().as_secs_f64())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let g = |i: usize| a[i].parse::<usize>().unwrap();
    let (h, v) = rows(&format!("{DATA}/{}/list.tsv", a[0]));
    // 只讀 seed 欄；參數欄是真值，不能用
    let seeds: Vec<u64> = v.iter().map(|x| x[h["seed"]].parse().unwrap()).skip(g(2)).take(g(3) - g(2)).collect();
    let extra: u64 = a.get(8).map_or(0, |x| x.parse().unwrap());
    let next = Mutex::new(0usize);
    let out = Mutex::new(vec![]);
    std::thread::scope(|s| {
        for _ in 0..g(4) {
            s.spawn(|| loop {
                let i = { let mut n = next.lock().unwrap(); let i = *n; *n += 1; i };
                if i >= seeds.len() { break; }
                let l = solve(&a[0], seeds[i], &a[1], g(5), g(6), a[7] == "sim", extra);
                out.lock().unwrap().push(l);
            });
        }
    });
    let mut o = out.into_inner().unwrap();
    o.sort();
    println!("seed\tk\tp_k\tp_near\tp_tree\tgap\tsec\n{}", o.join("\n"));
    let m = |c: usize| o.iter().map(|x| x.split('\t').nth(c).unwrap().parse::<f64>().unwrap()).sum::<f64>() / o.len() as f64;
    println!("mean p_k {:.4}\tmean p_near {:.4}\tmean p_tree {:.4}\tgap {:.4}\tsec {:.1}", m(2), m(3), m(4), m(5), m(6));
}

#[cfg(test)]
mod tests {
    use super::*;
    /// 三種加總（兩兩、消去、剪枝）都要等於全部列舉。
    #[test]
    fn sums_equal_enumeration() {
        let mut r = Rng(3);
        let mut w = Work { fp: vec![], qp: vec![], t: vec![] };
        let (mut n, mut worst, mut kinds) = (0, 0.0f64, [0; 3]);
        for seed in [51041, 51002, 51008, 51029] {
            let mut d = load(&format!("{DATA}/dev.pe4/s{seed}"));
            let pr = Prior::new(d.tc, false);
            let comps = std::mem::take(&mut d.comps);
            d.uniq.clear();
            let mut s = pr.draw(&mut r);
            for _ in 0..60 {
                for _ in 0..200 { if let Some((x, _)) = step(&s, &mut r, false) { if pr.ln(&x).is_finite() { s = x; } } }
                let p = unpack(&s, false, d.depth);
                for c in &comps {
                    if c.ids.len() > 5 { continue; }
                    tables(&p, &d, &mut w);
                    let g: Vec<[f64; M]> = (0..c.ids.len()).map(|i| site(c, i, &p, &w)).collect();
                    let mut v = vec![];
                    each(c.ids.len(), s.k, |z| v.push(joint(c, z, &g, &p, &w)));
                    let mut one = Data { ids: vec![], uniq: vec![], single: vec![], comps: vec![], ..Data { ids: vec![], uniq: vec![], single: vec![], comps: vec![], amax: d.amax, rmax: d.rmax, depth: d.depth, tc: d.tc } };
                    one.comps.push(Comp { ids: c.ids.clone(), a: c.a.clone(), r: c.r.clone(), n: c.n.clone(), pairs: c.pairs.iter().map(|q| Pair { s: q.s, t: q.t, c: q.c }).collect(), multi: c.multi.iter().map(|m| Multi { snv: m.snv.clone(), c: m.c }).collect(), elim: c.elim.clone() });
                    let want = lse(&v);
                    if want < -600.0 { continue; }
                    kinds[if c.ids.len() == 2 { 0 } else if c.elim.is_empty() { 2 } else { 1 }] += 1;
                    n += 1;
                    worst = worst.max((loglik(&s, &one, false, &mut w) - want).abs());
                }
            }
        }
        println!("{n} compared {kinds:?}, largest difference {worst:e}");
        assert!(n > 1000 && worst < 1e-6 && kinds.iter().all(|x| *x > 0));
    }
    /// 沒有資料時，跨維度移動要還原先驗：群數均勻、樹形均勻、比例的二次動差正確。
    #[test]
    fn moves_keep_the_prior() {
        for sim in [false, true] {
            let pr = Prior::new(0.62, sim);
            let mut r = Rng(5);
            let mut s = pr.draw(&mut r);
            let mut lp = pr.ln(&s);
            let (mut nk, mut su, mut sp, mut n1, mut names) = ([0.0; 8], [0.0; 8], [0.0; 8], 0.0, BTreeMap::new());
            let n = 6_000_000;
            for it in 0..n {
                if let Some((x, a)) = step(&s, &mut r, sim) {
                    let np = pr.ln(&x);
                    if np.is_finite() && r.u().ln() < np - lp + a { s = x; lp = np; }
                }
                if it % 8 == 0 { let (a, b) = (pr.alpha(&s, true), pr.alpha(&s, false)); s.a1 = r.u() < 1.0 / (1.0 + (b - a).exp()); lp = pr.ln(&s); }
                nk[s.k] += 1.0;
                if s.a1 { n1 += 1.0; su[s.k] += s.u[..s.k].iter().map(|x| x * x).sum::<f64>(); }
                sp[s.k] += s.p[usize::from(sim)..s.k].iter().map(|x| x * x).sum::<f64>();
                if s.k == 4 && it % 10 == 0 { let v: Vec<Option<usize>> = (0..4).map(|i| if i == 0 { None } else { Some(s.par[i]) }).collect(); *names.entry(canon(&v)).or_insert(0.0) += 10.0; }
            }
            println!("sim {sim} K {:?} a1 {:.3} tree4 {:?}", nk.map(|x| (x / n as f64 * 1000.0).round() / 1000.0), n1 / n as f64, names.iter().map(|x| (x.0.clone(), (x.1 / nk[4] * 1000.0f64).round() / 1000.0)).collect::<Vec<_>>());
            for k in 2..=6 { if nk[k] > 0.0 {
                let m = if sim { k - 1 } else { k };
                println!("k {k}: sum p^2 {:.3} (expect {:.3})  sum u^2 a1 {:.3} (expect {:.3})", sp[k] / nk[k], 2.0 / (m as f64 + 1.0), su[k] / (nk[k] * n1 / n as f64), 2.0 / (k as f64 + 1.0));
            } }
            let want = if sim { 1.0 / 3.0 } else { 1.0 / 6.0 };
            let ks = if sim { 3..=5 } else { 1..=6 };
            for k in ks { assert!((nk[k] / n as f64 - want).abs() < 0.015, "K {k}: {}", nk[k] / n as f64); }
        }
    }
}
