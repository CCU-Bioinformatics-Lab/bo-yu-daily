//! 一個樣本的完整似然：給定 clone 樹、每個 clone 的細胞比例、每群的 SNV 比例，
//! 所有 read 的機率（每個 SNV 屬於哪一群已經加總掉）。
//!
//! - 一條 read 只蓋到一個（看得到的、同 HP 的）SNV：二項，期望＝CCF × purity。
//! - 一條 read 蓋到 ≥ 2 個：用整條 read 的樣式，機率＝基因型剛好是這個樣式的細胞比例。
//!   10 和 01 都出現在同一群、或父子之間出現兩種不相容的樣式，機率就是 0（加一個很小的地板）。
//! - 每個 SNV 都以「至少看到一條突變 read」為條件，因為沒看到的 SNV 不在輸入裡。
use crate::*;

/// 期望比例（CCF × purity）的格點：1/GRID、2/GRID、…、1
pub const GRID: usize = 2000;
pub const KMAX: usize = 8;

/// 被 read 連在一起的一組 SNV。
pub struct Comp {
    /// SNV（照位置排）
    pub snv: Vec<usize>,
    /// 每步的程式：加入第 t 個 SNV 之後要乘的因子、以及之後要留下的 SNV
    steps: Vec<StepC>,
}
struct StepC {
    /// 加入後作用中的 SNV 數
    n: usize,
    /// (read 樣式組, 組內每個 SNV 在作用中清單的位置)
    groups: Vec<(usize, Vec<usize>)>,
    /// 用完可以加總掉的位置（由大到小）
    drop: Vec<usize>,
}
/// 蓋到同一組 SNV 的 read：每種樣式的條數（樣式的第 s 位＝組內第 s 個 SNV 有沒有突變）。
pub struct Group {
    pub snv: Vec<usize>,
    pub count: Vec<(usize, f64)>,
}

pub struct Data {
    pub names: Vec<String>,
    /// 給定的 purity 與它的誤差（標準差；0＝當成完全準）
    pub purity: f64,
    pub purity_sd: f64,
    /// 每個 SNV：單獨的突變 read、單獨的 read、自己 HP 的總 read
    pub key: Vec<(usize, usize, usize)>,
    /// short read（突變、總數），沒有就是 (0, 0)
    pub short: Vec<(usize, usize)>,
    row_of: Vec<usize>,
    /// [格點][列] 的似然，每列除以自己的最大值
    tab: Vec<f64>,
    rows: usize,
    /// 每列在「只屬於單獨 SNV」時的個數
    mult: Vec<f64>,
    pub groups: Vec<Group>,
    /// 每個群數各一份，第一次用到時才建
    plans: Vec<std::sync::OnceLock<Plan>>,
    /// 每種組大小實際出現過的 read 樣式（只算這些的對數，其他不會用到）
    bits: Vec<Vec<usize>>,
    pub comps: Vec<Comp>,
    /// 每個樣式組要帶的「一起被看到」修正：(組內位置 a, b, 讀數)
    fix: Vec<Vec<(usize, usize, (f64, f64, f64))>>,
    /// 每個格點：一個 SNV 至少看到一條突變 read 的機率（對各 SNV 的深度平均）
    det: Vec<f64>,
    /// 群大小的先驗放在「被看到之前」（預設關）
    pub raw: bool,
    /// read 來源的分類分數：每格「腫瘤機率／正常機率」。空的＝沒有這種資料
    pub lam: Vec<f64>,
    /// 每個 SNV 單獨的、沒突變的 read 在各格的數目；每個樣式組「全部沒突變」的 read 在各格的數目
    one: Vec<Vec<f64>>,
    zb: Vec<Vec<f64>>,
    /// 每個 SNV 的對數似然最大值（給定 purity 時）
    norm: Vec<f64>,
    /// 中性尾巴（選用）：多一個狀態，SNV 不屬於任何 clone，CCF 各自不同
    tail: Option<Tail>,
    /// 每列對數似然的最大值；每列的一個代表 SNV（只有沒和別人相連的 SNV）
    top: Vec<f64>,
    rep: Vec<usize>,
    /// 平均漏讀率（細胞有突變、read 沒讀到）；0 = 不考慮
    pub drop: f64,
    /// 修正項裡最大的讀數
    most: usize,
    /// 開啟修正（預設關，保留 T1 的行為）
    pub joint: bool,
    /// 同一份資料、不看整條 read 樣式的版本：給抽樣先收斂用，不影響答案
    pub pre: Option<Box<Data>>,
    /// 找 SNV 那一段的深度（兩段、而且第二段獨立抽時才有；尾巴成分用）
    pub found: Vec<usize>,
    /// 兩條路進清單時，每個 SNV 的（第一段深度、是不是第一段找到、旁邊深度）；給 `set_two_ways` 用
    pub how: Vec<(usize, bool, usize)>,
    /// 為了控制計算量，被拆成單 SNV 讀數的 read 條數
    pub split: f64,
    /// 被除掉的最大值總和（各群數共用的常數）
    pub base: f64,
    pub eps: f64,
}

fn log1m_exp(x: f64) -> f64 {
    // ln(1 - e^x)，x < 0
    if x > -1e-300 { f64::NEG_INFINITY } else { (-x.exp_m1()).ln() }
}

/// 兩個相鄰 SNV「都被看到」的修正：ln [P(a) P(b) / P(a 且 b)]。同一條 read 會同時讓兩個都被看到，所以不能逐個相乘。
/// `la`、`lb`、`lu`＝一條 read 沒有 a、沒有 b、兩個都沒有的對數機率；`na`、`nb`、`nab`＝蓋到 a、b、兩個都蓋到的 read 數。
/// `err`＝讀錯讓一條 read 看起來同時有 a、b 的機率：兄弟 clone 只有 1 條共同 read 時，「都被看到」只能靠它，不能是 0。
fn together(la: f64, lb: f64, lu: f64, (na, nb, nab): (f64, f64, f64), err: f64) -> f64 {
    let (x, y) = (na * la, nb * lb);
    let z = nab * (lu - la - lb);
    let more = if z > 1.0 { (x + y + z).exp() - (x + y).exp() } else { (x + y).exp() * z.exp_m1() };
    let seen = x.exp_m1() * y.exp_m1();
    -(1.0 + more / seen).max(nab * err / seen).max(1e-300).ln()
}

/// 漏讀率 δ 的先驗：Beta（給定平均與標準差）離散成幾個點，回傳 (δ, 權重)。平均 0 就只有 δ = 0。
pub fn dropout_points(mean: f64, sd: f64) -> Vec<(f64, f64)> {
    if mean <= 0.0 {
        return vec![(0.0, 1.0)];
    }
    let s = (mean * (1.0 - mean) / (sd * sd) - 1.0).max(0.1);
    let (a, b) = (mean * s, (1.0 - mean) * s);
    // 變數換成 δ = u³，讓靠近 0 的地方點比較密
    let v: Vec<(f64, f64)> = (0..60)
        .map(|j| {
            let u = (j as f64 + 0.5) / 60.0;
            let x = u * u * u;
            (x, ((a - 1.0) * x.ln() + (b - 1.0) * (-x).ln_1p()).exp() * 3.0 * u * u)
        })
        .collect();
    let z: f64 = v.iter().map(|x| x.1).sum();
    v.into_iter().map(|(x, w)| (x, w / z)).filter(|x| x.1 > 1e-9).collect()
}

/// 從讀數估漏讀率的平均與標準差（動差法）：只看自己 HP 上突變比例 ≥ 0.8 的 SNV（幾乎都是主幹）。
/// 只適用 purity 接近 1 的樣本；purity 低時主幹的正常 read 來自正常細胞。輸入是每個 SNV 的 (突變, 總數)。
pub fn dropout_from(own: &[(usize, usize)]) -> (f64, f64) {
    let v: Vec<(f64, f64)> = own.iter().filter(|x| x.1 >= 10 && x.0 as f64 >= 0.8 * x.1 as f64).map(|x| ((x.1 - x.0) as f64, x.1 as f64)).collect();
    let n: f64 = v.iter().map(|x| x.1).sum();
    let m = v.iter().map(|x| x.0).sum::<f64>() / n.max(1.0);
    let extra = v.iter().map(|x| (x.0 - x.1 * m).powi(2) - x.1 * m * (1.0 - m)).sum::<f64>() / v.iter().map(|x| x.1 * (x.1 - 1.0)).sum::<f64>().max(1.0);
    (m, extra.max(0.0).sqrt())
}

const STEPS: usize = 200;

/// 中性尾巴的累積表：CCF × purity 從 0 積到第 s 格（每格 1/STEPS），密度 ∝ 1/x²、再乘上被找到的機率。
struct Tail {
    z: Vec<f64>,
    /// [格 × SNV] 全部讀數的似然，除以那個 SNV 自己的最大值
    cum: Vec<f64>,
    /// 上面除掉的最大值（對數，相對於那個 SNV 所在列的 `top`）
    peak: Vec<f64>,
    /// 每個 SNV 自己的突變比例；相連 read 裡的 (突變, 沒突變) 條數
    hat: Vec<f64>,
    link: Vec<(f64, f64)>,
}

/// n 條 read、每條有突變的機率 x，至少 m 條有突變的機率。
fn at_least(m: usize, n: usize, x: f64) -> f64 {
    let (mut p, mut s) = ((n as f64 * (-x).ln_1p()).exp(), 0.0);
    for a in 0..m.min(n + 1) {
        s += p;
        p *= (n - a) as f64 / (a + 1) as f64 * x / (1.0 - x);
    }
    (1.0 - s).max(0.0)
}

impl Data {
    /// 每個 SNV 的 (單獨突變, 單獨總數, 自己 HP 總數)、short read、read 樣式組。`order`＝SNV 的位置序。
    pub fn new(names: Vec<String>, purity: f64, key: Vec<(usize, usize, usize)>, short: Vec<(usize, usize)>, groups: Vec<Group>, order: &[usize], eps: f64) -> Data {
        Self::build(names, purity, key, short, groups, order, eps, false)
    }
    /// `each`：每個 SNV 自己一列（讀數相同也不合併）
    #[allow(clippy::too_many_arguments)]
    fn build(names: Vec<String>, purity: f64, key: Vec<(usize, usize, usize)>, short: Vec<(usize, usize)>, groups: Vec<Group>, order: &[usize], eps: f64, each: bool) -> Data {
        let m = key.len();
        let mut idx: HashMap<((usize, usize, usize), (usize, usize), usize), usize> = HashMap::new();
        let mut uniq = vec![];
        let row_of: Vec<usize> = (0..m)
            .map(|i| {
                *idx.entry((key[i], short[i], if each { i } else { 0 })).or_insert_with(|| {
                    uniq.push((key[i], short[i]));
                    uniq.len() - 1
                })
            })
            .collect();
        let rows = uniq.len();
        let mut tab = vec![0.0; (GRID + 1) * rows];
        let mut top = vec![f64::NEG_INFINITY; rows];
        for g in 1..=GRID {
            let c = (g as f64 / GRID as f64).min(1.0 - 1e-9);
            let (lp, lq) = (c.ln(), (-c).ln_1p());
            let (sp, sq) = ((c / 2.0).ln(), (-c / 2.0).ln_1p());
            for (r, ((a, n, all), (x, t))) in uniq.iter().enumerate() {
                let mut l = *a as f64 * lp + (n - a) as f64 * lq - log1m_exp(*all as f64 * lq);
                if *t > 0 {
                    l += *x as f64 * sp + (t - x) as f64 * sq;
                }
                tab[g * rows + r] = l;
                top[r] = top[r].max(l);
            }
        }
        for g in 1..=GRID {
            for r in 0..rows {
                tab[g * rows + r] = (tab[g * rows + r] - top[r]).exp();
            }
        }
        let base = row_of.iter().map(|&r| top[r]).sum();
        let mut depth: BTreeMap<usize, f64> = BTreeMap::new();
        key.iter().for_each(|k| *depth.entry(k.2).or_default() += 1.0 / m as f64);
        let det = (0..=GRID).map(|g| depth.iter().map(|(n, x)| x * -(*n as f64 * (-(g as f64 / GRID as f64).min(1.0 - 1e-9)).ln_1p()).exp_m1()).sum()).collect();
        let mut bits: Vec<Vec<usize>> = vec![vec![]; 12];
        for g in &groups {
            for &(b, _) in &g.count {
                if !bits[g.snv.len()].contains(&b) {
                    bits[g.snv.len()].push(b);
                }
            }
        }
        // 相鄰、至少有一條 read 同時蓋到的 SNV：修正項掛在第一個同時含有兩者的樣式組上
        let mut rank = vec![0; m];
        order.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
        let mut deep: Vec<f64> = key.iter().map(|k| k.1 as f64).collect();
        let mut near: HashMap<(usize, usize), (f64, usize)> = HashMap::new();
        for (gi, g) in groups.iter().enumerate() {
            let n: f64 = g.count.iter().map(|x| x.1).sum();
            g.snv.iter().for_each(|&i| deep[i] += n);
            for w in g.snv.windows(2) {
                debug_assert!(rank[w[0]] < rank[w[1]]);
                near.entry((w[0], w[1])).or_insert((0.0, gi)).0 += n;
            }
        }
        // 0-1-2 之間若有 read 只列出 0、2（中間那個 SNV 被拆掉），只留每個 SNV 往後最近的一個，避免重複修正
        let mut next: HashMap<usize, usize> = HashMap::new();
        for &(a, b) in near.keys() {
            let e = next.entry(a).or_insert(b);
            if rank[b] < rank[*e] {
                *e = b;
            }
        }
        let mut fix = vec![vec![]; groups.len()];
        for (&(a, b), &(n, gi)) in &near {
            if next[&a] != b {
                continue;
            }
            // 「被看到」發生在第一段定序時，共同讀數照深度比例換算
            let (na, nb) = (key[a].2 as f64, key[b].2 as f64);
            let nab = (n * (na / deep[a]).min(nb / deep[b])).round().min(na).min(nb);
            let at = |i: usize| groups[gi].snv.iter().position(|&x| x == i).unwrap();
            fix[gi].push((at(a), at(b), (na, nb, nab)));
        }
        let (comps, single) = link(m, &groups, order);
        let mut mult = vec![0.0; rows];
        single.iter().for_each(|&i| mult[row_of[i]] += 1.0);
        let mut rep = vec![0; rows];
        single.iter().for_each(|&i| rep[row_of[i]] = i);
        Data { names, purity, purity_sd: 0.0, key, short, row_of, tab, rows, mult, groups, plans: (0..=2 * KMAX).map(|_| Default::default()).collect(), bits, comps, most: fix.iter().flatten().map(|f: &(usize, usize, (f64, f64, f64))| f.2 .0.max(f.2 .1) as usize).max().unwrap_or(0), fix, joint: false, det, raw: false, drop: 0.0, lam: vec![], one: vec![], zb: vec![], norm: vec![], tail: None, top, rep, pre: None, found: vec![], how: vec![], split: 0.0, base, eps }
    }

    /// 改用「每個 SNV 有自己的漏讀率」：單獨的讀數對 δ 積分，相連的 read 用平均值。
    pub fn set_dropout(&mut self, mean: f64, sd: f64) {
        if let Some(p) = self.pre.as_mut() {
            p.set_dropout(mean, sd);
        }
        self.drop = mean;
        let pts = dropout_points(mean, sd);
        let mut uniq = vec![((0, 0, 0), (0, 0)); self.rows];
        self.row_of.iter().enumerate().for_each(|(i, &r)| uniq[r] = (self.key[i], self.short[i]));
        let mut top = vec![f64::NEG_INFINITY; self.rows];
        for g in 1..=GRID {
            let c = (g as f64 / GRID as f64).min(1.0 - 1e-9);
            let (sp, sq) = ((c / 2.0).ln(), (-c / 2.0).ln_1p());
            let ln: Vec<(f64, f64, f64)> = pts.iter().map(|(d, w)| ((c * (1.0 - d)).ln(), (-c * (1.0 - d)).ln_1p(), w.ln())).collect();
            for (r, ((a, n, all), (x, t))) in uniq.iter().enumerate() {
                let v: Vec<f64> = ln.iter().map(|(p, q, w)| w + *a as f64 * p + (n - a) as f64 * q).collect();
                let m = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let seen: f64 = ln.iter().map(|(_, q, w)| w.exp() * -(*all as f64 * q).exp_m1()).sum();
                let mut l = m + v.iter().map(|x| (x - m).exp()).sum::<f64>().ln() - seen.max(1e-300).ln();
                if *t > 0 {
                    l += *x as f64 * sp + (t - x) as f64 * sq;
                }
                self.tab[g * self.rows + r] = l;
                top[r] = top[r].max(l);
            }
        }
        for g in 1..=GRID {
            for r in 0..self.rows {
                self.tab[g * self.rows + r] = (self.tab[g * self.rows + r] - top[r]).exp();
            }
        }
        self.base = self.row_of.iter().map(|&r| top[r]).sum();
    }

    /// 加入 read 來源的分類分數。`lam[格]`＝腫瘤機率／正常機率；要用 `build(…, each = true)` 建的資料。
    fn set_source(&mut self, lam: Vec<f64>, one: Vec<Vec<f64>>, zb: Vec<Vec<f64>>) {
        assert!(self.rows == self.key.len() && self.drop == 0.0);
        self.lam = lam;
        self.one = one;
        self.zb = zb;
        self.norm = vec![0.0; self.key.len()];
        let mut top = vec![f64::NEG_INFINITY; self.key.len()];
        for g in 1..=200 {
            let x = self.column((g as f64 / 200.0).min(1.0 - 1e-9), self.purity);
            top.iter_mut().zip(x).for_each(|(a, b)| *a = a.max(b.ln()));
        }
        self.base = top.iter().sum();
        self.norm = top;
    }
    /// CCF c 的群對每個 SNV 單獨讀數的似然。突變 read 一定來自腫瘤；沒突變的 read 是「沒有這個突變的腫瘤細胞」或正常細胞，依分數加權。
    fn column(&self, c: f64, rho: f64) -> Vec<f64> {
        let v = (c * rho).clamp(1.0 / GRID as f64, 1.0 - 1e-9);
        let (lp, lq) = (v.ln(), (-v).ln_1p());
        let zero: Vec<f64> = self.lam.iter().map(|l| ((rho - v).max(0.0) * l + 1.0 - rho).max(1e-12).ln()).collect();
        self.key
            .iter()
            .zip(&self.one)
            .zip(&self.norm)
            .map(|((&(a, _, all), z), top)| (a as f64 * lp + z.iter().zip(&zero).map(|(n, l)| n * l).sum::<f64>() - log1m_exp(all as f64 * lq) - top).exp())
            .collect()
    }
    /// 有來源分數時，每群 × 每個 SNV 的似然；沒有就是空的，照舊查格點表。
    fn columns(&self, t: &Theta) -> Vec<f64> {
        if self.lam.is_empty() { vec![] } else { t.ccf().iter().flat_map(|c| self.column(*c, t.rho)).collect() }
    }
    fn look(&self, cols: &[f64], i: usize, j: usize, c: f64) -> f64 {
        if cols.is_empty() { self.cell(i, c) } else { cols[j * self.rows + self.row_of[i]] }
    }
    /// 樣式組裡「全部沒突變」的 read：來源分數加權後的對數似然。`none`＝腫瘤細胞裡沒有這些突變的比例。
    fn blank(&self, g: usize, m: usize, none: f64, rho: f64) -> f64 {
        let add = self.eps / (1 << m) as f64;
        self.zb[g].iter().zip(&self.lam).map(|(n, l)| if *n > 0.0 { n * ((none * rho * l + 1.0 - rho) * (1.0 - self.eps) + add).ln() } else { 0.0 }).sum()
    }

    /// 樣式組 g「全部沒突變」的 read 對每個細胞集合的對數似然；`ln`＝[格 × 集合] 的對數，由 `tables` 算好。
    fn dimmed(&self, g: usize, ln: &[f64], size: usize) -> Vec<f64> {
        let mut y = vec![0.0; size];
        for (n, l) in self.zb[g].iter().zip(ln.chunks(size)).filter(|x| *x.0 > 0.0) {
            y.iter_mut().zip(l).for_each(|(a, b)| *a += n * b);
        }
        y
    }

    /// 收 SNV 的門檻是至少 `n` 條突變 read（只有一段定序）：每個 SNV 的似然改成以「至少 n 條」為條件（原本是至少 1 條）。
    /// 要在 `set_tail` 之前呼叫。相連 SNV 的聯合修正只推導過 1 條的情形，要關掉。
    pub fn set_least(&mut self, n: usize) {
        assert!(!self.joint && self.lam.is_empty() && self.drop == 0.0 && self.tail.is_none(), "--min-seen 不能和 --joint-seen、read 分數、漏讀率一起用");
        if let Some(p) = self.pre.as_mut() {
            p.set_least(n);
        }
        let mut uniq = vec![((0, 0, 0), (0, 0)); self.rows];
        self.row_of.iter().enumerate().for_each(|(i, &r)| uniq[r] = (self.key[i], self.short[i]));
        let mut top = vec![f64::NEG_INFINITY; self.rows];
        for g in 1..=GRID {
            let c = (g as f64 / GRID as f64).min(1.0 - 1e-9);
            let (lp, lq, sp, sq) = (c.ln(), (-c).ln_1p(), (c / 2.0).ln(), (-c / 2.0).ln_1p());
            for (r, ((a, d, all), (x, t))) in uniq.iter().enumerate() {
                let mut l = *a as f64 * lp + (d - a) as f64 * lq - at_least(n, *all, c).max(1e-300).ln();
                if *t > 0 {
                    l += *x as f64 * sp + (t - x) as f64 * sq;
                }
                self.tab[g * self.rows + r] = l;
                top[r] = top[r].max(l);
            }
        }
        for g in 1..=GRID {
            for r in 0..self.rows {
                self.tab[g * self.rows + r] = (self.tab[g * self.rows + r] - top[r]).exp();
            }
        }
        self.base = self.row_of.iter().map(|&r| top[r]).sum();
        self.top = top;
        let mut depth: BTreeMap<usize, f64> = BTreeMap::new();
        self.key.iter().for_each(|k| *depth.entry(k.2).or_default() += 1.0 / self.key.len() as f64);
        self.det = (0..=GRID).map(|g| depth.iter().map(|(d, w)| w * at_least(n, *d, (g as f64 / GRID as f64).min(1.0 - 1e-9))).sum()).collect();
    }
    /// SNV 可以由兩條路進清單：第一段定序至少 `min` 條突變 read（`how` = (第一段深度, true, 旁邊深度)），
    /// 或第一段沒找到、但第二段「因為蓋到別的目標而留下來」的 read 裡至少 `min` 條（false）。兩段獨立。
    /// 第一段找到的用全部第二段讀數（至少 1 條才留下）；旁邊找到的只用那些留下來的 read。似然以「進了清單」為條件。
    pub fn set_two_ways(&mut self, min: usize, how: &[(usize, bool, usize)]) {
        assert!(!self.joint && self.lam.is_empty() && self.drop == 0.0 && self.tail.is_none() && self.rows == self.key.len());
        let mut det = vec![0.0; GRID + 1];
        if let Some(p) = self.pre.as_mut() {
            p.set_two_ways(min, how);
        }
        let mut top = vec![f64::NEG_INFINITY; self.rows];
        for g in 1..=GRID {
            let c = (g as f64 / GRID as f64).min(1.0 - 1e-9);
            let (lp, lq) = (c.ln(), (-c).ln_1p());
            for i in 0..self.key.len() {
                let (r, (a, d, all), (n1, first, side)) = (self.row_of[i], self.key[i], how[i]);
                let p1 = at_least(min, n1, c);
                let listed = p1 * at_least(1, all, c) + (1.0 - p1) * at_least(min, side, c);
                det[g] += listed / self.key.len() as f64;
                let way = if first { p1 } else { 1.0 - p1 };
                let l = a as f64 * lp + (d - a) as f64 * lq + way.max(1e-300).ln() - listed.max(1e-300).ln();
                self.tab[g * self.rows + r] = l;
                top[r] = top[r].max(l);
            }
        }
        for g in 1..=GRID {
            for r in 0..self.rows {
                self.tab[g * self.rows + r] = (self.tab[g * self.rows + r] - top[r]).exp();
            }
        }
        self.base = self.row_of.iter().map(|&r| top[r]).sum();
        self.det = det;
        self.top = top;
    }
    /// 開啟中性尾巴。`min`＝至少幾條突變 read 才會被收進來；`first`＝找 SNV 那一段的深度（空的＝只有一段，就用讀數本身的深度）。
    /// 每個 clone 內部的中性突變，CCF 密度 ∝ π_k / x²（x < π_k）。狀態 k＋j＝「在 clone j 裡的尾巴」：
    /// 只有 clone j 的一部分細胞帶這個突變，那一部分的比例由 SNV 自己的讀數代入。
    pub fn set_tail(&mut self, min: usize, first: &[usize]) {
        assert!(self.lam.is_empty() && !self.raw, "tail does not go with --raw-share or read scores");
        let whole: Vec<(usize, usize)> = self.pre.as_deref().unwrap_or(self).key.iter().map(|k| (k.0, k.1)).collect();
        if let Some(p) = self.pre.as_mut() {
            p.set_tail(min, first);
        }
        let m = self.len();
        let mut depth: BTreeMap<usize, f64> = BTreeMap::new();
        (0..m).for_each(|i| *depth.entry(if first.is_empty() { whole[i].1 } else { first[i] }).or_default() += 1.0 / m as f64);
        let own = |i: usize, x: f64| {
            let ((v, n), (s, t)) = (whole[i], self.short[i]);
            let l = v as f64 * x.ln() + (n - v) as f64 * (-x).ln_1p();
            if t > 0 { l + s as f64 * (x / 2.0).ln() + (t - s) as f64 * (-x / 2.0).ln_1p() } else { l }
        };
        let at = |g: usize| (g as f64 / GRID as f64).min(1.0 - 1e-9);
        let high: Vec<f64> = (0..m).map(|i| (1..=GRID).map(|g| own(i, at(g))).fold(f64::NEG_INFINITY, f64::max)).collect();
        let (mut z, mut cum) = (vec![0.0; STEPS + 1], vec![0.0; (STEPS + 1) * m]);
        let (mut az, mut acc) = (0.0, vec![0.0; m]);
        for g in 1..=GRID {
            let x = at(g);
            let found: f64 = depth.iter().map(|(n, w)| w * at_least(min, *n, x)).sum();
            let a = 1.0 / (g * g) as f64;
            az += a * found;
            // 只有一段時，讀數本身就滿足 ≥ min；兩段時，讀數和「被找到」是獨立的兩件事
            let a = if first.is_empty() { a } else { a * found };
            for (i, y) in acc.iter_mut().enumerate() {
                *y += a * (own(i, x) - high[i]).exp();
            }
            if g % (GRID / STEPS) == 0 {
                let s = g / (GRID / STEPS);
                z[s] = az;
                cum[s * m..(s + 1) * m].copy_from_slice(&acc);
            }
        }
        let peak = (0..m).map(|i| high[i] - self.top[self.row_of[i]]).collect();
        let hat = whole.iter().map(|&(v, n)| (v as f64).max(0.5) / (n as f64).max(1.0)).collect();
        let link = whole.iter().zip(&self.key).map(|(w, k)| ((w.0 - k.0) as f64, ((w.1 - w.0) - (k.1 - k.0)) as f64)).collect();
        self.tail = Some(Tail { z, cum, peak, hat, link });
    }
    /// 狀態數：k 個 clone；有尾巴時再加「在每個 clone 裡的尾巴」k 個。
    fn states(t: &Theta) -> usize {
        t.pi.len() * if t.w.len() > t.pi.len() { 2 } else { 1 }
    }
    /// SNV i 是 clone j 裡的尾巴時：(j 的一個細胞帶突變的機率, 一條 read 帶突變的機率)。
    fn part(&self, t: &Theta, i: usize, j: usize) -> (f64, f64) {
        let all = t.rho * t.pi[j] * (1.0 - self.drop);
        let f = (self.tail.as_ref().unwrap().hat[i] / all).min(0.99);
        (f, f * all)
    }
    /// [clone j × SNV] 屬於 j 裡的尾巴的似然 × 尾巴落在 j 的比例；`t.w` 沒有多一格就是空的（沒開）。
    /// 相連 read 的機率由樣式表負責，這裡先除掉（用代入的比例）。
    fn tail_lik(&self, t: &Theta) -> Vec<f64> {
        if t.w.len() == t.pi.len() {
            return vec![];
        }
        let (tl, m) = (self.tail.as_ref().expect("set_tail first"), self.len());
        let (mut o, mut z) = (vec![0.0; m * t.pi.len()], 0.0);
        for (j, p) in t.pi.iter().enumerate() {
            let y = p * t.rho * STEPS as f64;
            let s = (y as usize).min(STEPS - 1);
            let (u, v) = (p * (1.0 - y + s as f64), p * (y - s as f64));
            z += u * tl.z[s] + v * tl.z[s + 1];
            for (((x, a), b), i) in o[j * m..].iter_mut().zip(&tl.cum[s * m..(s + 1) * m]).zip(&tl.cum[(s + 1) * m..(s + 2) * m]).zip(0..) {
                let l = u * a + v * b;
                // 太不可能的直接當 0，樣式表就不用算
                if l > 1e-14 * p {
                    let (a, r) = tl.link[i];
                    let e = if a + r > 0.0 {
                        let q = self.part(t, i, j).1;
                        a * q.ln() + r * (-q).ln_1p()
                    } else {
                        0.0
                    };
                    *x = l * (tl.peak[i] - e).exp();
                }
            }
        }
        o.iter_mut().for_each(|x| *x /= z.max(1e-300));
        o
    }
    /// 每個 SNV 屬於尾巴（不分在哪個 clone 裡）的似然；只適用沒有相連 read 的資料。
    pub fn tail_all(&self, t: &Theta) -> Vec<f64> {
        let o = self.tail_lik(t);
        (0..if o.is_empty() { 0 } else { self.len() }).map(|i| o[i..].iter().step_by(self.len()).sum()).collect()
    }
    /// 填上樣式組 g 所有「至少一個 SNV 是尾巴」的狀態。只有一個尾巴時，機率由細胞集合的現成表減去尾巴那一份；
    /// 兩個尾巴時再用加減法；三個以上不考慮。`some`、`zero`＝細胞集合 → 對數機率（這條 read 有、沒有看到突變）。
    #[allow(clippy::too_many_arguments)]
    fn tail_fill(&self, g: &Group, y: &mut [f64], t: &Theta, has: &[usize], share: &[f64], some: &[f64], zero: &[f64], tl: &[f64]) {
        let (k, ks, m) = (t.pi.len(), 2 * t.pi.len(), g.snv.len());
        let full = (1usize << k) - 1;
        let add = self.eps / (1 << m) as f64;
        let ln = |p: f64| (p.max(0.0) * (1.0 - self.eps) + add).ln();
        let none = add.ln();
        y.iter_mut().enumerate().filter(|x| { let mut z = x.0; (0..m).any(|_| { let d = z % ks; z /= ks; d >= k }) }).for_each(|x| *x.1 = f64::NEG_INFINITY);
        let live: Vec<Vec<usize>> = g.snv.iter().map(|&i| (0..k).filter(|j| tl[j * self.len() + i] > 0.0).collect()).collect();
        let pw: Vec<usize> = (0..m).map(|s| ks.pow(s as u32)).collect();
        for s in 0..m {
            let rest: Vec<usize> = (0..m).filter(|x| *x != s).collect();
            for &j in &live[s] {
                let x = self.part(t, g.snv[s], j).1;
                let lx = ln(x);
                for mut c in 0..k.pow(rest.len() as u32) {
                    let mut z = (k + j) * pw[s];
                    let mut d = [0usize; 12];
                    for &q in &rest {
                        d[q] = has[c % k];
                        z += c % k * pw[q];
                        c /= k;
                    }
                    let mut v = 0.0;
                    for &(b, n) in &g.count {
                        let set = rest.iter().fold(full, |a, &q| a & if b >> q & 1 == 1 { d[q] } else { !d[q] });
                        let inside = set >> j & 1 == 1;
                        v += n * match (b >> s & 1 == 1, inside) {
                            (true, true) => lx,
                            (true, false) => none,
                            (false, false) => if b == 0 { zero[set] } else { some[set] },
                            _ => ln(share[set] * t.rho + if b == 0 { 1.0 - t.rho } else { 0.0 } - x),
                        };
                    }
                    y[z] = v;
                }
            }
        }
        // 剛好兩個尾巴。三個以上當成不可能（尾巴只占約 1%，同一組 read 上碰到三個的機會可以忽略）
        for s in 0..m {
            for q in s + 1..m {
                let rest: Vec<usize> = (0..m).filter(|x| *x != s && *x != q).collect();
                for (&j, &h) in live[s].iter().flat_map(|j| live[q].iter().map(move |h| (j, h))) {
                    let ((fa, xa), (_, xb)) = (self.part(t, g.snv[s], j), self.part(t, g.snv[q], h));
                    let both = if j == h { fa * xb } else { 0.0 };
                    let (l11, l10, l01) = (ln(both), ln(xa - both), ln(xb - both));

                    for mut c in 0..k.pow(rest.len() as u32) {
                        let mut z = (k + j) * pw[s] + (k + h) * pw[q];
                        let mut d = [0usize; 12];
                        for &x in &rest {
                            d[x] = has[c % k];
                            z += c % k * pw[x];
                            c /= k;
                        }
                        let mut v = 0.0;
                        for &(b, n) in &g.count {
                            let set = rest.iter().fold(full, |a, &x| a & if b >> x & 1 == 1 { d[x] } else { !d[x] });
                            let (ia, ib) = (set >> j & 1 == 1, set >> h & 1 == 1);
                            v += n * match (b >> s & 1 == 1, b >> q & 1 == 1) {
                                (true, true) => if ia && ib { l11 } else { none },
                                (true, false) => if ia { l10 } else { none },
                                (false, true) => if ib { l01 } else { none },
                                _ if !ia && !ib => if b == 0 { zero[set] } else { some[set] },
                                _ => ln(share[set] * t.rho + if b == 0 { 1.0 - t.rho } else { 0.0 } - if ia { xa } else { 0.0 } - if ib { xb } else { 0.0 } + if ia && ib { both } else { 0.0 }),
                            };
                        }
                        y[z] = v;
                    }
                }
            }
        }
    }
    /// 樣式組 g 在狀態 z（至少一個 SNV 是尾巴）下的對數似然：逐 clone 算每種樣式的機率。`tl` 是 0 的狀態不用算。
    fn tail_entry(&self, g: &Group, mut z: usize, t: &Theta, has: &[usize], tl: &[f64]) -> f64 {
        let (k, ks, m) = (t.pi.len(), 2 * t.pi.len(), g.snv.len());
        let mut p = [[0.0; KMAX]; 12];
        let mut tails = 0;
        for (s, p) in p.iter_mut().enumerate().take(m) {
            let d = z % ks;
            z /= ks;
            if d < k {
                (0..k).filter(|c| has[d] >> c & 1 == 1).for_each(|c| p[c] = 1.0 - self.drop);
            } else {
                if tl[(d - k) * self.len() + g.snv[s]] == 0.0 {
                    return f64::NEG_INFINITY;
                }
                tails += 1;
                p[d - k] = self.part(t, g.snv[s], d - k).0 * (1.0 - self.drop);
            }
        }
        if tails > 2 {
            return f64::NEG_INFINITY;
        }
        let add = self.eps / (1 << m) as f64;
        g.count
            .iter()
            .map(|&(b, n)| {
                let of = |c: usize| (0..m).map(|s| if b >> s & 1 == 1 { p[s][c] } else { 1.0 - p[s][c] }).product::<f64>();
                let q = (0..k).map(|c| t.rho * t.pi[c] * of(c)).sum::<f64>() + if b == 0 { 1.0 - t.rho } else { 0.0 };
                n * (q * (1.0 - self.eps) + add).ln()
            })
            .sum()
    }

    pub fn len(&self) -> usize {
        self.key.len()
    }
    pub fn is_empty(&self) -> bool {
        self.key.is_empty()
    }

    /// SNV i 由期望比例 c（CCF × purity）的群產生的相對似然（除以它自己的最大值；不含多 SNV 的 read）。
    pub fn fits(&self, i: usize, c: f64) -> f64 {
        self.cell(i, c)
    }
    fn cell(&self, i: usize, c: f64) -> f64 {
        self.tab[grid(c) * self.rows + self.row_of[i]]
    }

    /// 看得到的 SNV 裡每群的比例。`raw` 開啟時 `t.w` 是「被看到之前」的比例，要乘上那個 CCF 看得到的機率：
    /// 小 clone 本來就會少看到 SNV。
    pub fn share(&self, t: &Theta, c: &[f64]) -> [f64; KMAX] {
        let mut o = [0.0; KMAX];
        o.iter_mut().zip(&t.w).for_each(|(a, b)| *a = *b);
        if self.raw {
            o.iter_mut().zip(c).for_each(|(a, c)| *a *= self.det[grid(*c)]);
            let s: f64 = o.iter().sum();
            o.iter_mut().for_each(|a| *a /= s);
        }
        o
    }

    /// 對數似然（不含 `base`）。
    pub fn lnl(&self, t: &Theta) -> f64 {
        let k = t.pi.len();
        let c = t.vaf();
        let w0 = self.share(t, &c);
        let cols = self.columns(t);
        let mut s = vec![1e-300; self.rows];
        for j in 0..k {
            let from = if cols.is_empty() { grid(c[j]) } else { j } * self.rows;
            let tab = if cols.is_empty() { &self.tab } else { &cols };
            let w = w0[j];
            for (x, y) in s.iter_mut().zip(&tab[from..from + self.rows]) {
                *x += w * y;
            }
        }
        let tl = self.tail_lik(t);
        if !tl.is_empty() {
            s.iter_mut().enumerate().for_each(|(r, x)| *x += w0[k] * tl[self.rep[r]..].iter().step_by(self.len()).sum::<f64>());
        }
        let mut l: f64 = s.iter().zip(&self.mult).map(|(x, m)| if *m > 0.0 { m * x.ln() } else { 0.0 }).sum();
        if !self.comps.is_empty() {
            let f = self.factors(t);
            for q in &self.comps {
                l += self.comp(q, t, &c, &f, None);
            }
        }
        l
    }


    /// 和 `lnl` 相同的值，算得快：樣式機率用「細胞集合 → 比例總和」查表，狀態索引事先排好。
    pub fn fast(&self, t: &Theta) -> f64 {
        self.with(t, &self.tables(t))
    }

    /// 給定樣式表的似然。只換群大小（w）時，樣式表不變，可以重用。
    pub fn with(&self, t: &Theta, tables: &Tables) -> f64 {
        // ks ＝狀態數：k 個 clone，有尾巴時再加「在每個 clone 裡的尾巴」
        let (k, ks) = (t.pi.len(), Self::states(t));
        let c = t.vaf();
        let w0 = self.share(t, &c);
        let tab: &[f64] = if tables.2.is_empty() { &self.tab } else { &tables.2 };
        let at: Vec<usize> = c.iter().enumerate().map(|(j, x)| if tables.2.is_empty() { grid(*x) } else { j } * self.rows).collect();
        let mut s = vec![1e-300; self.rows];
        for j in 0..k {
            let g = at[j];
            let w = w0[j];
            for (x, y) in s.iter_mut().zip(&tab[g..g + self.rows]) {
                *x += w * y;
            }
        }
        if ks > k {
            for (r, x) in s.iter_mut().enumerate().filter(|x| self.mult[x.0] > 0.0) {
                *x += w0[k] * tables.3[self.rep[r]..].iter().step_by(self.len()).sum::<f64>();
            }
        }
        let one = |j: usize, i: usize| if j < k { w0[j] * tab[at[j] + self.row_of[i]] } else { w0[k] * tables.3[(j - k) * self.len() + i] };
        let mut l: f64 = s.iter().zip(&self.mult).map(|(x, m)| if *m > 0.0 { m * x.ln() } else { 0.0 }).sum();
        if self.comps.is_empty() {
            return l;
        }
        let (f, off) = (&tables.0, tables.1);
        l += off;
        let plan = self.plans[ks].get_or_init(|| self.plan(ks));
        let (mut v, mut x) = (Vec::with_capacity(256), Vec::with_capacity(256));
        for (ci, q) in self.comps.iter().enumerate() {
            if let ([a, b], Some(g)) = (q.snv.as_slice(), plan.pair[ci]) {
                let f = &f[g];
                let mut ea = [0.0; 2 * KMAX];
                for j in 0..ks {
                    ea[j] = one(j, *a);
                }
                let mut sum = 0.0;
                for jb in 0..ks {
                    let y: f64 = ea[..ks].iter().zip(&f[jb * ks..(jb + 1) * ks]).map(|(x, y)| x * y).sum();
                    sum += one(jb, *b) * y;
                }
                l += if sum > 1e-250 { sum.ln() } else { self.slow(q, t, &c, &q.groups()) };
                continue;
            }
            v.clear();
            v.push(1.0);
            let (mut log, mut ok) = (0.0, true);
            for (st, (step, &i)) in q.steps.iter().zip(&q.snv).enumerate() {
                x.clear();
                let mut on = [false; 2 * KMAX];
                for j in 0..ks {
                    let e = one(j, i);
                    on[j] = e != 0.0;
                    x.extend(v.iter().map(|o: &f64| o * e));
                }
                for (gi, (g, _)) in step.groups.iter().enumerate() {
                    let f = &f[*g];
                    // 整塊都是 0 的狀態不用乘
                    let n = v.len();
                    for ((y, z), _) in x.chunks_exact_mut(n).zip(plan.maps[ci][st][gi].chunks_exact(n)).zip(on).filter(|a| a.1) {
                        for (y, z) in y.iter_mut().zip(z) {
                            *y *= f[*z as usize];
                        }
                    }
                }
                for &d in &step.drop {
                    let p = ks.pow(d as u32);
                    let n = x.len() / ks;
                    v.clear();
                    v.resize(n, 0.0);
                    for (hi, block) in x.chunks_exact(p * ks).enumerate() {
                        for part in block.chunks_exact(p) {
                            for (y, z) in v[hi * p..(hi + 1) * p].iter_mut().zip(part) {
                                *y += z;
                            }
                        }
                    }
                    std::mem::swap(&mut v, &mut x);
                }
                let s: f64 = x.iter().sum();
                if s <= 1e-250 {
                    ok = false;
                    break;
                }
                log += s.ln();
                x.iter_mut().for_each(|a| *a /= s);
                std::mem::swap(&mut v, &mut x);
            }
            l += if ok { log + v.iter().sum::<f64>().ln() } else { self.slow(q, t, &c, &q.groups()) };
        }
        l
    }

    /// 快速版算到太小時，改用對數版；減掉已經加進 `off` 的常數。
    fn slow(&self, q: &Comp, t: &Theta, c: &[f64], groups: &[usize]) -> f64 {
        // 只算這一段用到的樣式組
        let f = self.logs_of(t, self.joint, Some(groups));
        let raw = if self.joint { self.logs_of(t, false, Some(groups)) } else { f.clone() };
        let off: f64 = groups.iter().map(|&g| raw[g].iter().copied().fold(f64::NEG_INFINITY, f64::max)).sum();
        self.comp(q, t, c, &f, None) - off
    }

    /// 把「一起被看到」的修正加進樣式組的對數似然表。`none[集合]`＝一條 read 不來自這些 clone 的對數機率。
    fn add_fix(&self, g: usize, ks: usize, has: &[usize], none: &[f64], y: &mut [f64]) {
        for &(a, b, n) in &self.fix[g] {
            let mut t = [0.0; 4 * KMAX * KMAX];
            for (i, &ha) in has.iter().enumerate() {
                for (j, &hb) in has.iter().enumerate() {
                    t[i * ks + j] = together(none[ha], none[hb], none[ha | hb], n, self.eps / 4.0);
                }
            }
            let (pa, pb) = (ks.pow(a as u32), ks.pow(b as u32));
            y.iter_mut().enumerate().for_each(|(z, y)| *y += t[z / pa % ks * ks + z / pb % ks]);
        }
    }
    /// 每個 clone 集合：一條 read 不來自它們的對數機率（下限和單 SNV 的格點一致）。
    fn none(&self, share: &[f64], rho: f64) -> Vec<f64> {
        share.iter().map(|s| (-(s * rho).clamp(1.0 / GRID as f64, 1.0 - 1e-9)).ln_1p()).collect()
    }

    /// 修正項的快速版：0…最大讀數的次方先乘好，之後只查表。`one[n]`＝clone 群 i 的 SNV 在 n 條 read 都沒被看到，`two[n]`＝i、j 都沒有。
    fn powers(&self, has: &[usize], none: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let k = has.len();
        let q1: Vec<f64> = has.iter().map(|h| none[*h].exp()).collect();
        let q2: Vec<f64> = has.iter().flat_map(|a| has.iter().map(move |b| none[a | b].exp())).collect();
        let (mut one, mut two) = (vec![1.0; k], vec![1.0; k * k]);
        for n in 0..self.most {
            for i in 0..k {
                one.push(one[n * k + i] * q1[i]);
            }
            for i in 0..k * k {
                two.push(two[n * k * k + i] * q2[i]);
            }
        }
        (one, two)
    }
    /// 和 `add_fix` 相同，但直接乘在機率上。
    fn mul_fix(&self, g: usize, k: usize, ks: usize, (one, two): &(Vec<f64>, Vec<f64>), y: &mut [f64]) {
        for &(a, b, (na, nb, nab)) in &self.fix[g] {
            let (na, nb, nab) = (na as usize, nb as usize, nab as usize);
            // 尾巴的 SNV 自己算「被看到」，不用修正
            let mut t = [1.0; 4 * KMAX * KMAX];
            for i in 0..k {
                for j in 0..k {
                    let (x, z) = (one[na * k + i], one[nb * k + j]);
                    let both = 1.0 - x - z + two[(nab * k + i) * k + j] * one[(na - nab) * k + i] * one[(nb - nab) * k + j];
                    t[i * ks + j] = (1.0 - x) * (1.0 - z) / both.max(nab as f64 * self.eps / 4.0).max(1e-300);
                }
            }
            if y.len() == ks * ks {
                for j in 0..ks {
                    for i in 0..ks {
                        y[j * ks + i] *= t[i * ks + j];
                    }
                }
                continue;
            }
            let (pa, pb) = (ks.pow(a as u32), ks.pow(b as u32));
            y.iter_mut().enumerate().filter(|x| *x.1 != 0.0).for_each(|(z, y)| *y *= t[z / pa % ks * ks + z / pb % ks]);
        }
    }

    /// 每個樣式組在每種標籤組合下的似然，除以組內最大值；第二個回傳值是所有最大值的對數和。
    pub fn tables(&self, t: &Theta) -> Tables {
        let (k, ks) = (t.pi.len(), Self::states(t));
        let tl = self.tail_lik(t);
        // share[集合] = 這些 clone 的細胞比例總和
        let mut share = vec![0.0; 1 << k];
        for m in 1..1usize << k {
            let b = m.trailing_zeros() as usize;
            share[m] = share[m & (m - 1)] + t.pi[b];
        }
        let has: Vec<usize> = t.ancestors().iter().map(|a| a.iter().enumerate().map(|(i, x)| (*x as usize) << i).sum()).collect();
        let pow = if self.joint { self.powers(&has, &self.none(&share, t.rho)) } else { (vec![], vec![]) };
        if self.drop > 0.0 {
            // 有漏讀率時樣式不再對應單一細胞集合，改用逐樣式的對數版
            let mut off = 0.0;
            let mut out = self.logs(t, false);
            for (gi, y) in out.iter_mut().enumerate() {
                let top = y.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                off += top;
                y.iter_mut().for_each(|a| *a = (*a - top).exp());
                if self.joint {
                    self.mul_fix(gi, k, ks, &pow, y);
                }
            }
            return (out, off, vec![], tl);
        }
        let full = (1 << k) - 1;
        let mut ln: Vec<[Vec<f64>; 2]> = vec![[vec![], vec![]]; self.bits.len()];
        // 有來源分數時「都沒突變」的對數似然：[SNV 數][格 × 集合]，每次只算一次
        let mut dim: Vec<Vec<f64>> = vec![vec![]; self.bits.len()];
        let mut off = 0.0;
        let mut out = Vec::with_capacity(self.groups.len());
        for (gi, g) in self.groups.iter().enumerate() {
            let m = g.snv.len();
            if ln[m][0].is_empty() {
                let add = self.eps / (1 << m) as f64;
                ln[m] = [0.0, 1.0 - t.rho].map(|z| share.iter().map(|s| ((s * t.rho + z) * (1.0 - self.eps) + add).ln()).collect());
                dim[m] = self.lam.iter().flat_map(|l| share.iter().map(move |s| ((s * t.rho * l + 1.0 - t.rho) * (1.0 - self.eps) + add).ln())).collect();
            }
            let mut y = vec![0.0; ks.pow(m as u32)];
            if m == 2 {
                // 最常見的情形：直接查四種樣式，不建暫存表
                let mut n = [0.0; 4];
                g.count.iter().for_each(|&(b, x)| n[b] = x);
                let (zero, some) = (&ln[2][1], &ln[2][0]);
                // 有來源分數時，「都沒突變」的 read 改用逐格加總
                let soft: Vec<f64> = if self.lam.is_empty() || n[0] == 0.0 { vec![] } else { self.dimmed(gi, &dim[2], share.len()) };
                let mut top = f64::NEG_INFINITY;
                for (jb, &hb) in has.iter().enumerate() {
                    for (ja, &ha) in has.iter().enumerate() {
                        let a = n[3] * some[ha & hb] + n[1] * some[ha & !hb] + n[2] * some[!ha & hb] + if soft.is_empty() { n[0] * zero[full & !(ha | hb)] } else { soft[full & !(ha | hb)] };
                        y[jb * ks + ja] = a;
                        top = top.max(a);
                    }
                }
                if ks > k {
                    self.tail_fill(g, &mut y, t, &has, &share, some, zero, &tl);
                    top = y.iter().copied().fold(top, f64::max);
                }
                off += top;
                y.iter_mut().for_each(|a| *a = if *a - top < -700.0 { 0.0 } else { (*a - top).exp() });
                if self.joint {
                    self.mul_fix(gi, k, ks, &pow, &mut y);
                }
                out.push(y);
                continue;
            }
            // sets[c]＝符合前幾個 SNV 樣式的細胞集合（c 以 k 為底）；有尾巴時 y 以 2k 為底，要換位置
            let mut v = vec![0.0; k.pow(m as u32)];
            for &(b, n) in &g.count {
                let tab = &ln[m][(b == 0) as usize];
                let mut sets = vec![full];
                for s in 0..m {
                    let one = b >> s & 1 == 1;
                    let mut next = Vec::with_capacity(sets.len() * k);
                    for h in &has {
                        let h = if one { *h } else { full & !h };
                        next.extend(sets.iter().map(|x| x & h));
                    }
                    sets = next;
                }
                if b == 0 && !self.lam.is_empty() {
                    let soft: Vec<f64> = self.dimmed(gi, &dim[m], share.len());
                    v.iter_mut().zip(&sets).for_each(|(a, s)| *a += soft[*s]);
                    continue;
                }
                v.iter_mut().zip(&sets).for_each(|(a, s)| *a += n * tab[*s]);
            }
            if ks > k {
                for (mut c, x) in v.into_iter().enumerate() {
                    let mut z = 0;
                    for s in 0..m {
                        z += c % k * ks.pow(s as u32);
                        c /= k;
                    }
                    y[z] = x;
                }
                self.tail_fill(g, &mut y, t, &has, &share, &ln[m][0], &ln[m][1], &tl);
            } else {
                y = v;
            }
            let top = y.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            off += top;
            y.iter_mut().for_each(|a| *a = if *a == f64::NEG_INFINITY { 0.0 } else { (*a - top).exp() });
            if self.joint {
                self.mul_fix(gi, k, ks, &pow, &mut y);
            }
            out.push(y);
        }
        (out, off, self.columns(t), tl)
    }

    fn plan(&self, k: usize) -> Plan {
        let mut maps = vec![];
        let mut pair = vec![];
        for q in &self.comps {
            pair.push(match (q.snv.len(), q.steps.last().map(|s| s.groups.as_slice())) {
                (2, Some([(g, at)])) if at == &[0, 1] => Some(*g),
                _ => None,
            });
            maps.push(
                q.steps
                    .iter()
                    .map(|st| {
                        st.groups
                            .iter()
                            .map(|(_, at)| {
                                let pw: Vec<usize> = at.iter().map(|&a| k.pow(a as u32)).collect();
                                (0..k.pow(st.n as u32)).map(|s| pw.iter().rev().fold(0, |z, p| z * k + s / p % k) as u32).collect()
                            })
                            .collect()
                    })
                    .collect(),
            );
        }
        Plan { maps, pair }
    }
    /// 每個樣式組在每種標籤組合下的似然（組內 SNV 的標籤是 k 進位的一位）。
    fn factors(&self, t: &Theta) -> Vec<Vec<f64>> {
        self.logs(t, self.joint)
    }
    fn logs(&self, t: &Theta, joint: bool) -> Vec<Vec<f64>> {
        self.logs_of(t, joint, None)
    }
    /// `only`：只算這幾個樣式組，其他的留空。
    fn logs_of(&self, t: &Theta, joint: bool, only: Option<&[usize]>) -> Vec<Vec<f64>> {
        let (k, ks) = (t.pi.len(), Self::states(t));
        let tl = self.tail_lik(t);
        let anc = t.ancestors();
        let has: Vec<usize> = anc.iter().map(|a| a.iter().enumerate().map(|(i, x)| (*x as usize) << i).sum()).collect();
        let share: Vec<f64> = (0..1usize << k).map(|s| (0..k).filter(|i| s >> i & 1 == 1).map(|i| t.pi[i]).sum()).collect();
        let none = self.none(&share, t.rho);
        let mut cache: Vec<Option<Vec<f64>>> = vec![None; 12];
        self.groups
            .iter()
            .enumerate()
            .map(|(gi, g)| {
                if only.is_some_and(|v| !v.contains(&gi)) {
                    return vec![];
                }
                let m = g.snv.len();
                let size = ks.pow(m as u32);
                let lnp = cache[m].get_or_insert_with(|| {
                    let mut p = vec![0.0; size << m];
                    for z in 0..size {
                        let row = &mut p[z << m..(z + 1) << m];
                        row[0] += 1.0 - t.rho;
                        for (cl, share) in t.pi.iter().enumerate() {
                            let (mut y, mut bits) = (z, 0);
                            for s in 0..m {
                                bits |= (anc.get(y % ks).is_some_and(|a| a[cl]) as usize) << s;
                                y /= ks;
                            }
                            row[bits] += share * t.rho;
                        }
                        if self.drop > 0.0 {
                            for s in 0..m {
                                for b in (0..1usize << m).filter(|b| b >> s & 1 == 1) {
                                    row[b ^ (1 << s)] += row[b] * self.drop;
                                    row[b] *= 1.0 - self.drop;
                                }
                            }
                        }
                        for &b in &self.bits[m] {
                            row[b] = (row[b] * (1.0 - self.eps) + self.eps / (1 << m) as f64).ln();
                        }
                    }
                    p
                });
                let add = self.eps / (1 << m) as f64;
                let mut y: Vec<f64> = (0..size)
                    .map(|z| {
                        let each = g.count.iter().map(|&(b, n)| if b == 0 && !self.lam.is_empty() { self.blank(gi, m, ((lnp[z << m].exp() - add) / (1.0 - self.eps) - 1.0 + t.rho).max(0.0) / t.rho, t.rho) } else { n * lnp[(z << m) + b] });
                        each.sum::<f64>()
                    })
                    .collect();
                if ks > k {
                    (0..size).filter(|z| (0..m).any(|s| z / ks.pow(s as u32) % ks >= k)).for_each(|z| y[z] = self.tail_entry(g, z, t, &has, &tl));
                }
                if joint {
                    self.add_fix(gi, ks, &has, &none, &mut y);
                }
                y
            })
            .collect()
    }

    /// 一組相連 SNV 的對數似然；`keep` 給標籤時，回傳該組標籤（加上權重）的對數似然。
    fn comp(&self, q: &Comp, t: &Theta, c: &[f64], f: &[Vec<f64>], keep: Option<&[usize]>) -> f64 {
        let w0 = self.share(t, c);
        let cols = self.columns(t);
        let (tl, nc) = (self.tail_lik(t), t.pi.len());
        let k = Self::states(t);
        let mut v = vec![1.0f64];
        let mut log = 0.0;
        for (step, &i) in q.steps.iter().zip(&q.snv) {
            let old = v.len();
            let mut x = vec![0.0; old * k];
            for j in 0..k {
                if keep.is_some_and(|z| z[i] != j) {
                    continue;
                }
                let e = w0[j.min(nc)] * if j < nc { self.look(&cols, i, j, c[j]) } else { tl[(j - nc) * self.len() + i] };
                for o in 0..old {
                    x[j * old + o] = v[o] * e;
                }
            }
            if !step.groups.is_empty() {
                let mut l = vec![0.0; x.len()];
                for (g, at) in &step.groups {
                    let pw: Vec<usize> = at.iter().map(|&a| k.pow(a as u32)).collect();
                    for (s, y) in l.iter_mut().enumerate() {
                        let mut z = 0;
                        for p in pw.iter().rev() {
                            z = z * k + s / p % k;
                        }
                        *y += f[*g][z];
                    }
                }
                let top = l.iter().zip(&x).filter(|y| *y.1 > 0.0).map(|y| *y.0).fold(f64::NEG_INFINITY, f64::max);
                if top == f64::NEG_INFINITY {
                    return -1e9;
                }
                log += top;
                // 機率已經是 0 的狀態不能再乘（0 × 無限大會變成無效數字）
                x.iter_mut().zip(&l).filter(|z| *z.0 > 0.0).for_each(|(a, b)| *a *= (b - top).exp());
            }
            for &d in &step.drop {
                let p = k.pow(d as u32);
                let mut y = vec![0.0; x.len() / k];
                for (s, a) in x.iter().enumerate() {
                    y[s / (p * k) * p + s % p] += a;
                }
                x = y;
            }
            let s: f64 = x.iter().sum();
            if s <= 0.0 {
                return -1e9;
            }
            log += s.ln();
            x.iter_mut().for_each(|a| *a /= s);
            v = x;
            debug_assert!(v.len() <= k.pow(step.n as u32));
        }
        log + v.iter().sum::<f64>().ln()
    }

    /// 最可能的標籤：單獨的 SNV 直接取最大；相連的逐個改到不再變好。
    /// 每個 SNV 最可能的群；有尾巴時，等於群數的編號代表尾巴。
    pub fn labels(&self, t: &Theta) -> Vec<usize> {
        let (nc, k) = (t.pi.len(), Self::states(t));
        let c = t.vaf();
        // 起點用全部讀數：read 全都跨多個 SNV 時，單獨的讀數是空的，會從最小的群起步而卡住
        let full = self.pre.as_deref().unwrap_or(self);
        let w0 = self.share(t, &c);
        let cols = full.columns(t);
        let tl = full.tail_lik(t);
        let like = |i: usize, j: usize| w0[j.min(nc)] * if j < nc { full.look(&cols, i, j, c[j]) } else { tl[(j - nc) * self.len() + i] };
        let best = |i: usize| (0..k).max_by(|&a, &b| like(i, a).total_cmp(&like(i, b))).unwrap();
        let mut z: Vec<usize> = (0..self.len()).map(best).collect();
        let f = self.factors(t);
        for q in &self.comps {
            let mut now = self.comp(q, t, &c, &f, Some(&z));
            for _ in 0..10 {
                let mut moved = false;
                for &i in &q.snv {
                    let was = z[i];
                    let mut top = (now, was);
                    for j in 0..k {
                        z[i] = j;
                        let l = self.comp(q, t, &c, &f, Some(&z));
                        if l > top.0 + 1e-9 {
                            top = (l, j);
                        }
                    }
                    z[i] = top.1;
                    now = top.0;
                    moved |= top.1 != was;
                }
                if !moved {
                    break;
                }
            }
        }
        z.into_iter().map(|x| x.min(nc)).collect()
    }
}

/// 每個樣式組在每種標籤組合下的似然（除以最大值），與最大值的對數和。
/// (每個樣式組的似然, 最大值的對數和, 有來源分數時每群 × 每個 SNV 的似然)
/// 最後一項：有中性尾巴時，每個 SNV 屬於尾巴的似然
pub type Tables = (Vec<Vec<f64>>, f64, Vec<f64>, Vec<f64>);

/// 狀態索引 → 樣式組標籤索引，依群數事先算好。
struct Plan {
    maps: Vec<Vec<Vec<Vec<u32>>>>,
    /// 只有 2 個 SNV、1 組 read 的連通塊：那一組的編號
    pair: Vec<Option<usize>>,
}

impl Comp {
    /// 用到的樣式組編號
    fn groups(&self) -> Vec<usize> {
        self.steps.iter().flat_map(|s| s.groups.iter().map(|g| g.0)).collect()
    }
}

fn grid(c: f64) -> usize {
    ((c * GRID as f64).round() as usize).clamp(1, GRID)
}

/// 同時要追蹤的 SNV 最多幾個。超過時精確加總的組合數（群數的這個次方）會爆掉。
pub const FRONT: usize = 5;

/// 拆掉一些連結，讓每一步同時追蹤的 SNV ≤ `max`：每次在超過的那一步，拿掉跨過它、read 最少的那一組。回傳 (留下, 拆掉)。
fn thin(mut groups: Vec<Group>, order: &[usize], max: usize) -> (Vec<Group>, Vec<Group>) {
    let mut rank = vec![0; order.len()];
    order.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
    let size = |g: &Group| g.count.iter().map(|x| x.1).sum::<f64>();
    let ends = |g: &Group| (g.snv.iter().map(|&i| rank[i]).min().unwrap(), g.snv.iter().map(|&i| rank[i]).max().unwrap());
    let mut out = vec![];
    loop {
        // 每個 SNV 最後一次被用到的位置；第 t 步作用中＝位置 ≤ t 而且還會用到（或就是 t）
        let mut end: HashMap<usize, usize> = HashMap::new();
        for g in &groups {
            let e = ends(g).1;
            g.snv.iter().for_each(|&i| {
                let x = end.entry(rank[i]).or_insert(e);
                *x = (*x).max(e);
            });
        }
        let mut diff = vec![0i64; order.len() + 1];
        for (s, e) in &end {
            diff[*s] += 1;
            diff[*e + 1] -= 1;
        }
        let mut n = 0;
        let over = diff.iter().position(|d| {
            n += d;
            n > max as i64
        });
        let Some(t) = over else { return (groups, out) };
        let cross: Vec<usize> = (0..groups.len()).filter(|&i| ends(&groups[i]).0 <= t && t <= ends(&groups[i]).1).collect();
        let x = cross.into_iter().min_by(|&a, &b| size(&groups[a]).total_cmp(&size(&groups[b])).then(b.cmp(&a))).unwrap();
        out.push(groups.remove(x));
    }
}

/// 用 read 樣式組把 SNV 連成組；回傳各組與沒有相連的 SNV。
fn link(m: usize, groups: &[Group], order: &[usize]) -> (Vec<Comp>, Vec<usize>) {
    let mut up: Vec<usize> = (0..m).collect();
    fn find(up: &mut [usize], mut x: usize) -> usize {
        while up[x] != x {
            up[x] = up[up[x]];
            x = up[x];
        }
        x
    }
    let mut linked = vec![false; m];
    for g in groups {
        for w in g.snv.windows(2) {
            let (a, b) = (find(&mut up, w[0]), find(&mut up, w[1]));
            up[a] = b;
        }
        g.snv.iter().for_each(|&i| linked[i] = true);
    }
    let mut rank = vec![0; m];
    order.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
    let mut by: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &i in order {
        if linked[i] {
            by.entry(find(&mut up, i)).or_default().push(i);
        }
    }
    let mut of: HashMap<usize, Vec<usize>> = HashMap::new();
    for (x, g) in groups.iter().enumerate() {
        of.entry(find(&mut up, g.snv[0])).or_default().push(x);
    }
    let comps = by
        .into_iter()
        .map(|(root, snv)| {
            let at: HashMap<usize, usize> = snv.iter().enumerate().map(|(t, &i)| (i, t)).collect();
            let mine = &of[&root];
            let last = |x: usize| groups[x].snv.iter().map(|i| at[i]).max().unwrap();
            // 每個 SNV 最後一次被用到是哪一步
            let mut end: Vec<usize> = (0..snv.len()).collect();
            for &x in mine {
                for i in &groups[x].snv {
                    end[at[i]] = end[at[i]].max(last(x));
                }
            }
            let mut active: Vec<usize> = vec![];
            let steps = (0..snv.len())
                .map(|t| {
                    active.push(t);
                    let n = active.len();
                    let gs = mine.iter().filter(|&&x| last(x) == t).map(|&x| (x, groups[x].snv.iter().map(|i| active.iter().position(|a| *a == at[i]).unwrap()).collect())).collect();
                    let drop: Vec<usize> = (0..n).rev().filter(|&p| end[active[p]] <= t).collect();
                    drop.iter().for_each(|&p| {
                        active.remove(p);
                    });
                    StepC { n, groups: gs, drop }
                })
                .collect();
            Comp { snv, steps }
        })
        .collect();
    (comps, (0..m).filter(|&i| !linked[i]).collect())
}

/// 參數。第 0 群是主幹（CCF 1）。
#[derive(Clone, Debug)]
pub struct Theta {
    /// 每個 clone 的細胞比例（加總 1，只算腫瘤細胞）
    pub pi: Vec<f64>,
    /// 每群的 SNV 比例（加總 1）
    pub w: Vec<f64>,
    /// 親代；主幹是 usize::MAX
    pub par: Vec<usize>,
    /// 腫瘤純度
    pub rho: f64,
}
pub const ROOT: usize = usize::MAX;

impl Theta {
    /// anc[x][k]：k 這個 clone 的細胞帶有第 x 群的 SNV。
    pub fn ancestors(&self) -> Vec<Vec<bool>> {
        let n = self.pi.len();
        let mut a = vec![vec![false; n]; n];
        for k in 0..n {
            let mut x = k;
            while x != ROOT {
                a[x][k] = true;
                x = self.par[x];
            }
        }
        a
    }
    /// 每群在自己 HP 上的期望突變比例
    pub fn vaf(&self) -> Vec<f64> {
        self.ccf().iter().map(|c| c * self.rho).collect()
    }
    pub fn ccf(&self) -> Vec<f64> {
        let n = self.pi.len();
        let mut c = vec![0.0; n];
        for k in 0..n {
            let mut x = k;
            while x != ROOT {
                c[x] += self.pi[k];
                x = self.par[x];
            }
        }
        c
    }
    /// 只留 `keep` 為真的群（主幹一定留）：拿掉的群，細胞算給最近的留下來的祖先，SNV 比例重新正規化。
    pub fn reduce(&self, keep: &[bool]) -> Theta {
        let id: Vec<usize> = (0..self.pi.len()).filter(|&j| j == 0 || keep[j]).collect();
        let up = |mut x: usize| {
            while !id.contains(&x) {
                x = self.par[x];
            }
            id.iter().position(|y| *y == x).unwrap()
        };
        let mut pi = vec![0.0; id.len()];
        for (j, p) in self.pi.iter().enumerate() {
            pi[up(j)] += p;
        }
        let extra = &self.w[self.pi.len()..];
        let s: f64 = id.iter().map(|&j| self.w[j]).sum::<f64>() + extra.iter().sum::<f64>();
        Theta { pi, w: id.iter().map(|&j| self.w[j] / s).chain(extra.iter().map(|x| x / s)).collect(), par: id.iter().map(|&j| if j == 0 { ROOT } else { up(self.par[j]) }).collect(), rho: self.rho }
    }
    /// 有根、不看標籤的樹形。
    pub fn shape(&self) -> String {
        let p: Parents = self.par.iter().enumerate().map(|(k, &p)| (k.to_string(), if p == ROOT { "root".into() } else { p.to_string() })).collect();
        shape(&p)
    }
}

/// 讀一棵樹的輸入（data_hp.tsv、reads.tsv、pos.tsv，有 short.tsv 且 `short` 為真時也讀）。不讀任何真值檔。
/// `singles`＝不用「一條 read 蓋到多個 SNV」的樣式，每個 SNV 只看自己的讀數（消融用）。
pub fn load(d: &str, short: bool, eps: f64, singles: bool) -> Res<Data> {
    let path = d;
    let t = table(&format!("{d}/data_hp.tsv"))?;
    let num = |r: &Rec, c: &str| -> usize { r[c].parse::<f64>().unwrap() as usize };
    let mut names = vec![];
    let mut own = vec![];
    for r in &t {
        let h = match r["snv_hp"].as_str() {
            "HP1" => (num(r, "alt_hp1"), num(r, "alt_hp1") + num(r, "ref_hp1")),
            "HP2" => (num(r, "alt_hp2"), num(r, "alt_hp2") + num(r, "ref_hp2")),
            _ => (0, 0),
        };
        if h.0 > 0 {
            names.push(r["mutation_id"].clone());
            own.push(h);
        }
    }
    let at: HashMap<&str, usize> = names.iter().enumerate().map(|(i, m)| (m.as_str(), i)).collect();
    let purity: f64 = t.first().ok_or("no SNV")?["tumour_content"].parse().map_err(|e| format!("{e}"))?;
    let mut pos: HashMap<usize, (String, u64)> = HashMap::new();
    for r in table(&format!("{d}/pos.tsv"))? {
        if let Some(&i) = at.get(r["mutation_id"].as_str()) {
            pos.insert(i, (r["chr"].clone(), r["pos"].parse().unwrap()));
        }
    }
    let mut order: Vec<usize> = (0..names.len()).collect();
    order.sort_by(|a, b| pos[a].cmp(&pos[b]));
    let mut rank = vec![0; names.len()];
    order.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
    let mut by: BTreeMap<Vec<usize>, BTreeMap<usize, f64>> = BTreeMap::new();
    // read 來源的分類分數（選用）：source.tsv＝每個 SNV 沒突變的 read 在各格的數目，reads.tsv 的 bin 欄＝這條 read 的格子，bins.tsv＝各格的機率
    let lam: Vec<f64> = table(&format!("{d}/bins.tsv")).map(|t| t.iter().map(|r| r["tumour"].parse::<f64>().unwrap() / r["normal"].parse::<f64>().unwrap()).collect()).unwrap_or_default();
    let mut plain = vec![vec![0.0; lam.len()]; names.len()];
    if !lam.is_empty() {
        for r in table(&format!("{d}/source.tsv"))? {
            if let Some(&i) = at.get(r["mutation_id"].as_str()) {
                plain[i] = (0..lam.len()).map(|b| r[&format!("r{b}")].parse().unwrap()).collect();
            }
        }
    }
    let whole = plain.clone();
    let mut zero_by: HashMap<Vec<usize>, Vec<f64>> = HashMap::new();
    let mut multi = vec![(0, 0); names.len()];
    for r in table(&format!("{d}/reads.tsv"))? {
        let mut v: Vec<(usize, bool)> = r["snvs"].split(',').filter_map(|x| x.split_once(':')).filter_map(|(m, a)| at.get(m).map(|&i| (i, a == "1"))).collect();
        if v.len() < 2 || singles {
            continue;
        }
        v.sort_by_key(|x| rank[x.0]);
        for &(i, a) in &v {
            multi[i].0 += a as usize;
            multi[i].1 += 1;
            if !lam.is_empty() && !a {
                plain[i][r["bin"].trim().parse::<usize>().unwrap()] -= 1.0;
            }
        }
        // 很長的 read 切成最多 5 個 SNV 一段，避免組合數爆掉
        for part in v.chunks(5) {
            let bits = part.iter().enumerate().map(|(s, x)| (x.1 as usize) << s).sum();
            *by.entry(part.iter().map(|x| x.0).collect()).or_default().entry(bits).or_default() += 1.0;
            if !lam.is_empty() && bits == 0 {
                zero_by.entry(part.iter().map(|x| x.0).collect()).or_insert_with(|| vec![0.0; lam.len()])[r["bin"].trim().parse::<usize>().unwrap()] += 1.0;
            }
        }
    }
    let groups: Vec<Group> = by.into_iter().map(|(snv, c)| Group { snv, count: c.into_iter().collect() }).collect();
    let (groups, cut) = thin(groups, &order, FRONT);
    let mut split = 0.0;
    for g in &cut {
        for &(b, n) in &g.count {
            split += n;
            // 拆掉的 read 改當成單 SNV 的讀數
            g.snv.iter().enumerate().for_each(|(s, &i)| {
                multi[i].0 -= (b >> s & 1) * n as usize;
                multi[i].1 -= n as usize;
                // 拆回單 SNV 的 read：別的 SNV 有突變就一定是腫瘤（最後一格）；全部沒突變的照原來的格子
                if !lam.is_empty() && b >> s & 1 == 0 {
                    match zero_by.get(&g.snv).filter(|_| b == 0) {
                        Some(z) => plain[i].iter_mut().zip(z).for_each(|(x, y)| *x += y),
                        None => *plain[i].last_mut().unwrap() += n,
                    }
                }
            });
        }
    }
    // 兩段定序：只有第二段的讀數「包含」第一段的 read 時，條件機率才用第一段的深度（found.tsv 要有 included 欄）。
    // 第二段獨立抽時，讀數和第一段無關；留下的是第二段也看得到突變的 SNV，所以照單段處理（用第二段的深度）。
    let first: HashMap<String, usize> = match table(&format!("{d}/found.tsv")) {
        Ok(t) if t.first().is_some_and(|r| r.contains_key("included")) => t.iter().map(|r| (r["mutation_id"].clone(), r["depth"].parse().unwrap())).collect(),
        _ => HashMap::new(),
    };
    let own: Vec<(usize, usize, usize)> = own.iter().zip(&names).map(|(&(a, n), m)| (a, n, first.get(m).copied().unwrap_or(n))).collect();
    let key = own.iter().zip(&multi).map(|(&(a, n, all), &(x, y))| {
        assert!(x <= a && y <= n, "reads.tsv 和 data_hp.tsv 對不上");
        (a - x, n - y, all)
    });
    let key = key.collect();
    let mut sr = vec![(0, 0); names.len()];
    if short {
        for r in table(&format!("{d}/short.tsv"))? {
            if let Some(&i) = at.get(r["mutation_id"].as_str()) {
                sr[i] = (num(&r, "alt"), num(&r, "alt") + num(&r, "ref"));
            }
        }
    }
    let side = table(&format!("{path}/found.tsv")).is_ok_and(|t| t.first().is_some_and(|r| r.contains_key("side")));
    // 有兩條路進清單時（found.tsv 有 side 欄），每個 SNV 的條件不同，不能合併成同一列
    let each = !lam.is_empty() || side;
    let zb: Vec<Vec<f64>> = groups.iter().map(|g| zero_by.get(&g.snv).cloned().unwrap_or_else(|| vec![0.0; lam.len()])).collect();
    let pre = (!groups.is_empty()).then(|| {
        let mut p = Data::build(names.clone(), purity, own.clone(), sr.clone(), vec![], &order, eps, each);
        if !lam.is_empty() {
            p.set_source(lam.clone(), whole, vec![]);
        }
        Box::new(p)
    });
    let mut d = Data::build(names, purity, key, sr, groups, &order, eps, each);
    if !lam.is_empty() {
        d.set_source(lam, plain, zb);
    }
    d.pre = pre;
    // 第二段獨立抽時，「被找到」由第一段決定
    if let Ok(t) = table(&format!("{path}/found.tsv")) {
        if !t.first().is_some_and(|r| r.contains_key("included")) {
            let by: HashMap<&str, usize> = t.iter().map(|r| (r["mutation_id"].as_str(), r["depth"].parse().unwrap())).collect();
            d.found = d.names.iter().map(|m| by.get(m.as_str()).copied().unwrap_or_else(|| panic!("{m} not in found.tsv"))).collect();
            if side {
                let by: HashMap<&str, &Rec> = t.iter().map(|r| (r["mutation_id"].as_str(), r)).collect();
                d.how = d.names.iter().map(|m| by[m.as_str()]).map(|r| (r["depth"].parse().unwrap(), r["first"] == "1", r["side"].parse().unwrap())).collect();
            }
        }
    }
    d.split = split;
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thinning_drops_the_weakest_link() {
        // 0-1-2 全部互連（同時追蹤 3 個），上限 2：拿掉跨過第 2 步、read 最少的 (0,2)
        let g = |v: Vec<usize>, n: f64| Group { snv: v, count: vec![(3, n)] };
        let all = || vec![g(vec![0, 1], 5.0), g(vec![0, 2], 1.0), g(vec![1, 2], 4.0)];
        let (a, b) = thin(all(), &[0, 1, 2], 2);
        assert_eq!((a.len(), b.len()), (2, 1));
        assert_eq!(b[0].snv, vec![0, 2]);
        let (a, b) = thin(all(), &[0, 1, 2], 3);
        assert_eq!((a.len(), b.len()), (3, 0));
    }

    #[test]
    fn at_least_by_hand() {
        // 4 條 read、比例 0.5：至少 1 條 15/16、至少 3 條 5/16
        assert!((at_least(1, 4, 0.5) - 15.0 / 16.0).abs() < 1e-12 && (at_least(3, 4, 0.5) - 5.0 / 16.0).abs() < 1e-12);
        // 設成 1 條時和原本的似然表相同
        let (mut d, old) = (toy(1e-6), toy(1e-6));
        d.set_least(1);
        assert!(d.tab.iter().zip(&old.tab).all(|(a, b)| (a - b).abs() < 1e-7) && (d.base - old.base).abs() < 1e-7);
        // 窮舉：12 條 read 裡至少 n 條有突變的所有讀數，機率加起來是 1
        for n in [1, 3] {
            for c in [0.05, 0.3, 0.9] {
                let s: f64 = (n..=12usize)
                    .map(|a| {
                        let mut d = Data::new(vec!["a".into()], 1.0, vec![(a, 12, 12)], vec![(0, 0)], vec![], &[0], 1e-6);
                        d.set_least(n);
                        let ways: f64 = (0..a).map(|i| (12 - i) as f64 / (a - i) as f64).product();
                        ways * d.fits(0, c) * d.base.exp()
                    })
                    .sum();
                assert!((s - 1.0).abs() < 1e-6, "n {n} c {c}: {s}");
            }
        }
    }
    /// 兩條路進清單：第一段 6 條；第一段找到時第二段有 8 條可用，沒找到時只有 5 條。所有「怎麼進清單 × 讀數」的機率加起來是 1。
    #[test]
    fn two_ways_by_hand() {
        for c in [0.05, 0.3, 0.9] {
            let one = |a: usize, n: usize, first: bool| {
                let mut d = Data::build(vec!["a".into()], 1.0, vec![(a, n, 8)], vec![(0, 0)], vec![], &[0], 1e-6, true);
                d.set_two_ways(3, &[(6, first, 5)]);
                let ways: f64 = (0..a).map(|i| (n - i) as f64 / (a - i) as f64).product();
                ways * d.fits(0, c) * d.base.exp()
            };
            let s = (1..=8).map(|a| one(a, 8, true)).sum::<f64>() + (3..=5).map(|a| one(a, 5, false)).sum::<f64>();
            assert!((s - 1.0).abs() < 1e-6, "c {c}: {s}");
        }
        // 旁邊沒有 read 時，只剩第一段這條路：和「至少 1 條」的原本似然相同
        let k = || Data::build(vec!["a".into()], 1.0, vec![(4, 20, 20)], vec![(0, 0)], vec![], &[0], 1e-6, true);
        let (mut d, old) = (k(), k());
        d.set_two_ways(3, &[(20, true, 0)]);
        for c in [0.1, 0.2, 0.5] {
            assert!((d.fits(0, c) * d.base.exp() / (old.fits(0, c) * old.base.exp()) - 1.0).abs() < 1e-6);
        }
    }
    fn toy(eps: f64) -> Data {
        let g = vec![
            Group { snv: vec![0, 1], count: vec![(3, 2.0), (1, 1.0), (0, 4.0)] },
            Group { snv: vec![1, 2, 3], count: vec![(7, 1.0), (1, 2.0), (0, 1.0)] },
        ];
        let key = vec![(3, 10, 17), (5, 9, 20), (2, 11, 15), (4, 8, 12), (9, 20, 20)];
        Data::new((0..5).map(|i| format!("m{i}")).collect(), 0.8, key, vec![(0, 0), (0, 0), (30, 100), (0, 0), (0, 0)], g, &[0, 1, 2, 3, 4], eps)
    }

    /// 和「把每種標籤組合逐一列出來加總」的定義比對。
    #[test]
    fn likelihood_matches_enumeration() {
        let d = toy(1e-3);
        let t = Theta { pi: vec![0.4, 0.35, 0.25], w: vec![0.5, 0.2, 0.3], par: vec![ROOT, 0, 1], rho: 0.8 };
        let c = t.ccf();
        assert!((c[1] - 0.6).abs() < 1e-12 && (c[2] - 0.25).abs() < 1e-12);
        let ln = |a: usize, n: usize, p: f64| a as f64 * p.ln() + (n - a) as f64 * (1.0 - p).ln();
        let anc = t.ancestors();
        let read = |snv: &[usize], z: &[usize], bits: usize| -> f64 {
            let m = snv.len();
            let mut p = if bits == 0 { 0.2 } else { 0.0 };
            for cl in 0..3 {
                if (0..m).all(|s| anc[z[snv[s]]][cl] == (bits >> s & 1 == 1)) {
                    p += t.pi[cl] * 0.8;
                }
            }
            (p * (1.0 - 1e-3) + 1e-3 / (1 << m) as f64).ln()
        };
        let mut all = 0.0;
        let mut top: (f64, Vec<usize>) = (0.0, vec![]);
        for x in 0..243usize {
            let z = [x % 3, x / 3 % 3, x / 9 % 3, x / 27 % 3, x / 81];
            let mut l = 0.0;
            for i in 0..5 {
                let ((a, n, tot), (sa, sn)) = (d.key[i], d.short[i]);
                let p = c[z[i]] * 0.8;
                l += t.w[z[i]].ln() + ln(a, n, p) - (1.0 - (1.0 - p).powi(tot as i32)).ln();
                if sn > 0 {
                    l += ln(sa, sn, p / 2.0);
                }
            }
            for g in &d.groups {
                l += g.count.iter().map(|&(b, n)| n * read(&g.snv, &z, b)).sum::<f64>();
            }
            all += l.exp();
            if l.exp() > top.0 {
                top = (l.exp(), z.to_vec());
            }
        }
        assert!((d.lnl(&t) + d.base - all.ln()).abs() < 1e-9, "{} {}", d.lnl(&t) + d.base, all.ln());
        assert_eq!(d.labels(&t), top.1);
    }

    #[test]
    fn contradicting_reads_rule_out_one_cluster() {
        // 同一條 read 上一個有突變、一個沒有：兩個 SNV 不能同群
        let g = vec![Group { snv: vec![0, 1], count: vec![(1, 3.0)] }];
        let d = Data::new(vec!["a".into(), "b".into()], 1.0, vec![(5, 9, 12), (5, 9, 12)], vec![(0, 0); 2], g, &[0, 1], 1e-6);
        let z = d.labels(&Theta { pi: vec![0.2, 0.3, 0.5], w: vec![0.1, 0.45, 0.45], par: vec![ROOT, 0, 1], rho: 1.0 });
        assert_ne!(z[0], z[1]);
    }
}

#[cfg(test)]
mod fast_tests {
    use super::*;

    /// 隨機的 read 樣式與參數：快速版要和逐一列舉驗證過的對數版相同。
    #[test]
    fn fast_equals_slow() {
        let mut r = Rng::new(9);
        for round in 0..60 {
            let m = 12;
            let key: Vec<(usize, usize, usize)> = (0..m).map(|_| { let n = 5 + r.below(20); (1 + r.below(n), n, n + r.below(10)) }).collect();
            let mut groups = vec![];
            let mut at = 0;
            while at + 4 < m {
                let n = 2 + r.below(3);
                let big = if round % 3 == 0 { 400.0 } else { 6.0 };
                let mut count: Vec<(usize, f64)> = (0..1usize << n).map(|b| (b, (r.unit() * big).floor())).filter(|x| x.1 > 0.0).collect();
                if count.is_empty() {
                    count.push((0, 1.0));
                }
                groups.push(Group { snv: (at..at + n).collect(), count });
                at += 1 + r.below(3);
            }
            let k = 2 + round % 5;
            let mut d = Data::new((0..m).map(|i| i.to_string()).collect(), 0.7, key, vec![(0, 0); m], groups, &(0..m).collect::<Vec<_>>(), 1e-6);
            d.joint = round % 2 == 1;
            let norm = |v: Vec<f64>| { let s: f64 = v.iter().sum(); v.into_iter().map(|x| x / s).collect::<Vec<_>>() };
            let t = Theta { pi: norm((0..k).map(|_| r.exp()).collect()), w: norm((0..k).map(|_| r.exp()).collect()), par: (0..k).map(|i| if i == 0 { ROOT } else { r.below(i) }).collect(), rho: 0.7 };
            let (a, b) = (d.lnl(&t), d.fast(&t));
            assert!(a.is_finite(), "round {round} {t:?} {:?} {:?}", d.key, d.groups.iter().map(|g| (&g.snv, &g.count)).collect::<Vec<_>>());
            assert!((a - b).abs() < 1e-8 * a.abs().max(1.0), "round {round}: {a} {b}");
        }
    }
}

#[cfg(test)]
mod reduce_tests {
    use super::*;
    #[test]
    fn dropping_a_cluster_keeps_cells_and_tree() {
        // 0 → 1 → 2 → 3；拿掉 1、2：3 接到 0，1、2 的細胞算給 0
        let t = Theta { pi: vec![0.1, 0.2, 0.3, 0.4], w: vec![0.5, 0.1, 0.1, 0.3], par: vec![ROOT, 0, 1, 2], rho: 0.9 };
        let q = t.reduce(&[true, false, false, true]);
        assert_eq!(q.par, vec![ROOT, 0]);
        assert!((q.pi[0] - 0.6).abs() < 1e-12 && (q.pi[1] - 0.4).abs() < 1e-12 && (q.w[1] - 0.375).abs() < 1e-12);
        assert_eq!(t.reduce(&[true; 4]).par, t.par);
    }
}

#[cfg(test)]
mod joint_tests {
    use super::*;

    /// 兩個相連的 SNV：把「兩個都被看到」的所有可能讀數列完，機率總和必須是 1。
    fn total(joint: bool, rho: f64) -> f64 {
        // 3 條同時蓋到兩個、1 條只蓋 a、2 條只蓋 b
        let mut sum = 0.0;
        for x in 0..4usize.pow(3) {
            let p = [x % 4, x / 4 % 4, x / 16];
            for sa in 0..2 {
                for sb in 0..4usize {
                    let nb = sb.count_ones() as usize;
                    let (a, b) = (sa + p.iter().filter(|q| *q & 1 == 1).count(), nb + p.iter().filter(|q| *q & 2 == 2).count());
                    if a == 0 || b == 0 {
                        continue;
                    }
                    let count = (0..4).map(|s| (s, p.iter().filter(|q| **q == s).count() as f64)).filter(|c| c.1 > 0.0).collect();
                    let g = vec![Group { snv: vec![0, 1], count }];
                    let mut d = Data::new(vec!["a".into(), "b".into()], rho, vec![(sa, 1, 4), (nb, 2, 5)], vec![(0, 0); 2], g, &[0, 1], 1e-12);
                    d.joint = joint;
                    let t = Theta { pi: vec![0.85, 0.05, 0.1], w: vec![0.3, 0.5, 0.2], par: vec![ROOT, 0, 0], rho };
                    let (u, v) = (d.lnl(&t), d.fast(&t));
                    assert!((u - v).abs() < 1e-8, "{u} {v}");
                    sum += (u + d.base).exp();
                }
            }
        }
        sum
    }
    #[test]
    fn detected_pairs_sum_to_one() {
        for rho in [0.6, 0.8] {
            let (old, new) = (total(false, rho), total(true, rho));
            println!("rho {rho}: independent {old:.4}, joint {new:.6}");
            assert!((new - 1.0).abs() < 1e-6, "{new}");
            assert!(old > 1.5, "{old}");
        }
    }
}

#[cfg(test)]
mod share_tests {
    use super::*;
    #[test]
    fn small_clones_show_fewer_snvs() {
        // 每個 SNV 都是 2 條 read：CCF 1 一定看到，CCF 0.5 看到的機率 1 − 0.5² = 0.75
        let mut d = Data::new(vec!["a".into(), "b".into()], 1.0, vec![(1, 2, 2), (2, 2, 2)], vec![(0, 0); 2], vec![], &[0, 1], 1e-6);
        let t = Theta { pi: vec![0.5, 0.5], w: vec![0.5, 0.5], par: vec![ROOT, 0], rho: 1.0 };
        assert_eq!(d.share(&t, &[1.0, 0.5])[..2], [0.5, 0.5]);
        d.raw = true;
        let w = d.share(&t, &[1.0, 0.5]);
        assert!((w[0] - 1.0 / 1.75).abs() < 1e-6 && (w[1] - 0.75 / 1.75).abs() < 1e-6, "{w:?}");
    }
}

/// 表格留下指定欄在名單裡的列（標題列一定留）。
pub fn keep(text: &str, col: usize, ok: &dyn Fn(&str) -> bool) -> String {
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        if i == 0 || ok(l.split('\t').nth(col).unwrap_or("").trim()) {
            o += l;
            o.push('\n');
        }
    }
    o
}

/// reads.tsv 逐條 read 去掉不在名單的 SNV；只剩一個的仍算在 data_hp 的讀數裡，不必列。
pub fn trim_reads(text: &str, ok: &dyn Fn(&str) -> bool) -> String {
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        if i == 0 {
            o += &format!("{l}\n");
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        let v: Vec<&str> = f[2].trim().split(',').filter(|x| ok(x.split_once(':').unwrap().0)).collect();
        if v.len() > 1 {
            o += &format!("{}\t{}\t{}\n", f[0], f[1], v.join(","));
        }
    }
    o
}

#[cfg(test)]
mod dropout_tests {
    use super::*;

    #[test]
    fn points_have_the_right_mean_and_spread() {
        let v = dropout_points(0.027, 0.026);
        let m: f64 = v.iter().map(|x| x.0 * x.1).sum();
        let s: f64 = v.iter().map(|x| (x.0 - m).powi(2) * x.1).sum::<f64>().sqrt();
        assert!((m - 0.027).abs() < 0.001 && (s - 0.026).abs() < 0.001, "{m} {s}");
        // 3 個位點各 20 條，少 0、2、4 條：平均 0.1；超出二項的變異 = [(4+0+4) − 3×20×0.09] / (3×20×19) = 2.6 / 1140
        let (m, s) = dropout_from(&[(20, 20), (18, 20), (16, 20), (3, 20)]);
        assert!((m - 0.1).abs() < 1e-12 && (s * s - 2.6 / 1140.0).abs() < 1e-9, "{m} {s}");
    }

    /// 單一 SNV（5 條 read）與相連的一對（3 條）：所有看得到的讀數機率總和仍是 1。
    #[test]
    fn probabilities_still_sum_to_one() {
        let t = Theta { pi: vec![0.7, 0.3], w: vec![0.6, 0.4], par: vec![ROOT, 0], rho: 1.0 - 1e-9 };
        let mut sum = 0.0;
        for a in 1..=5usize {
            let mut d = Data::new(vec!["a".into()], 1.0, vec![(a, 5, 5)], vec![(0, 0)], vec![], &[0], 1e-12);
            d.set_dropout(0.05, 0.04);
            let ways = (0..a).fold(1.0, |x, i| x * (5 - i) as f64 / (i + 1) as f64);
            sum += ways * (d.lnl(&t) + d.base).exp();
        }
        assert!((sum - 1.0).abs() < 1e-6, "{sum}");
        // 相連的一對：不看「被看到」的條件時，每條 read 的四種樣式機率總和是 1
        let g = vec![Group { snv: vec![0, 1], count: (0..4).map(|b| (b, 1.0)).collect() }];
        let mut d = Data::new(vec!["a".into(), "b".into()], 1.0, vec![(1, 1, 5), (1, 1, 5)], vec![(0, 0); 2], g, &[0, 1], 1e-12);
        d.set_dropout(0.05, 0.04);
        assert!((d.lnl(&t) - d.fast(&t)).abs() < 1e-8);
        // 兩個都是主幹（標籤 0,0）：11、10、01、00 = 0.95²、0.95×0.05、…、0.05²
        let f = d.logs(&t, false)[0][0];
        assert!((f - (0.95f64.powi(4) * 0.05f64.powi(4)).ln()).abs() < 1e-6, "{f}");
    }
}

#[cfg(test)]
mod one_read_tests {
    use super::*;

    /// 每個 SNV 只有 1 條 read、而且都在同一條上（樣式全是突變）；兄弟 clone 時只有讀錯能解釋。
    /// 給定「都被看到」後唯一可能的觀測就是它自己，機率要是 1（對數 0），不能是無限大或 NaN。
    #[test]
    fn one_shared_read_in_sibling_clones_stays_finite() {
        let t = Theta { pi: vec![0.4, 0.3, 0.3], w: vec![0.4, 0.3, 0.3], par: vec![ROOT, 0, 0], rho: 1.0 - 1e-9 };
        for m in [2usize, 3, 4] {
            let g = vec![Group { snv: (0..m).collect(), count: vec![((1 << m) - 1, 1.0)] }];
            let names = (0..m).map(|i| i.to_string()).collect();
            let mut d = Data::new(names, 1.0, vec![(0, 0, 1); m], vec![(0, 0); m], g, &(0..m).collect::<Vec<_>>(), 1e-6);
            d.joint = true;
            let (a, b) = (d.lnl(&t), d.fast(&t));
            assert!(a.is_finite() && b.is_finite() && (a - b).abs() < 1e-6, "{m}: {a} {b}");
            if m == 2 {
                assert!((a + d.base).abs() < 0.02, "{}", a + d.base);
            }
        }
    }
}

#[cfg(test)]
mod two_pass_tests {
    use super::*;

    /// 第二段（150 條）和第一段（20 條）獨立時，所有看得到的第二段讀數機率總和。
    fn total(all: usize, ccf: f64) -> f64 {
        let t = Theta { pi: vec![1.0 - ccf, ccf], w: vec![1e-12, 1.0 - 1e-12], par: vec![ROOT, 0], rho: 1.0 - 1e-9 };
        let mut ways = 1.0;
        (1..=150usize)
            .map(|a| {
                ways += ((151 - a) as f64 / a as f64).ln() - if a == 1 { 1.0 } else { 0.0 };
                let d = Data::new(vec!["a".into()], 1.0, vec![(a, 150, all)], vec![(0, 0)], vec![], &[0], 1e-12);
                (ways + d.lnl(&t) + d.base).exp()
            })
            .sum()
    }

    #[test]
    fn an_independent_second_pass_is_conditioned_on_itself() {
        for c in [0.001, 0.0285, 0.3] {
            assert!((total(150, c) - 1.0).abs() < 1e-6, "{c}: {}", total(150, c));
        }
        // 舊做法（除以第一段看得到的機率）：CCF 越小總和越大於 1，等於獎勵 CCF 接近 0 的假群
        assert!(total(20, 0.001) > 6.0 && total(20, 0.3) < 1.01);
    }
}

#[cfg(test)]
mod source_tests {
    use super::*;

    fn data(lam: Option<Vec<f64>>, one: Vec<Vec<f64>>, zb: Vec<Vec<f64>>) -> Data {
        // 三個 SNV：0-1 相連（2 個一組）、0-1-2 相連（3 個一組），另外各有單獨的讀數
        let g = vec![Group { snv: vec![0, 1], count: vec![(0, 6.0), (1, 3.0), (3, 4.0)] }, Group { snv: vec![0, 1, 2], count: vec![(0, 5.0), (5, 2.0), (7, 1.0)] }];
        let mut d = Data::build((0..3).map(|i| i.to_string()).collect(), 0.6, vec![(4, 12, 33), (3, 9, 30), (2, 14, 22)], vec![(0, 0); 3], g, &[0, 1, 2], 1e-9, true);
        d.joint = true;
        if let Some(l) = lam {
            d.set_source(l, one, zb);
        }
        d
    }
    fn theta() -> Theta {
        Theta { pi: vec![0.2, 0.5, 0.3], w: vec![0.5, 0.3, 0.2], par: vec![ROOT, 0, 1], rho: 0.6 }
    }

    /// 分數完全沒有資訊（每格的腫瘤／正常比都是 1）時，答案要和沒有分數相同。
    #[test]
    fn an_uninformative_score_changes_nothing() {
        let one = vec![vec![5.0, 3.0], vec![2.0, 4.0], vec![12.0, 0.0]];
        let zb = vec![vec![4.0, 2.0], vec![0.0, 5.0]];
        let (a, b) = (data(None, vec![], vec![]), data(Some(vec![1.0, 1.0]), one, zb));
        let t = theta();
        assert!((a.lnl(&t) + a.base - b.lnl(&t) - b.base).abs() < 1e-6, "{} {}", a.lnl(&t) + a.base, b.lnl(&t) + b.base);
        assert_eq!(a.labels(&t), b.labels(&t));
    }

    #[test]
    fn fast_equals_slow_with_scores() {
        let one = vec![vec![5.0, 3.0], vec![2.0, 4.0], vec![12.0, 0.0]];
        let zb = vec![vec![4.0, 2.0], vec![0.0, 5.0]];
        let d = data(Some(vec![0.2, 3.5]), one, zb);
        let t = theta();
        assert!((d.lnl(&t) - d.fast(&t)).abs() < 1e-7, "{} {}", d.lnl(&t), d.fast(&t));
    }

    /// 單一 SNV、3 條 read、兩格分數：所有看得到的觀測機率總和是 1。
    #[test]
    fn scored_reads_sum_to_one() {
        let (pt, pn) = ([0.2, 0.8], [0.7, 0.3]);
        let t = Theta { pi: vec![0.6, 0.4], w: vec![0.7, 0.3], par: vec![ROOT, 0], rho: 0.6 };
        let mut sum = 0.0;
        for x in 0..27usize {
            // 每條：0 = 突變（格子加總成 1）、1 = 沒突變第 0 格、2 = 沒突變第 1 格
            let r = [x % 3, x / 3 % 3, x / 9];
            let n = |k: usize| r.iter().filter(|y| **y == k).count();
            if n(0) == 0 {
                continue;
            }
            let mut d = Data::build(vec!["a".into()], 0.6, vec![(n(0), 3, 3)], vec![(0, 0)], vec![], &[0], 1e-12, true);
            d.set_source(vec![pt[0] / pn[0], pt[1] / pn[1]], vec![vec![n(1) as f64, n(2) as f64]], vec![]);
            sum += (d.lnl(&t) + d.base).exp() * pn[0].powi(n(1) as i32) * pn[1].powi(n(2) as i32);
        }
        assert!((sum - 1.0).abs() < 1e-9, "{sum}");
    }
}

#[cfg(test)]
mod tail_tests {
    use super::*;

    fn norm(v: Vec<f64>) -> Vec<f64> {
        let s: f64 = v.iter().sum();
        v.into_iter().map(|x| x / s).collect()
    }

    /// 只有一段定序、單一 SNV：把「≥ 1 條突變」的所有讀數列完，clone 加尾巴的機率總和是 1。
    #[test]
    fn tail_sums_to_one() {
        let t = Theta { pi: vec![0.6, 0.4], w: vec![0.5, 0.2, 0.3], par: vec![ROOT, 0], rho: 0.8 };
        let mut sum = 0.0;
        let mut choose = 1.0;
        for a in 1..=12usize {
            choose *= (13 - a) as f64 / a as f64;
            let mut d = Data::new(vec!["a".into()], 0.8, vec![(a, 12, 12)], vec![(0, 0)], vec![], &[0], 1e-12);
            d.set_tail(1, &[]);
            let l = d.lnl(&t);
            assert!((l - d.fast(&t)).abs() < 1e-9);
            sum += choose * (l + d.base).exp();
        }
        assert!((sum - 1.0).abs() < 1e-6, "{sum}");
    }

    /// 尾巴的比例是 0 時，答案和沒有尾巴一樣。
    #[test]
    fn empty_tail_changes_nothing() {
        let (d0, mut d1) = (data(1), data(1));
        d1.set_tail(3, &[]);
        let t0 = Theta { pi: vec![0.3, 0.3, 0.4], w: vec![0.5, 0.2, 0.3], par: vec![ROOT, 0, 0], rho: 0.7 };
        let t1 = Theta { w: vec![0.5, 0.2, 0.3, 0.0], ..t0.clone() };
        assert!((d0.fast(&t0) - d1.fast(&t1)).abs() < 1e-8);
        assert!((d0.lnl(&t0) - d1.lnl(&t1)).abs() < 1e-8);
    }

    fn data(seed: u64) -> Data {
        let mut r = Rng::new(seed);
        let m = 12;
        let key: Vec<(usize, usize, usize)> = (0..m).map(|_| { let n = 5 + r.below(20); (1 + r.below(n), n, n + r.below(10)) }).collect();
        let (mut groups, mut at) = (vec![], 0);
        while at + 4 < m {
            let n = 2 + r.below(3);
            let mut count: Vec<(usize, f64)> = (0..1usize << n).map(|b| (b, (r.unit() * 6.0).floor())).filter(|x| x.1 > 0.0).collect();
            if count.is_empty() {
                count.push((0, 1.0));
            }
            groups.push(Group { snv: (at..at + n).collect(), count });
            at += 1 + r.below(3);
        }
        let mut whole = key.clone();
        for g in &groups {
            for (s, &i) in g.snv.iter().enumerate() {
                for &(b, n) in &g.count {
                    whole[i].0 += n as usize * (b >> s & 1);
                    whole[i].1 += n as usize;
                }
            }
        }
        let names: Vec<String> = (0..m).map(|i| i.to_string()).collect();
        let order: Vec<usize> = (0..m).collect();
        let mut d = Data::new(names.clone(), 0.7, key, vec![(0, 0); m], groups, &order, 1e-6);
        d.joint = seed % 2 == 1;
        d.pre = Some(Box::new(Data::new(names, 0.7, whole, vec![(0, 0); m], vec![], &order, 1e-6)));
        d
    }

    /// 相連 read 決定尾巴在哪個 clone 裡：尾巴突變只和 clone 1 的突變同時出現時，「在 clone 1 裡」要比「在 clone 2 裡」可能，
    /// 而且整體似然要比把它當成無關的 SNV 高。
    #[test]
    fn linked_reads_place_the_tail() {
        // SNV 0：在 clone 1（CCF 0.5）；SNV 1：尾巴，只在帶 SNV 0 的 read 上出現
        let t = Theta { pi: vec![0.2, 0.5, 0.3], w: vec![0.4, 0.2, 0.2, 0.2], par: vec![ROOT, 0, 0], rho: 1.0 };
        let run = |count: Vec<(usize, f64)>| {
            let whole: Vec<(usize, usize, usize)> = (0..2).map(|s| count.iter().fold((0, 0, 0), |a, (b, n)| (a.0 + *n as usize * (b >> s & 1), a.1 + *n as usize, a.2 + *n as usize))).collect();
            let names = vec!["a".to_string(), "b".into()];
            let mut d = Data::new(names.clone(), 1.0, vec![(0, 0, whole[0].1), (0, 0, whole[1].1)], vec![(0, 0); 2], vec![Group { snv: vec![0, 1], count }], &[0, 1], 1e-6);
            d.pre = Some(Box::new(Data::new(names, 1.0, whole, vec![(0, 0); 2], vec![], &[0, 1], 1e-6)));
            d.set_tail(1, &[]);
            d
        };
        // 樣式：第 0 位 = SNV 0，第 1 位 = SNV 1
        let with = run(vec![(0, 50.0), (1, 38.0), (3, 12.0)]);
        let apart = run(vec![(0, 38.0), (1, 50.0), (2, 12.0)]);
        let raw = with.logs(&t, false);
        let has = [7usize, 2, 4];
        let tl = with.tail_lik(&t);
        // 狀態＝a ＋ 6 × b；b 在 clone 1 裡的尾巴＝3 + 1，在 clone 2 裡＝3 + 2
        assert_eq!(raw[0][1 + 6 * 4], with.tail_entry(&with.groups[0], 1 + 6 * 4, &t, &has, &tl));
        assert!(raw[0][1 + 6 * 4] > raw[0][1 + 6 * 5] + 100.0);
        // 手算：都沒有 0.5、只有 a 0.5 − 0.12、兩個都有 0.12
        let want = 50.0 * 0.5f64.ln() + 38.0 * 0.38f64.ln() + 12.0 * 0.12f64.ln();
        assert!((raw[0][1 + 6 * 4] - want).abs() < 1e-3, "{} {want}", raw[0][1 + 6 * 4]);
        let raw = apart.logs(&t, false);
        assert!(raw[0][1 + 6 * 5] > raw[0][1 + 6 * 4] + 100.0);
        assert!((with.lnl(&t) - with.fast(&t)).abs() < 1e-7);
        assert_eq!(with.labels(&t), vec![1, 3]);
    }

    /// 快版和逐項版在有尾巴時相同（含多 SNV 樣式、漏讀率）。
    #[test]
    fn fast_equals_slow_with_tail() {
        let mut r = Rng::new(4);
        for round in 0..60 {
            let k = 1 + round % 5;
            let mut d = data(round as u64);
            if round % 4 == 3 {
                d.set_dropout(0.05, 0.02);
            }
            let first: Vec<usize> = if round % 3 == 0 { vec![] } else { (0..d.len()).map(|_| 10 + r.below(20)).collect() };
            d.set_tail(3, &first);
            let t = Theta { pi: norm((0..k).map(|_| r.exp()).collect()), w: norm((0..k + 1).map(|_| r.exp()).collect()), par: (0..k).map(|i| if i == 0 { ROOT } else { r.below(i) }).collect(), rho: 0.7 };
            let (a, b) = (d.lnl(&t), d.fast(&t));
            assert!(a.is_finite() && (a - b).abs() < 1e-8 * a.abs().max(1.0), "round {round} k {k}: {a} {b}");
            assert!(d.labels(&t).iter().all(|z| *z <= k));
        }
    }
}
