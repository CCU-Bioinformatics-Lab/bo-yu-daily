//! 評估資料的定義：`<基礎組>[.<改法>]…`，例如 `dev`、`dev.r1`、`dev.d160.l100`。
//! 基礎組決定樹的 seed；每棵樹的參數由 seed 決定。改法只換 read（樹不變），除非註明。
use crate::*;

pub const DATA: &str = "/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224";

/// 評估一律用帶 `.pe4` 的組：給方法的 purity ＝真值＋標準差 0.04 的誤差，因為真實樣本的 purity 不會完全準。
/// 新方法把 purity 當未知數、用同一個標準差積分。
pub const PURITY_SD: f64 = 0.04;

#[derive(Clone, Debug, PartialEq)]
pub struct Spec {
    pub clones: usize,
    pub snvs: usize,
    pub purity: f64,
    pub alpha: f64,
    pub depth: usize,
    pub read_kb: usize,
    pub per_mb: f64,
    /// 第幾次重抽 read
    pub redraw: u64,
    /// 同樣本 short read 的深度（0 = 沒有）
    pub short: usize,
    /// 給方法的 purity 加上這個標準差的誤差（模擬本身不變；0 = 沒有）
    pub purity_error: f64,
    /// 只收任兩個 clone 的 CCF 差 ≥ 這個值的樹
    pub min_gap: f64,
}

/// 基礎組：第一個 seed 與棵數。
pub fn base(name: &str) -> (u64, usize) {
    match name {
        "pilot" => (50001, 30),
        "dev" => (51001, 300),
        "hold1" => (61001, 300),
        "hold2" => (62001, 300),
        "hold3" => (63001, 300),
        x => panic!("unknown base set {x}"),
    }
}

/// 群數 3、4、5 輪流；purity 1／0.6、1000／500 個 SNV、clone 比例 α 1／0.5 各以 60%／40% 抽。
pub fn spec(set: &str, seed: u64) -> Spec {
    let mut r = Rng::new(seed ^ 0xABCD);
    let mut pick = |a: f64, b: f64| if r.unit() < 0.6 { a } else { b };
    let (purity, snvs, alpha) = (pick(1.0, 0.6), pick(1000.0, 500.0) as usize, pick(1.0, 0.5));
    let mut s = Spec { clones: 3 + (seed % 3) as usize, snvs, purity, alpha, depth: 40, read_kb: 20, per_mb: 5.0, redraw: 0, short: 0, purity_error: 0.0, min_gap: 0.0 };
    for m in set.split('.').skip(1) {
        let i = m.find(|c: char| c.is_ascii_digit()).unwrap_or(m.len());
        let v: f64 = m[i..].parse().unwrap_or(0.0);
        match &m[..i] {
            "d" => s.depth = v as usize,
            "l" => s.read_kb = v as usize,
            "r" => s.redraw = v as u64,
            "sr" => s.short = v as usize,
            "purity" => s.purity = v / 100.0,
            "pe" => s.purity_error = v / 100.0,
            // 以下會換掉樹
            "k" => s.clones = v as usize,
            "snv" => s.snvs = v as usize,
            "gap" => s.min_gap = v / 100.0,
            "mb" => s.per_mb = v,
            x => panic!("unknown change {x} in {set}"),
        }
    }
    s
}

/// 樹、CCF、SNV 歸屬由 `seed` 決定；read 由 read seed 決定。
pub fn command(s: &Spec, seed: u64, out: &str) -> Vec<String> {
    let read_seed = 9_000_000 + seed + 1_000_000 * s.redraw;
    format!(
        "--n-clones {} --n-snv {} --seed {seed} --read-seed {read_seed} --coverage {} --min-tumour-purity {p} --max-tumour-purity {p} --clone-alpha {} --read-length {} --snvs-per-mb {} --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {out}",
        s.clones, s.snvs, s.depth, s.alpha, s.read_kb * 1000, s.per_mb, p = s.purity
    )
    .split(' ')
    .map(String::from)
    .collect()
}

/// `<set>/list.tsv` 的 seed。
pub fn seeds(set: &str) -> Res<Vec<u64>> {
    Ok(table(&format!("{DATA}/{set}/list.tsv"))?.iter().map(|r| r["seed"].parse().unwrap()).collect())
}

pub fn dir(set: &str, seed: u64) -> String {
    format!("{DATA}/{set}/s{seed}")
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn changes_keep_the_tree() {
        let (a, b) = (spec("dev", 51001), spec("dev.d160.l100.r2.sr300", 51001));
        assert_eq!((b.depth, b.read_kb, b.redraw, b.short), (160, 100, 2, 300));
        assert_eq!((a.clones, a.snvs, a.purity, a.alpha), (b.clones, b.snvs, b.purity, b.alpha));
        assert_eq!(spec("dev.k3", 51001).clones, 3);
        assert_eq!(spec("dev.gap10", 51001).min_gap, 0.1);
        let n: Vec<usize> = (51001..51301).map(|s| spec("dev", s).clones).collect();
        assert_eq!([3, 4, 5].map(|k| n.iter().filter(|x| **x == k).count()), [100, 100, 100]);
    }
}
