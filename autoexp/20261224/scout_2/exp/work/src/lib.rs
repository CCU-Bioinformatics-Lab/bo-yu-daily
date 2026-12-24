use std::collections::HashMap;
pub struct Tsv { pub h: HashMap<String, usize>, pub r: Vec<Vec<String>> }
pub fn tsv(p: &str) -> Tsv {
    let s = std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let mut it = s.lines();
    let h = it.next().unwrap().split('\t').enumerate().map(|(i, x)| (x.to_string(), i)).collect();
    Tsv { h, r: it.map(|l| l.split('\t').map(str::to_string).collect()).collect() }
}
impl Tsv {
    pub fn c(&self, n: &str) -> usize { *self.h.get(n).unwrap_or_else(|| panic!("no column {n}")) }
}
pub fn ranks(x: &[f64]) -> Vec<f64> {
    let mut o: Vec<usize> = (0..x.len()).collect();
    o.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let mut r = vec![0.0; x.len()];
    let mut i = 0;
    while i < o.len() {
        let mut j = i;
        while j + 1 < o.len() && x[o[j + 1]] == x[o[i]] { j += 1; }
        for k in i..=j { r[o[k]] = (i + j) as f64 / 2.0 + 1.0; }
        i = j + 1;
    }
    r
}
pub fn spearman(a: &[f64], b: &[f64]) -> f64 {
    let (a, b) = (ranks(a), ranks(b));
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut s, mut x, mut y) = (0.0, 0.0, 0.0);
    for (p, q) in a.iter().zip(&b) { s += (p - ma) * (q - mb); x += (p - ma).powi(2); y += (q - mb).powi(2); }
    s / (x * y).sqrt()
}
pub fn quant(x: &mut [f64], p: f64) -> f64 {
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pos = p * (x.len() - 1) as f64;
    let l = pos as usize;
    let h = (l + 1).min(x.len() - 1);
    x[l] + (x[h] - x[l]) * (pos - l as f64)
}
pub struct Rng(pub u64);
impl Rng {
    pub fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn binom(&mut self, n: u32, p: f64) -> u32 { (0..n).filter(|_| self.u() < p).count() as u32 }
}
/// P(X >= k), X ~ Binomial(n, p)
pub fn tail(k: u64, n: u64, p: f64) -> f64 {
    let mut t = (1.0 - p).powi(n as i32); let mut c = 0.0;
    for i in 0..k { c += t; t *= (n - i) as f64 / (i + 1) as f64 * p / (1.0 - p); }
    1.0 - c
}
