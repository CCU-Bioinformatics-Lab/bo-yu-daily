//! stat ci <對的> <總數> [<對的> <總數> …]：比例與 95% 信賴區間（Wilson）。
//! stat both <A 原樹> <A 雙胞胎> <B 原樹> <B 雙胞胎>：兩個做法在「原樹和雙胞胎都對」上的配對比較（輸入是 score 寫的結果表）。
use std::collections::BTreeMap;

fn wilson(k: f64, n: f64) -> (f64, f64) {
    let (z, p) = (1.959964f64, k / n);
    let (c, h) = (p + z * z / (2.0 * n), z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt());
    ((c - h) / (1.0 + z * z / n), (c + h) / (1.0 + z * z / n))
}

/// 雙尾符號檢定。
fn sign(a: usize, b: usize) -> f64 {
    let n = a + b;
    let mut c = 0.5f64.powi(n as i32);
    let mut s = 0.0;
    for i in 0..=a.min(b) {
        s += c;
        c *= (n - i) as f64 / (i + 1) as f64;
    }
    (2.0 * s).min(1.0)
}

fn read(f: &str) -> BTreeMap<String, bool> {
    let t = std::fs::read_to_string(f).unwrap();
    t.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).map(|c| (c[0].to_string(), c[2] == "ok")).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a[0] == "ci" {
        for x in a[1..].chunks(2) {
            let (k, n): (f64, f64) = (x[0].parse().unwrap(), x[1].parse().unwrap());
            let (l, h) = wilson(k, n);
            println!("{k}/{n}\t{:.1}%\t{:.1}-{:.1}%", 100.0 * k / n, 100.0 * l, 100.0 * h);
        }
    } else {
        let t: Vec<_> = a[1..5].iter().map(|f| read(f)).collect();
        let u: Vec<&String> = t[0].keys().filter(|k| t.iter().all(|x| x.contains_key(*k))).collect();
        let both = |i: usize, k: &String| t[i][k] && t[i + 1][k];
        let n = |f: &dyn Fn(&String) -> bool| u.iter().filter(|k| f(k)).count();
        let (x, y) = (n(&|k| both(2, k) && !both(0, k)), n(&|k| both(0, k) && !both(2, k)));
        println!("{} trees; both right {} -> {}, better {x} worse {y}, p {:.3}; sum right {} -> {}", u.len(), n(&|k| both(0, k)), n(&|k| both(2, k)), sign(x, y), n(&|k| t[0][k]) + n(&|k| t[1][k]), n(&|k| t[2][k]) + n(&|k| t[3][k]));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn by_hand() {
        let (l, h) = wilson(5.0, 10.0);
        assert!((l - 0.2366).abs() < 1e-3 && (h - 0.7634).abs() < 1e-3);
        assert!((sign(0, 5) - 0.0625).abs() < 1e-12 && (sign(3, 3) - 1.0).abs() < 1e-12 && (sign(1, 7) - 18.0 / 256.0).abs() < 1e-12);
    }
}
