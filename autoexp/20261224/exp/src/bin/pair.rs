//! pair <trace A> <trace B> …：兩兩（A 對其餘）用同名的單位做配對比較。兩份的資料組名稱可以不同（例如加了 read 來源分數的同一批樹）。
//! 第一個參數是 `--skip <trace>` 時，先拿掉那份裡出現過的單位（確認測試只用沒看過的樹）。
use std::collections::BTreeMap;

fn read(p: &str) -> BTreeMap<String, bool> {
    let s = std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let mut l = s.lines();
    let h: Vec<&str> = l.next().unwrap().split('\t').collect();
    let (u, o) = (h.iter().position(|x| *x == "unit").unwrap(), h.iter().position(|x| *x == "outcome").unwrap());
    l.map(|x| x.split('\t').collect::<Vec<_>>()).map(|f| (f[u].to_string(), f[o] == "ok")).collect()
}

/// (共同單位, A 對, B 對, 變好, 變壞)
fn compare(a: &BTreeMap<String, bool>, b: &BTreeMap<String, bool>) -> (usize, usize, usize, usize, usize) {
    let both: Vec<(bool, bool)> = a.iter().filter_map(|(k, x)| b.get(k).map(|y| (*x, *y))).collect();
    let n = |f: fn(&(bool, bool)) -> bool| both.iter().filter(|x| f(x)).count();
    (both.len(), n(|x| x.0), n(|x| x.1), n(|x| !x.0 && x.1), n(|x| x.0 && !x.1))
}

fn main() {
    let mut a: Vec<String> = std::env::args().skip(1).collect();
    let old = if a[0] == "--skip" { let v = read(&a[1]); a.drain(..2); v } else { BTreeMap::new() };
    let mut base = read(&a[0]);
    base.retain(|u, _| !old.contains_key(u));
    for p in &a[1..] {
        let (n, x, y, up, down) = compare(&base, &read(p));
        println!("{} -> {}: {n} common units, right {x} -> {y}, better {up} worse {down}, p {:.3}", a[0], p, exp::sign(up, down));
    }
}

#[test]
fn counts_by_hand() {
    let m = |v: &[(&str, bool)]| v.iter().map(|(k, x)| (k.to_string(), *x)).collect::<BTreeMap<_, _>>();
    let (a, b) = (m(&[("1", true), ("2", false), ("3", false), ("4", true), ("5", true)]), m(&[("1", true), ("2", true), ("3", true), ("4", false), ("9", true)]));
    assert_eq!(compare(&a, &b), (4, 2, 3, 2, 1));
}
