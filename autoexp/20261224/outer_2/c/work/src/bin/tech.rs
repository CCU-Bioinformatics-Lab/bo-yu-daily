//! tech <ONT in> <ONT＋其他合併 in> <HiFi 表資料夾> <labels.tsv>：主幹範圍的 SNV，自己 HP 上「沒突變 read」的比例在兩種定序之間有沒有一起變。
//! 真 clone（CCF 0.97、0.93）：共變異數＝單一定序內超出二項的變異；逐位點的讀數遺漏：共變異數接近 0。
use exp::*;
use std::collections::HashMap;
type T = HashMap<String, (f64, f64)>;
fn read(p: &str) -> T {
    table(&format!("{p}/data_hp.tsv")).unwrap().into_iter().filter_map(|r| {
        let (x, y) = match r["snv_hp"].as_str() { "HP1" => ("ref_hp1", "alt_hp1"), "HP2" => ("ref_hp2", "alt_hp2"), _ => return None };
        Some((r["mutation_id"].clone(), (r[x].parse().ok()?, r[y].parse().ok()?)))
    }).collect()
}
fn show(name: &str, a: &T, b: &T, keep: &dyn Fn(&str) -> bool) {
    let mut v: Vec<(f64, f64, f64, f64)> = vec![];
    for (m, x) in a {
        if let Some(y) = b.get(m) {
            let (n, k) = (x.0 + x.1, y.0 + y.1);
            if keep(m) && n >= 10.0 && k >= 10.0 && (x.1 + y.1) / (n + k) >= 0.8 { v.push((x.0 / n, n, y.0 / k, k)); }
        }
    }
    let n = v.len() as f64;
    let m = |f: &dyn Fn(&(f64, f64, f64, f64)) -> f64| v.iter().map(f).sum::<f64>() / n;
    let (p, q) = (m(&|x| x.0), m(&|x| x.2));
    let (vx, vy) = (m(&|x| (x.0 - p).powi(2)), m(&|x| (x.2 - q).powi(2)));
    let (bx, by) = (m(&|x| p * (1.0 - p) / x.1), m(&|x| q * (1.0 - q) / x.3));
    let c = m(&|x| (x.0 - p) * (x.2 - q));
    println!("{name}\tSNVs {}\tref fraction {p:.4} / {q:.4}\texcess variance {:.2e} / {:.2e}\tcovariance {c:.2e} (SE {:.2e})", v.len(), vx - bx, vy - by, (vx * vy / n).sqrt());
    // A 裡全是突變 read 的 SNV 和 A 裡有 ≥ 2 條沒突變 read 的 SNV，在 B 的沒突變比例
    for (l, f) in [("A has 0 ref reads", 0), ("A has 1", 1), ("A has >= 2", 2)] {
        let w: Vec<_> = v.iter().filter(|x| { let r = (x.0 * x.1).round() as i32; if f == 2 { r >= 2 } else { r == f } }).collect();
        println!("  {l}: {} SNVs, ref fraction in B {:.4}", w.len(), w.iter().map(|x| x.2 * x.3).sum::<f64>() / w.iter().map(|x| x.3).sum::<f64>());
    }
}
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (ont, all, hifi) = (read(&a[0]), read(&a[1]), read(&a[2]));
    let lab: HashMap<String, String> = table(&a[3]).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["layer"].clone())).collect();
    let rest: T = all.iter().filter_map(|(m, x)| { let y = ont.get(m)?; (x.0 >= y.0 && x.1 >= y.1).then(|| (m.clone(), (x.0 - y.0, x.1 - y.1))) }).collect();
    println!("rest = pooled minus ONT: {} of {} SNVs consistent", rest.len(), all.len());
    for (name, only) in [("all", false), ("truncal in clones", true)] {
        let keep = |m: &str| !only || lab.get(m).is_some_and(|l| l == "truncal");
        show(&format!("[{name}] A=ONT B=HiFi table"), &ont, &hifi, &keep);
        show(&format!("[{name}] A=ONT B=rest"), &ont, &rest, &keep);
    }
}
