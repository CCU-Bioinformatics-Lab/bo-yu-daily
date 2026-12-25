//! speed <set> <seed> [k]：一次似然要多久，拆成單獨 SNV 與相連 SNV 兩部分（找該加速哪裡）。
use exp::mix::*;
use exp::sets::*;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let k: usize = a.get(2).map_or(5, |x| x.parse().unwrap());
    let mut d = load(&format!("{}/in", dir(&a[0], a[1].parse().unwrap())), false, 1e-6, false).unwrap();
    let t = Theta { pi: vec![1.0 / k as f64; k], w: vec![1.0 / k as f64; k], par: (0..k).map(|i| if i == 0 { ROOT } else { i - 1 }).collect(), rho: d.purity };
    let time = |d: &Data, quick: bool| {
        let s = std::time::Instant::now();
        let mut x = 0.0;
        for _ in 0..2000 {
            x += if quick { d.fast(&t) } else { d.lnl(&t) };
        }
        (s.elapsed().as_secs_f64() / 2000.0 * 1e6, x)
    };
    let (all, q) = (time(&d, false), time(&d, true));
    assert!((all.1 / q.1 - 1.0).abs() < 1e-9);
    let (g, c) = (d.groups.len(), d.comps.len());
    d.comps.clear();
    println!("k {k}: {} SNVs, {g} linked groups in {c} components: {:.1} us per likelihood, fast {:.1} us, {:.1} us without linked SNVs", d.len(), all.0, q.0, time(&d, false).0);
}
