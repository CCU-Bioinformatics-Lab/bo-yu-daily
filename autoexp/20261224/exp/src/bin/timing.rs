//! timing <set> <seed> [尾巴的最少突變 read]：似然兩個部分各花多少時間（每個群數 300 次隨機參數），只用來找慢的地方。
//! 也印所有對數似然的總和：改寫加速後，同一個 seed 的總和要相同。
use exp::mix::*;
use exp::sets::*;
use exp::*;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (seed, tail): (u64, usize) = (a[1].parse().unwrap(), a.get(2).map_or(0, |x| x.parse().unwrap()));
    let mut d = load(&format!("{}/in", dir(&a[0], seed)), false, 1e-6, false).unwrap();
    d.joint = true;
    if tail > 0 {
        let f = d.found.clone();
        d.set_tail(tail, &f);
    }
    let mut r = Rng::new(7);
    for k in [3, 5, 7] {
        let norm = |v: Vec<f64>| { let s: f64 = v.iter().sum(); v.into_iter().map(|x| x / s).collect::<Vec<_>>() };
        let ts: Vec<Theta> = (0..300).map(|_| Theta { pi: norm((0..k).map(|_| r.exp()).collect()), w: norm((0..k + (tail > 0) as usize).map(|_| r.exp()).collect()), par: (0..k).map(|i| if i == 0 { ROOT } else { r.below(i) }).collect(), rho: d.purity }).collect();
        let t0 = Instant::now();
        let tabs: Vec<Tables> = ts.iter().map(|t| d.tables(t)).collect();
        let t1 = Instant::now();
        let s: f64 = ts.iter().zip(&tabs).map(|(t, b)| d.with(t, b)).sum();
        println!("k {k}: tables {:.0} us, rest {:.0} us; sum {s:.6}", (t1 - t0).as_secs_f64() * 1e6 / 300.0, t1.elapsed().as_secs_f64() * 1e6 / 300.0);
    }
}
