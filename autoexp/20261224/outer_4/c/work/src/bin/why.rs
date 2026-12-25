//! why <資料夾>：尾巴模型在加了尾巴（θ=5）的樹上，真參數和抽樣找到的參數哪個似然高。
use std::collections::HashMap;
use tailtest::{mix::*, sets::*, smc::*, *};

fn main() {
    let base = std::env::args().nth(1).unwrap();
    parallel(&[51001u64, 51008, 51017], 3, |&seed| {
        let w = format!("{base}/s{seed}/arm4");
        let src = format!("{}/in", dir("dev.pe4", seed));
        let mut d = load(&w, false, 1e-6, false).unwrap();
        d.purity_sd = PURITY_SD;
        d.joint = true;
        d.pre.as_mut().unwrap().purity_sd = PURITY_SD;
        d.set_tail();
        let tt = table(&format!("{src}/truth_tree.tsv")).unwrap();
        let id: HashMap<String, usize> = tt.iter().enumerate().map(|(i, r)| (r["clone"].clone(), i)).collect();
        let ccf: Vec<f64> = tt.iter().map(|r| r["true_ccf"].trim().parse().unwrap()).collect();
        let par: Vec<usize> = tt.iter().map(|r| id.get(&r["parent"]).copied().unwrap_or(ROOT)).collect();
        let mut pi = ccf.clone();
        par.iter().enumerate().filter(|x| *x.1 != ROOT).for_each(|(i, p)| pi[*p] -= ccf[i]);
        let mut n = vec![0.0; ccf.len() + 1];
        let truth: HashMap<String, String> = table(&format!("{src}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        for m in &d.names {
            n[truth.get(m).map_or(ccf.len(), |c| id[c])] += 1.0;
        }
        let s: f64 = n.iter().sum();
        let rho: f64 = table(&format!("{DATA}/dev.pe4/list.tsv")).unwrap().iter().find(|r| r["seed"] == seed.to_string()).unwrap()["purity"].parse().unwrap();
        let t = Theta { pi: pi.iter().map(|x| x.max(1e-9)).collect(), w: n.iter().map(|x| x / s).collect(), par, rho };
        let mut o = format!("== {seed} truth lnL {:.1} ccf {ccf:.3?} w {:.3?}\n", d.fast(&t), t.w);
        let k = ccf.len();
        let f = fit(&d, &Opt { particles: 200, sweeps: 2, kmin: k, kmax: k + 1, reps: 2, seed: 7, trunk: Trunk::Same, alpha: 1.0, tail: true });
        for (q, z, sp) in &f.z {
            let (b, _) = f.best(*q);
            o += &format!("k {q} lnZ {z:.1} spread {sp:.1} best lnL {:.1} ccf {:.3?} w {:.3?} rho {:.3}\n", d.fast(b), b.ccf(), b.w, b.rho);
        }
        print!("{o}");
    });
}
