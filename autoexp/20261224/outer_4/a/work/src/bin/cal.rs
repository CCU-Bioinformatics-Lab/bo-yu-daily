//! cal <set>:<arm> …：依 purity 分開，後驗說「多報／剛好／少報」的期望棵數和實際棵數；再量讀數相對二項分布的離散程度。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

fn main() {
    println!("set:arm\tpurity\ttrees\tunder exp/obs\tright exp/obs\tover exp/obs\tdispersion trunk\tdispersion other\tmean shift trunk (sd units)");
    for x in std::env::args().skip(1) {
        let (set, arm) = x.split_once(':').unwrap();
        let list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
        for pur in ["1", "0.6"] {
            let v: Vec<&Rec> = list.iter().filter(|r| r["purity"] == pur).collect();
            let r = parallel(&v, 4, |i| {
                let d = dir(set, i["seed"].parse().unwrap());
                let post = std::fs::read_to_string(format!("{d}/{arm}/post.tsv")).ok()?;
                let seen: Vec<(usize, f64)> = post.lines().filter_map(|l| l.strip_prefix("# seen\t")).map(|l| { let (a, b) = l.split_once('\t').unwrap(); (a.parse().unwrap(), b.parse().unwrap()) }).collect();
                let truth = table(&format!("{d}/in/truth.tsv")).ok()?;
                let clone: HashMap<String, String> = truth.iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
                let tt = table(&format!("{d}/in/truth_tree.tsv")).ok()?;
                let ccf: HashMap<&str, f64> = tt.iter().map(|r| (r["clone"].as_str(), r["true_ccf"].parse().unwrap())).collect();
                let root = tt.iter().find(|r| r["parent"] == "root").unwrap()["clone"].clone();
                let p: f64 = pur.parse().unwrap();
                let mut n: HashMap<String, usize> = HashMap::new();
                let (mut st, mut so) = ((0.0, 0.0, 0.0, 0.0, 0.0), (0.0, 0.0));
                for r in table(&format!("{d}/in/data_hp.tsv")).ok()? {
                    let h = match r["snv_hp"].as_str() { "HP1" => "hp1", "HP2" => "hp2", _ => continue };
                    let q = |c: &str| r[&format!("{c}_{h}")].parse::<f64>().unwrap();
                    let (a, t) = (q("alt"), q("alt") + q("ref"));
                    if a == 0.0 { continue; }
                    let c = &clone[&r["mutation_id"]];
                    *n.entry(c.clone()).or_default() += 1;
                    let e = ccf[c.as_str()] * p;
                    if e > 0.999 || t * e < 8.0 { continue; }
                    let z = (a - t * e).powi(2) / (t * e * (1.0 - e));
                    if *c == root { st.0 += z; st.1 += 1.0; st.2 += a - t * e; st.3 += t * e * (1.0 - e); } else { so.0 += z; so.1 += 1.0; }
                }
                let k5 = n.values().filter(|x| **x >= 5).count();
                let pr = |f: &dyn Fn(usize) -> bool| seen.iter().filter(|x| f(x.0)).map(|x| x.1).sum::<f64>();
                let e = [pr(&|k| k < k5), pr(&|k| k == k5), pr(&|k| k > k5)];
                let ans = answer(&format!("{d}/{arm}")).ok()?;
                let mut c: Vec<&String> = ans.cluster.values().collect();
                c.sort(); c.dedup();
                let o = (c.len() as i64 - k5 as i64).signum() + 1;
                Some((e, o as usize, st, so))
            });
            let g: Vec<_> = r.into_iter().flatten().collect();
            let mut e = [0.0; 3]; let mut o = [0; 3];
            let (mut a, mut b, mut s, mut w, mut c, mut dd) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
            for x in &g {
                (0..3).for_each(|i| e[i] += x.0[i]);
                o[x.1] += 1;
                a += x.2 .0; b += x.2 .1; s += x.2 .2; w += x.2 .3; c += x.3 .0; dd += x.3 .1;
            }
            println!("{x}\t{pur}\t{}\t{:.1}/{}\t{:.1}/{}\t{:.1}/{}\t{:.3} (n {b})\t{:.3} (n {dd})\t{:.2}", g.len(), e[0], o[0], e[1], o[1], e[2], o[2], a / b, c / dd, s / w.sqrt());
        }
    }
}
