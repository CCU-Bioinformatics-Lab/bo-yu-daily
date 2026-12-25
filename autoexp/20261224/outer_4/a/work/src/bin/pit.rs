//! pit <set>:<arm> …：後驗對自己答案的把握。exp over＝Σ P(真群數 < 答案)，exp under＝Σ P(真群數 > 答案)，和實際棵數比；依 purity、最近一對的 CCF 差分開。
//! `K35`＝把後驗限制在 3–5 群再算一次（模擬真的只有 3–5 群）。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

fn main() {
    println!("set:arm\tpart\ttrees\tright exp/obs\tunder exp/obs\tover exp/obs\t| K3-5: right exp/obs\tunder\tover");
    for x in std::env::args().skip(1) {
        let (set, arm) = x.split_once(':').unwrap();
        let list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
        let r = parallel(&list, 4, |i| {
            let d = dir(set, i["seed"].parse().unwrap());
            let post = std::fs::read_to_string(format!("{d}/{arm}/post.tsv")).ok()?;
            let seen: Vec<(usize, f64)> = post.lines().filter_map(|l| l.strip_prefix("# seen\t")).map(|l| { let (a, b) = l.split_once('\t').unwrap(); (a.parse().unwrap(), b.parse().unwrap()) }).collect();
            let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).ok()?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
            let mut n: HashMap<&String, usize> = HashMap::new();
            let t = table(&format!("{d}/in/data_hp.tsv")).ok()?;
            t.iter().filter(|r| r["snv_hp"] != "NA").for_each(|r| *n.entry(&clone[&r["mutation_id"]]).or_default() += 1);
            let k5 = n.values().filter(|x| **x >= 5).count();
            let go = |v: &[(usize, f64)]| {
                let s: f64 = v.iter().map(|x| x.1).sum();
                let m = v.iter().max_by(|a, b| a.1.total_cmp(&b.1))?.0;
                let f = |q: &dyn Fn(usize) -> bool| v.iter().filter(|x| q(x.0)).map(|x| x.1).sum::<f64>() / s;
                Some(([f(&|k| k == m), f(&|k| k > m), f(&|k| k < m)], if m == k5 { 0 } else if m < k5 { 1 } else { 2 }))
            };
            let some: Vec<(usize, f64)> = seen.iter().filter(|x| (3..=5).contains(&x.0)).copied().collect();
            Some((i["purity"].clone(), i["min_gap"].parse::<f64>().unwrap(), go(&seen)?, go(&some).unwrap_or(([1.0, 0.0, 0.0], 1)), k5))
        });
        let g: Vec<_> = r.into_iter().flatten().collect();
        let show = |name: &str, f: &dyn Fn(&(String, f64, ([f64; 3], usize), ([f64; 3], usize), usize)) -> bool| {
            let v: Vec<_> = g.iter().filter(|x| f(x)).collect();
            let c = |second: bool| {
                (0..3).map(|j| { let w = |x: &(String, f64, ([f64; 3], usize), ([f64; 3], usize), usize)| if second { x.3 } else { x.2 }; format!("{:.1}/{}", v.iter().map(|x| w(x).0[j]).sum::<f64>(), v.iter().filter(|x| w(x).1 == j).count()) }).collect::<Vec<_>>().join("\t")
            };
            println!("{x}\t{name}\t{}\t{}\t| {}", v.len(), c(false), c(true));
        };
        show("all", &|_| true);
        show("purity 1", &|x| x.0 == "1");
        show("purity 0.6", &|x| x.0 == "0.6");
        show("p1 gap<0.02", &|x| x.0 == "1" && x.1 < 0.02);
        show("p1 gap>=0.02", &|x| x.0 == "1" && x.1 >= 0.02);
        show("p0.6 gap<0.02", &|x| x.0 == "0.6" && x.1 < 0.02);
        show("p0.6 gap>=0.02", &|x| x.0 == "0.6" && x.1 >= 0.02);
    }
}
