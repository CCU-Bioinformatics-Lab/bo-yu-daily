//! wrong <set> <arm> [最低把握度]：答錯但有把握的樹，逐棵列出真值與答案。
use exp::sets::*;
use exp::smc::logsum;
use exp::*;
use std::collections::{BTreeMap, HashMap};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (set, arm) = (&a[0], &a[1]);
    let min: f64 = a.get(2).map_or(0.8, |x| x.parse().unwrap());
    for i in table(&format!("{DATA}/{set}/list.tsv")).unwrap() {
        let d = dir(set, i["seed"].parse().unwrap());
        let Ok(t) = std::fs::read_to_string(format!("{d}/{arm}/post.tsv")) else { continue };
        let z = exp::smc::read_post(&t);
        let s = logsum(&z);
        let top = z.iter().map(|x| (x - s).exp()).fold(0.0, f64::max);
        let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        let full = parents(&format!("{d}/in/truth_tree.tsv")).unwrap();
        let ans = answer(&format!("{d}/{arm}")).unwrap();
        let g = grade(&clone, &full, &seen, &ans);
        if g.k_ok || top < min {
            continue;
        }
        println!("== s{} purity {} snv {} alpha {} | 看得到 {}（≥5 個）／{} 群，答 {} 群，把握度 {top:.2}，lnZ {:?}", i["seed"], i["purity"], i["snvs"], i["alpha"], g.k5, g.k1, g.k, z.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>());
        let mut n: BTreeMap<(&String, &String), usize> = BTreeMap::new();
        for m in &seen {
            *n.entry((&clone[m], &ans.cluster[m])).or_default() += 1;
        }
        for r in table(&format!("{d}/in/truth_tree.tsv")).unwrap() {
            let at: Vec<String> = n.iter().filter(|x| x.0 .0 == &r["clone"]).map(|x| format!("{}:{}", x.0 .1, x.1)).collect();
            println!("   真 {} ← {}  CCF {}  -> 群 {}", r["clone"], r["parent"], r["true_ccf"], at.join(" "));
        }
        for r in table(&format!("{d}/{arm}/tree.tsv")).unwrap() {
            println!("   答 {} ← {}  CCF {}", r["clone"], r["parent"], r.get("ccf").map_or("", |x| x));
        }
    }
}
