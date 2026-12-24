//! score <set> <arm> [結果表.tsv]：逐棵評分，印摘要；給檔名就寫 gate 用的結果表。
//! score <set> <arm> --vs <arm2>：同一批樹配對比較（arm2 相對 arm）。
//! arm `guess4` 不看讀數，每棵都答 4 群。
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};

struct One {
    seed: u64,
    s: Score,
    /// 最難分那對 clone 之間，一個 SNV 有突變、另一個沒有的 read：落在同一群、不同群各幾條
    ev: (u64, u64),
    info: Rec,
}

fn one(set: &str, arm: &str, info: &Rec) -> Res<One> {
    let seed: u64 = info["seed"].parse().unwrap();
    let d = dir(set, seed);
    let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv"))?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
    let full = parents(&format!("{d}/in/truth_tree.tsv"))?;
    if arm == "guess4" {
        let cluster = seen.iter().enumerate().map(|(i, m)| (m.clone(), (i % 4).to_string())).collect();
        let tree = (0..4).map(|i: i32| (i.to_string(), if i == 0 { "root".to_string() } else { (i - 1).to_string() })).collect();
        return Ok(One { seed, s: grade(&clone, &full, &seen, &Answer { cluster, tree }), ev: (0, 0), info: info.clone() });
    }
    let ans = answer(&format!("{d}/{arm}"))?;
    let s = grade(&clone, &full, &seen, &ans);
    let mut ev = (0, 0);
    for r in table(&format!("{d}/in/reads.tsv"))? {
        let v: Vec<(&str, &str)> = r["snvs"].split(',').map(|x| x.split_once(':').unwrap()).collect();
        let hit = |c: &String| v.iter().filter(|x| &clone[x.0] == c).collect::<Vec<_>>();
        let (a, b) = (hit(&s.worst.0), hit(&s.worst.1));
        if let Some((x, y)) = a.iter().flat_map(|x| b.iter().map(move |y| (x, y))).find(|(x, y)| x.1 != y.1) {
            if ans.cluster.get(x.0) == ans.cluster.get(y.0) {
                ev.0 += 1
            } else {
                ev.1 += 1
            }
        }
    }
    Ok(One { seed, s, ev, info: info.clone() })
}

fn load(set: &str, arm: &str) -> Vec<Res<One>> {
    let list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    parallel(&list, 24, |i| one(set, arm, i))
}

fn versus(v: &[Res<One>], w: &[Res<One>]) {
    let two: Vec<(&One, &One)> = v.iter().zip(w).filter_map(|(x, y)| Some((x.as_ref().ok()?, y.as_ref().ok()?))).collect();
    println!("{} of {} trees have both", two.len(), v.len());
    let show = |name: &str, f: &dyn Fn(&One) -> bool, g: &dyn Fn(&One) -> bool| {
        let z: Vec<(bool, bool)> = two.iter().filter(|x| g(x.0)).map(|x| (f(x.0), f(x.1))).collect();
        let n = |h: &dyn Fn(&(bool, bool)) -> bool| z.iter().filter(|x| h(x)).count();
        let (b, c) = (n(&|x| !x.0 && x.1), n(&|x| x.0 && !x.1));
        println!("{name}\t{} -> {} of {}\tbetter {b} worse {c}\tp {:.2e}", n(&|x| x.0), n(&|x| x.1), z.len(), sign(b, c));
    };
    show("K right", &|x| x.s.k_ok, &|_| true);
    for k in ["3", "4", "5"] {
        show(&format!("K right, {k} clones"), &|x| x.s.k_ok, &|x| x.info["clones"] == k);
    }
    show("off by <= 1", &|x| x.s.off <= 1, &|_| true);
    show("tree right", &|x| x.s.tree_ok, &|_| true);
    let m = |f: &dyn Fn(&(&One, &One)) -> f64| two.iter().map(f).sum::<f64>() / two.len() as f64;
    println!("separation\t{:.4} -> {:.4}", m(&|x| x.0.s.sep), m(&|x| x.1.s.sep));
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let v = load(&a[0], &a[1]);
    if a.get(2).is_some_and(|x| x == "--vs") {
        return versus(&v, &load(&a[0], &a[3]));
    }
    let good: Vec<&One> = v.iter().filter_map(|x| x.as_ref().ok()).collect();
    for e in v.iter().filter_map(|x| x.as_ref().err()).take(3) {
        println!("missing: {e}");
    }
    let n = |f: &dyn Fn(&One) -> bool| good.iter().filter(|x| f(x)).count();
    println!("{} {}: {} scored, {} missing", a[0], a[1], good.len(), v.len() - good.len());
    println!(
        "K right {}\toff by <= 1 {}\ttree right {}\ttoo few {}\ttoo many {}\tseparation {:.4}",
        n(&|x| x.s.k_ok), n(&|x| x.s.off <= 1), n(&|x| x.s.tree_ok), n(&|x| !x.s.k_ok && x.s.k < x.s.k5), n(&|x| !x.s.k_ok && x.s.k > x.s.k5),
        good.iter().map(|x| x.s.sep).sum::<f64>() / good.len().max(1) as f64
    );
    for (col, vals) in [("clones", ["3", "4", "5"].as_slice()), ("purity", &["1", "0.6"]), ("snvs", &["1000", "500"]), ("alpha", &["1", "0.5"]), ("shape", &["line", "branch"])] {
        for x in vals {
            let of = n(&|o| o.info[col] == *x);
            if of > 0 {
                println!("  {col} {x}\tK right {}/{of}\toff<=1 {}\ttree {}", n(&|o| o.info[col] == *x && o.s.k_ok), n(&|o| o.info[col] == *x && o.s.off <= 1), n(&|o| o.info[col] == *x && o.s.tree_ok));
            }
        }
    }
    for (lo, hi) in [(0.0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 1.1)] {
        let inn = |o: &One| {
            let g: f64 = o.info["min_gap"].parse().unwrap();
            g >= lo && g < hi
        };
        println!("  min gap {lo}-{hi}\tK right {}/{}", n(&|o| inn(o) && o.s.k_ok), n(&|o| inn(o)));
    }
    let mut h: BTreeMap<i64, usize> = BTreeMap::new();
    good.iter().for_each(|x| *h.entry(if x.s.k_ok { 0 } else { x.s.k as i64 - x.s.k5 as i64 }).or_default() += 1);
    println!("  K minus truth: {h:?}");
    if let Some(p) = a.get(2) {
        assert!(good.len() == v.len(), "some trees have no answer");
        let rows: Vec<Row> = good
            .iter()
            .map(|x| Row {
                unit: format!("s{}", x.seed), group: x.seed.to_string(), ok: x.s.k_ok, mid: x.s.sep, evidence: x.ev.0 + x.ev.1,
                place: if x.ev.0 + x.ev.1 > 0 { format!("同一群{}條、不同群{}條", x.ev.0, x.ev.1) } else { "沒有分辨的read".into() },
            })
            .collect();
        write_trace(p, &rows).unwrap();
    }
}
