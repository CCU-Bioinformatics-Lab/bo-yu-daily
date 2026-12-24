//! relation <set>:<逐單位結果表> …：依「CCF 最接近的那對 clone」是親子、隔代還是不同分支分組，看群數對的比例。
//! 只讀真值樹（in/truth_tree.tsv），不看讀數。
use exp::sets::*;
use exp::*;

const KIND: [&str; 4] = ["parent-child", "ancestor", "sibling", "other branch"];
const EDGE: [f64; 4] = [0.0, 0.02, 0.05, 1.1];

/// (關係, CCF 差)；rows = (clone, parent, ccf)
fn closest(rows: &[(String, String, f64)]) -> (usize, f64) {
    let up = |c: &str| rows.iter().find(|r| r.0 == c).map(|r| r.1.clone());
    let above = |c: &str| {
        let (mut v, mut x) = (vec![], c.to_string());
        while let Some(p) = up(&x) {
            v.push(p.clone());
            x = p;
        }
        v
    };
    let mut best = (0, f64::INFINITY);
    for (i, a) in rows.iter().enumerate() {
        for b in &rows[..i] {
            let g = (a.2 - b.2).abs();
            if g < best.1 {
                let k = if a.1 == b.0 || b.1 == a.0 { 0 } else if above(&a.0).contains(&b.0) || above(&b.0).contains(&a.0) { 1 } else if a.1 == b.1 { 2 } else { 3 };
                best = (k, g);
            }
        }
    }
    best
}

fn main() {
    println!("set\trelation\tK right\t{}", EDGE.windows(2).map(|e| format!("gap {}-{}", e[0], e[1])).collect::<Vec<_>>().join("\t"));
    for x in std::env::args().skip(1) {
        let (set, trace) = x.split_once(':').unwrap();
        let mut n = [[(0, 0); 3]; 4];
        for r in table(trace).unwrap() {
            let t = table(&format!("{DATA}/{set}/{}/in/truth_tree.tsv", r["unit"])).unwrap();
            let (k, g) = closest(&t.iter().map(|r| (r["clone"].clone(), r["parent"].clone(), r["true_ccf"].trim().parse().unwrap())).collect::<Vec<_>>());
            let c = &mut n[k][EDGE.iter().rposition(|e| g >= *e).unwrap().min(2)];
            c.0 += (r["outcome"] == "ok") as usize;
            c.1 += 1;
        }
        for (k, v) in n.iter().enumerate() {
            let t = v.iter().fold((0, 0), |s, x| (s.0 + x.0, s.1 + x.1));
            println!("{set}\t{}\t{}/{}\t{}", KIND[k], t.0, t.1, v.iter().map(|x| format!("{}/{}", x.0, x.1)).collect::<Vec<_>>().join("\t"));
        }
    }
}

#[test]
fn by_hand() {
    let t = |v: &[(&str, &str, f64)]| v.iter().map(|x| (x.0.to_string(), x.1.to_string(), x.2)).collect::<Vec<_>>();
    assert_eq!(closest(&t(&[("a", "root", 1.0), ("b", "a", 0.9), ("c", "b", 0.3)])).0, 0);
    assert_eq!(closest(&t(&[("a", "root", 1.0), ("b", "a", 0.5), ("c", "a", 0.45)])).0, 2);
    assert_eq!(closest(&t(&[("a", "root", 1.0), ("b", "a", 0.6), ("c", "a", 0.4), ("d", "b", 0.38)])).0, 3);
}
