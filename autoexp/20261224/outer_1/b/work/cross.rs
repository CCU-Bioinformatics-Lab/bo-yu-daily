// cross <set dir> <arm>: for each tree with a wrong clone count, list the merged true clones
// and the same-read evidence that links them. Truth is used only to diagnose.
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::read_to_string;
fn tab(p: &str) -> Vec<HashMap<String, String>> {
    let Ok(t) = read_to_string(p) else { return vec![] };
    let mut l = t.lines();
    let h: Vec<&str> = l.next().unwrap_or("").split('\t').collect();
    l.map(|x| h.iter().map(|s| s.to_string()).zip(x.split('\t').map(|s| s.to_string())).collect()).collect()
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (set, arm) = (&a[1], &a[2]);
    let (mut tot, mut right, mut less, mut more) = (0, 0, 0, 0);
    let mut fr = vec![];
    println!("seed\tK\tans\tA\tB\trel\tccfA\tccfB\tgap\tnA\tnB\tcrosspairs\tspan\tdiscord\tn11");
    for i in tab(&format!("{set}/list.tsv")) {
        let d = format!("{set}/s{}", i["seed"]);
        let cl = tab(&format!("{d}/{arm}/clusters.tsv"));
        if cl.is_empty() { continue; }
        let tree = tab(&format!("{d}/in/truth_tree.tsv"));
        let tr: HashMap<String, String> = tab(&format!("{d}/in/truth.tsv")).into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let an: HashMap<String, String> = cl.into_iter().map(|r| (r["mutation_id"].clone(), r["cluster_id"].clone())).collect();
        let k = tree.len();
        let ka = an.values().collect::<HashSet<_>>().len();
        tot += 1;
        // target size: union of 100 kb windows on SNV pairs that the ANSWER puts in one cluster
        let pos: HashMap<String, (String, i64)> = tab(&format!("{d}/in/pos.tsv")).into_iter().map(|r| (r["mutation_id"].clone(), (r["chr"].clone(), r["pos"].parse().unwrap()))).collect();
        let pairs = tab(&format!("{d}/in/pairs.tsv"));
        let mut iv: Vec<(String, i64, i64)> = vec![];
        for p in &pairs {
            let (x, y) = (&pos[&p["mutation_i"]], &pos[&p["mutation_j"]]);
            iv.push((x.0.clone(), x.1.min(y.1) - 10000, x.1.max(y.1) + 10000));
        }
        iv.sort();
        let (mut mb, mut end, mut ch) = (0i64, 0i64, String::new());
        for (c, s, e) in &iv {
            if *c != ch { ch = c.clone(); end = i64::MIN / 2; }
            if *e > end { mb += e - (*s).max(end); end = *e; }
        }
        fr.push(mb as f64 / 1e6);
        if ka == k { right += 1; continue; }
        if ka < k { less += 1 } else { more += 1 }
        let mut n: BTreeMap<(String, String), usize> = BTreeMap::new();
        for (m, c) in &tr { if let Some(x) = an.get(m) { *n.entry((c.clone(), x.clone())).or_default() += 1; } }
        let maj = |c: &str| n.iter().filter(|x| x.0 .0 == c).max_by_key(|x| x.1).map(|x| x.0 .1.clone());
        let size = |c: &str| tr.values().filter(|x| *x == c).count();
        for q in 0..k { for r in q + 1..k {
            let (x, y) = (&tree[q], &tree[r]);
            let (ca, cb) = (&x["clone"], &y["clone"]);
            if maj(ca) != maj(cb) || maj(ca).is_none() { continue; }
            let rel = if &y["parent"] == ca || &x["parent"] == cb { "pc" } else if x["parent"] == y["parent"] { "sib" } else { "far" };
            let (mut np, mut span, mut dis, mut both) = (0, 0i64, 0i64, 0i64);
            for p in &pairs {
                let (a, b) = (&tr[&p["mutation_i"]], &tr[&p["mutation_j"]]);
                if !((a == ca && b == cb) || (a == cb && b == ca)) { continue; }
                let g = |s: &str| p[s].parse::<i64>().unwrap();
                np += 1; span += g("n11") + g("n10") + g("n01") + g("n00"); dis += g("n10") + g("n01"); both += g("n11");
            }
            let (fa, fb): (f64, f64) = (x["true_ccf"].parse().unwrap(), y["true_ccf"].parse().unwrap());
            println!("{}\t{k}\t{ka}\t{ca}\t{cb}\t{rel}\t{fa}\t{fb}\t{:.4}\t{}\t{}\t{np}\t{span}\t{dis}\t{both}", i["seed"], (fa - fb).abs(), size(ca), size(cb));
        }}
    }
    fr.sort_by(|a, b| a.total_cmp(b));
    println!("# trees {tot} right {right} fewer {less} more {more}; pair-locus size Mb median {:.1} min {:.1} max {:.1}", fr[fr.len() / 2], fr[0], fr[fr.len() - 1]);
}
