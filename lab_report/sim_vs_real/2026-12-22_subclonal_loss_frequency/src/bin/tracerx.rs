//! usage: tracerx <Frankell2023/derived_tsv> <out.tsv> [min purity 0.2]   losses private to a child clone, by comparing regions of the same tumour
use std::{collections::{BTreeMap, BTreeSet, HashMap}, io::Write};
use subclonal_loss::*;

type Seg = (u32, u64, u64);
#[derive(Default)]
struct Region { ccf: HashMap<String, f64>, minor: HashMap<Seg, f64>, major: HashMap<Seg, f64>, purity: f64 }
const GONE: f64 = 0.3;
const KEPT: f64 = 0.7;

/// Mb where the rarer haplotype is gone in all of `child` and kept in all of `parent`; (total, longest stretch on one chromosome).
fn private_loss(child: &[&Region], parent: &[&Region]) -> (f64, f64) { private_kind(child, parent, None) }
/// The same; with `to` = n only where the other haplotype has 1 copy in all of `parent` and n in all of `child` (each +-0.5).
fn private_kind(child: &[&Region], parent: &[&Region], to: Option<f64>) -> (f64, f64) {
    let mut v = Vec::new();
    for (s, _) in &child[0].minor {
        let all = |x: &[&Region], ok: &dyn Fn(f64) -> bool| x.iter().all(|r| r.minor.get(s).map_or(false, |m| ok(*m)));
        if all(child, &|m| m < GONE) && all(parent, &|m| m > KEPT) && to.map_or(true, |n| {
            let near = |x: &[&Region], k: f64| x.iter().all(|r| r.major.get(s).map_or(false, |m| (m - k).abs() < 0.5));
            near(child, n) && near(parent, 1.0)
        }) {
            let (a, b) = (s.1 as f64 / 1e6, s.2 as f64 / 1e6);
            v.push(Loss { chr: format!("{:02}", s.0), start: a, end: b, len: b - a, f: 1.0 });
        }
    }
    let ev = merge(v, 6.0, 0.05);
    (ev.iter().map(|e| e.len).sum(), ev.iter().map(|e| e.len).fold(0.0, f64::max))
}

fn descendants(ch: &HashMap<&str, Vec<&str>>, x: &str) -> BTreeSet<String> {
    let (mut out, mut todo) = (BTreeSet::new(), vec![x.to_string()]);
    while let Some(y) = todo.pop() {
        for c in ch.get(y.as_str()).into_iter().flatten() { if out.insert(c.to_string()) { todo.push(c.to_string()); } }
    }
    out
}

struct Edge { tumour: String, parent: String, child: String, trunk: bool, close: bool, own: bool, np: usize, nm: usize, loss: (f64, f64), to1: f64, to2: f64, one: (f64, f64), rev: (f64, f64) }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let min_pur: f64 = a.get(3).map_or(0.2, |x| x.parse().unwrap());
    let mut reg: BTreeMap<String, BTreeMap<String, Region>> = BTreeMap::new();
    let t = Table::read(&format!("{}/cluster_ccf_region.tsv", a[1]));
    let (c, r, p, u) = (t.i("cluster"), t.i("region"), t.i("ccf_pct"), t.i("tumour_id"));
    for x in &t.rows { reg.entry(x[u].clone()).or_default().entry(x[r].replace('.', "-")).or_default().ccf.insert(x[c].clone(), num(&x[p]).unwrap_or(f64::NAN)); }
    let t = Table::read(&format!("{}/scna_region.tsv", a[1]));
    let (u, s, c, b, e, f, m, j) = (t.i("tumour_id"), t.i("sample"), t.i("chr"), t.i("startpos"), t.i("endpos"), t.i("ACF"), t.i("nBraw"), t.i("nAraw"));
    for x in &t.rows {
        let Some(q) = reg.get_mut(&x[u]).and_then(|y| y.get_mut(&x[s])) else { continue };
        q.purity = num(&x[f]).unwrap_or(0.0);
        let seg = (x[c].parse().unwrap(), num(&x[b]).unwrap() as u64, num(&x[e]).unwrap() as u64);
        if let Some(v) = num(&x[m]) { q.minor.insert(seg, v); }
        if let Some(v) = num(&x[j]) { q.major.insert(seg, v); }
    }
    let t = Table::read(&format!("{}/tree_edges.tsv", a[1]));
    let mut tree: BTreeMap<&str, Vec<(&str, &str)>> = BTreeMap::new();
    for x in &t.rows { if x[1] != x[2] { tree.entry(&x[0]).or_default().push((&x[1], &x[2])); } }
    let meta: HashMap<String, String> = Table::read(&format!("{}/tree_meta.tsv", a[1])).rows.iter().map(|x| (x[0].clone(), x[1].clone())).collect();
    let (mut edges, mut nedge, mut multi, mut same) = (Vec::new(), 0, 0, Vec::new());
    for (tum, rs) in &reg {
        let ok: Vec<&Region> = rs.values().filter(|r| r.purity >= min_pur && !r.minor.is_empty()).collect();
        if ok.len() < 2 { continue; }
        multi += 1;
        let at = |r: &Region, c: &str| r.ccf.get(c).copied().unwrap_or(f64::NAN);
        let none = Vec::new();
        let ed = tree.get(tum.as_str()).unwrap_or(&none);
        let mut ch: HashMap<&str, Vec<&str>> = HashMap::new();
        ed.iter().for_each(|(p, c)| ch.entry(p).or_default().push(c));
        let nodes: BTreeSet<&str> = ed.iter().flat_map(|(p, c)| [*p, *c]).collect();
        for (p, c) in ed {
            nedge += 1;
            let plus: Vec<&Region> = ok.iter().copied().filter(|r| at(r, c) >= 90.0).collect();
            let minus: Vec<&Region> = ok.iter().copied().filter(|r| at(r, p) >= 90.0 && at(r, c) <= 5.0).collect();
            if plus.is_empty() || minus.is_empty() { continue; }
            let below = descendants(&ch, c);
            edges.push(Edge {
                tumour: tum.clone(), parent: p.to_string(), child: c.to_string(), trunk: meta.get(tum).map_or(false, |x| x == p),
                close: rs.values().any(|r| { let g = at(r, p) - at(r, c); (10.0..90.0).contains(&at(r, c)) && g > 0.0 && g <= 10.0 }),
                own: plus.iter().any(|r| below.iter().all(|x| !(at(r, x) >= 90.0))),
                np: plus.len(), nm: minus.len(), loss: private_loss(&plus, &minus), to1: private_kind(&plus, &minus, Some(1.0)).0, to2: private_kind(&plus, &minus, Some(2.0)).0, one: private_loss(&plus[..1], &minus[..1]), rev: private_loss(&minus[..1], &plus[..1]),
            });
        }
        // Control: two regions with the same clones at >= 90%.
        let sig = |r: &Region| nodes.iter().filter(|n| at(r, n) >= 90.0).copied().collect::<Vec<_>>();
        for i in 0..ok.len() { for j in i + 1..ok.len() {
            if !nodes.is_empty() && !sig(ok[i]).is_empty() && sig(ok[i]) == sig(ok[j]) { for (x, y) in [(i, j), (j, i)] { let k = |to| private_kind(&ok[x..=x], &ok[y..=y], to).0; same.push((k(None), k(Some(1.0)), k(Some(2.0)))); } }
        } }
    }
    println!("tumours with >= 2 regions of purity >= {min_pur}: {multi}; tree edges {nedge}, can be tested {} (in {} tumours)\n", edges.len(), edges.iter().map(|e| &e.tumour).collect::<BTreeSet<_>>().len());
    let show = |lab: &str, x: Vec<f64>| println!("{lab:<66} >=10 Mb {:<24} >=30 Mb {}", rate(x.iter().filter(|v| **v >= 10.0).count(), x.len()), rate(x.iter().filter(|v| **v >= 30.0).count(), x.len()));
    let sel = |p: &dyn Fn(&Edge) -> bool, k: &dyn Fn(&Edge) -> f64| edges.iter().filter(|e| p(e)).map(|e| k(e)).collect::<Vec<f64>>();
    show("child lost it, parent kept it (main, total length)", sel(&|_| true, &|e| e.loss.0));
    show("  longest single stretch", sel(&|_| true, &|e| e.loss.1));
    show("  1+1 -> 0+1 only", sel(&|_| true, &|e| e.to1));
    show("  1+1 -> 0+2 only", sel(&|_| true, &|e| e.to2));
    show("  1+1 -> 0+1 or 0+2, the longer one", sel(&|_| true, &|e| e.to1.max(e.to2)));
    show("  parent is the trunk", sel(&|e| e.trunk, &|e| e.loss.0));
    show("  parent is below the trunk", sel(&|e| !e.trunk, &|e| e.loss.0));
    show("  a child region without a further clone at >= 90%", sel(&|e| e.own, &|e| e.loss.0));
    show("  CCF within 10 points where the child is at 10-90%", sel(&|e| e.close, &|e| e.loss.0));
    show("  CCF within 10 points, parent below the trunk", sel(&|e| e.close && !e.trunk, &|e| e.loss.0));
    show("  >= 2 regions on each side", sel(&|e| e.np >= 2 && e.nm >= 2, &|e| e.loss.0));
    show("one region each: child lost it, parent kept it", sel(&|_| true, &|e| e.one.0));
    show("one region each, reversed: parent-only region lost it", sel(&|_| true, &|e| e.rev.0));
    show("control: two regions with the same clones, each direction", same.iter().map(|x| x.0).collect());
    show("  control, 1+1 -> 0+1 only", same.iter().map(|x| x.1).collect());
    show("  control, 1+1 -> 0+2 only", same.iter().map(|x| x.2).collect());
    let mut by: BTreeMap<&str, f64> = BTreeMap::new();
    edges.iter().for_each(|e| { let v = by.entry(&e.tumour).or_default(); *v = v.max(e.loss.0); });
    show("tumours with at least one such child", by.values().copied().collect());
    let l: Vec<f64> = sel(&|e| e.loss.0 >= 30.0, &|e| e.loss.0);
    println!("\nedges with >= 30 Mb: median {:.0} Mb", median(l));
    let mut w = std::fs::File::create(&a[2]).unwrap();
    writeln!(w, "tumour\tparent\tchild\tparent_is_trunk\tclose_ccf\tchild_regions\tparent_regions\tloss_mb\tlongest_mb").unwrap();
    for e in &edges { writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}", e.tumour, e.parent, e.child, e.trunk, e.close, e.np, e.nm, e.loss.0, e.loss.1).unwrap(); }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn reg(m: [f64; 4]) -> Region {
        let s = [(1, 0, 20_000_000), (1, 20_100_000, 35_100_000), (1, 60_000_000, 70_000_000), (2, 0, 50_000_000)];
        Region { ccf: HashMap::new(), minor: s.into_iter().zip(m).collect(), major: HashMap::new(), purity: 0.5 }
    }
    #[test]
    fn loss_needs_all_regions() {
        let (c1, c2, p1, p2) = (reg([0.1, 0.0, 0.2, 1.0]), reg([0.0, 0.1, 0.9, 1.0]), reg([1.0, 0.9, 1.1, 1.0]), reg([1.0, 0.1, 1.0, 1.0]));
        assert_eq!(private_loss(&[&c1], &[&p1]), (45.0, 35.0)); // 20 + 15 (0.1 Mb gap) and 10 further away
        assert_eq!(private_loss(&[&c1, &c2], &[&p1]), (35.0, 35.0));
        assert_eq!(private_loss(&[&c1, &c2], &[&p1, &p2]), (20.0, 20.0));
        assert_eq!(private_loss(&[&p1], &[&c1]), (0.0, 0.0));
    }
    #[test]
    fn kind_of_loh() {
        let (mut c, mut p) = (reg([0.1, 0.0, 0.2, 1.0]), reg([1.0, 0.9, 1.1, 1.0]));
        assert_eq!(private_kind(&[&c], &[&p], Some(1.0)), (0.0, 0.0)); // major copies unknown
        c.major = c.minor.keys().map(|s| (*s, if s.1 == 0 { 1.9 } else { 1.1 })).collect();
        p.major = p.minor.keys().map(|s| (*s, if s.1 == 60_000_000 { 2.0 } else { 1.0 })).collect();
        assert_eq!(private_kind(&[&c], &[&p], Some(2.0)), (20.0, 20.0));
        assert_eq!(private_kind(&[&c], &[&p], Some(1.0)), (15.0, 15.0));
    }
    #[test]
    fn below() {
        let ch = HashMap::from([("1", vec!["2", "3"]), ("3", vec!["4"])]);
        assert_eq!(descendants(&ch, "1").len(), 3);
        assert!(descendants(&ch, "4").is_empty());
    }
}
