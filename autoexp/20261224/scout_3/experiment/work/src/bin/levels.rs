//! PCAWG: how many separate loss shares (= clone CCFs seen by copy number) against num_subclones (SNV clustering).  usage: levels <PCAWG/icgc25k_open>
use std::{collections::HashMap, io::Read};
use subclonal_loss::*;

/// Share of the tumour cells in which the rarer haplotype is gone while the others keep it (same rule as the 2026-12-22 report).
fn part_loss(a: [Option<f64>; 6]) -> Option<(f64, bool)> {
    let [a1, b1, f1, a2, b2, f2] = a;
    let (m1, m2) = (a1?.min(b1?), a2?.min(b2?));
    let (f1, f2) = (f1?, f2?);
    if (m1 == 0.0) == (m2 == 0.0) { return None; }
    Some((if m1 == 0.0 { f1 } else { f2 }, m1 == 0.0))
}
/// Levels: shares of events >= 10 Mb, a new level when the gap to the previous share is > g.
fn levels(ev: &[Loss], g: f64) -> usize {
    let mut f: Vec<f64> = ev.iter().filter(|e| e.len >= 10.0).map(|e| e.f).collect();
    f.sort_by(f64::total_cmp);
    if f.is_empty() { 0 } else { 1 + f.windows(2).filter(|w| w[1] - w[0] > g).count() }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ann = Table::read(&format!("{}/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt", a[1]));
    let c = |n: &str| ann.i(n);
    let (id, pref, nr, sub) = (c("tumour_aliquot_id"), c("is_preferred"), c("nrpcc"), c("num_subclones"));
    let keep: HashMap<String, f64> = ann.rows.iter().filter(|r| r[pref] == "TRUE" && num(&r[nr]).map_or(false, |x| x >= 10.0)).filter_map(|r| Some((r[id].clone(), num(&r[sub])?))).collect();
    let f = std::fs::File::open(format!("{}/consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz", a[1])).unwrap();
    // per tumour: SNV subclones, best group (Mb, share), Sclust-supported best group, levels (all, supported)
    let mut v: Vec<(f64, (f64, f64), f64, usize, usize)> = vec![];
    for e in tar::Archive::new(flate2::read::GzDecoder::new(f)).entries().unwrap() {
        let mut e = e.unwrap();
        let name = e.path().unwrap().file_name().map(|x| x.to_string_lossy().to_string()).unwrap_or_default();
        let Some(s) = keep.get(name.split('.').next().unwrap()) else { continue };
        if !name.ends_with("annotated.txt") { continue; }
        let mut text = String::new();
        e.read_to_string(&mut text).unwrap();
        let t = Table::parse(&text);
        let g = |r: &Vec<String>, n: &str| t.col.get(n).and_then(|&i| r.get(i)).and_then(|x| num(x));
        let (mut cov, mut tot, mut all, mut both) = (0.0, 0.0, vec![], vec![]);
        for r in &t.rows {
            let chr = &r[t.i("chromosome")];
            if chr == "X" || chr == "Y" { continue; }
            let (st, en) = (g(r, "start").unwrap() / 1e6, g(r, "end").unwrap() / 1e6);
            tot += en - st;
            if g(r, "battenberg_nMaj1_A").is_some() { cov += en - st; }
            let state = |t: &str| ["nMaj1", "nMin1", "frac1", "nMaj2", "nMin2", "frac2"].map(|x| g(r, &format!("{t}_{x}_A")));
            let Some((share, first)) = part_loss(state("battenberg")) else { continue };
            let (Some(lo), Some(hi)) = (g(r, "battenberg_frac1_A_0.025"), g(r, "battenberg_frac1_A_0.975")) else { continue };
            let (lo, hi) = if first { (lo, hi) } else { (1.0 - hi, 1.0 - lo) };
            if lo < 0.05 || hi > 0.95 { continue; }
            let l = Loss { chr: chr.clone(), start: st, end: en, len: en - st, f: share };
            if part_loss(state("sclust")).is_some() { both.push(l.clone()); }
            all.push(l);
        }
        if cov < 0.5 * tot { continue; }
        let (ea, eb) = (merge(all, 6.0, 0.05), merge(both, 6.0, 0.05));
        v.push((*s, best_group(&ea, 0.05), best_group(&eb, 0.05).0, levels(&ea, 0.1), levels(&eb, 0.1)));
    }
    println!("tumours {}; >= 30 Mb {}", v.len(), rate(v.iter().filter(|x| x.1 .0 >= 30.0).count(), v.len()));
    println!("share of the largest group (>= 30 Mb): how often Sclust supports >= 30 Mb");
    for (lo, hi) in [(0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.01)] {
        let w: Vec<_> = v.iter().filter(|x| x.1 .0 >= 30.0 && x.1 .1 >= lo && x.1 .1 < hi).collect();
        println!("  {lo:.2}-{hi:.2}: {}", rate(w.iter().filter(|x| x.2 >= 30.0).count(), w.len()));
    }
    println!("separate loss shares (events >= 10 Mb, more than 0.10 apart) against SNV subclones");
    for s in 0..4 {
        let w: Vec<_> = v.iter().filter(|x| if s == 3 { x.0 >= 3.0 } else { x.0 == s as f64 }).collect();
        println!("  SNV subclones {}{s}: tumours {}, more loss shares than SNV subclones {} ; with Sclust support {}", if s == 3 { ">=" } else { "" }, w.len(), rate(w.iter().filter(|x| x.3 as f64 > x.0).count(), w.len()), rate(w.iter().filter(|x| x.4 as f64 > x.0).count(), w.len()));
    }
    println!("  all: {} ; with Sclust support {}", rate(v.iter().filter(|x| x.3 as f64 > x.0).count(), v.len()), rate(v.iter().filter(|x| x.4 as f64 > x.0).count(), v.len()));
}
