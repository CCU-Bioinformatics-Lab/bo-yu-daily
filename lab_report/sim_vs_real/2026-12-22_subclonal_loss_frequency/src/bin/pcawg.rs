//! usage: pcawg <PCAWG/icgc25k_open> <out.tsv>   per-sample loss of one haplotype in part of the tumour cells (Battenberg two-state calls)
use std::{collections::{BTreeMap, HashMap}, io::{Read, Write}};
use subclonal_loss::*;

const GENOME: f64 = 2700.0;

/// Share of the tumour cells in which the rarer haplotype is gone while the other cells keep it; `one` = 1+1 cells next to 1+0 cells.
fn part_loss(a: [Option<f64>; 6]) -> Option<(f64, bool, bool)> {
    let [maj1, min1, f1, maj2, min2, f2] = a;
    let (maj1, min1, f1, maj2, min2, f2) = (maj1?, min1?, f1?, maj2?, min2?, f2?);
    let (m1, m2) = (maj1.min(min1), maj2.min(min2));
    if (m1 == 0.0) == (m2 == 0.0) { return None; }
    let (gone, kept) = if m1 == 0.0 { (maj1 + min1, maj2 + min2) } else { (maj2 + min2, maj1 + min1) };
    Some((if m1 == 0.0 { f1 } else { f2 }, m1 == 0.0, gone == 1.0 && kept == 2.0))
}

struct Out { hist: String, sub: f64, wgd: bool, all: (f64, f64), mid: (f64, f64), both: (f64, f64), one: (f64, f64), single: f64, trunk: f64, subs: f64, purity: f64 }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ann = Table::read(&format!("{}/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt", a[1]));
    let c = |n: &str| ann.i(n);
    let (id, hist, pref, nrpcc, sub, wgd, ncl, nsb, pur) = (c("tumour_aliquot_id"), c("histology_abbreviation"), c("is_preferred"), c("nrpcc"), c("num_subclones"), c("wgd_status"), c("num_clonal_snvs"), c("num_subclonal_snvs"), c("purity"));
    let keep: HashMap<String, &Vec<String>> = ann.rows.iter().filter(|r| r[pref] == "TRUE" && num(&r[nrpcc]).map_or(false, |x| x >= 10.0)).map(|r| (r[id].clone(), r)).collect();
    println!("samples in the table {}, preferred with nrpcc >= 10: {}", ann.rows.len(), keep.len());
    let f = std::fs::File::open(format!("{}/consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz", a[1])).unwrap();
    let mut out: BTreeMap<String, Out> = BTreeMap::new();
    let (mut seen, mut nobb) = (0, 0);
    for e in tar::Archive::new(flate2::read::GzDecoder::new(f)).entries().unwrap() {
        let mut e = e.unwrap();
        let name = e.path().unwrap().file_name().map(|x| x.to_string_lossy().to_string()).unwrap_or_default();
        let Some(r) = keep.get(name.split('.').next().unwrap()) else { continue };
        if !name.ends_with("annotated.txt") { continue; }
        let mut text = String::new();
        e.read_to_string(&mut text).unwrap();
        seen += 1;
        let t = Table::parse(&text);
        let g = |r: &Vec<String>, n: &str| t.col.get(n).and_then(|&i| r.get(i)).and_then(|x| num(x));
        let (mut cov, mut tot) = (0.0, 0.0);
        let (mut all, mut mid, mut both, mut one) = (vec![], vec![], vec![], vec![]);
        for s in &t.rows {
            let chr = &s[t.i("chromosome")];
            if chr == "X" || chr == "Y" { continue; }
            let (st, en) = (g(s, "start").unwrap() / 1e6, g(s, "end").unwrap() / 1e6);
            tot += en - st;
            if g(s, "battenberg_nMaj1_A").is_some() { cov += en - st; }
            let state = |t: &str| ["nMaj1", "nMin1", "frac1", "nMaj2", "nMin2", "frac2"].map(|x| g(s, &format!("{t}_{x}_A")));
            let Some((share, first, simple)) = part_loss(state("battenberg")) else { continue };
            let (Some(lo), Some(hi)) = (g(s, "battenberg_frac1_A_0.025"), g(s, "battenberg_frac1_A_0.975")) else { continue };
            let (lo, hi) = if first { (lo, hi) } else { (1.0 - hi, 1.0 - lo) };
            if lo < 0.05 || hi > 0.95 { continue; }
            let l = Loss { chr: chr.clone(), start: st, end: en, len: en - st, f: share };
            if (0.2..=0.8).contains(&share) { mid.push(l.clone()); }
            if part_loss(state("sclust")).is_some() { both.push(l.clone()); }
            if simple { one.push(l.clone()); }
            all.push(l);
        }
        if cov < 0.5 * tot { nobb += 1; continue; }
        let ev = merge(all, 6.0, 0.05);
        let grp = |x: Vec<Loss>| best_group(&merge(x, 6.0, 0.05), 0.05);
        let best = best_group(&ev, 0.05);
        let d = |i: usize| num(&r[i]).unwrap_or(0.0) / GENOME * best.0 / 2.0;
        out.insert(name.split('.').next().unwrap().into(), Out { hist: r[hist].clone(), sub: num(&r[sub]).unwrap_or(f64::NAN), wgd: r[wgd] == "wgd", all: best, mid: grp(mid), both: grp(both), one: grp(one), single: ev.iter().map(|x| x.len).fold(0.0, f64::max), trunk: d(ncl), subs: d(nsb), purity: num(&r[pur]).unwrap_or(f64::NAN) });
    }
    println!("copy-number files read {seen}, too little Battenberg {nobb}, analysed {}\n", out.len());
    let v: Vec<&Out> = out.values().collect();
    let show = |lab: &str, x: &[&Out], k: fn(&Out) -> f64| println!("{lab:<62} >=10 Mb {:<26} >=30 Mb {}", rate(x.iter().filter(|o| k(o) >= 10.0).count(), x.len()), rate(x.iter().filter(|o| k(o) >= 30.0).count(), x.len()));
    show("all samples, one loss share, total length (main)", &v, |o| o.all.0);
    show("  largest single event", &v, |o| o.single);
    show("  only shares 0.2-0.8", &v, |o| o.mid.0);
    show("  also a partial loss in Sclust", &v, |o| o.both.0);
    show("  only 1+1 cells next to 1+0 cells", &v, |o| o.one.0);
    let f = |p: &dyn Fn(&Out) -> bool| v.iter().copied().filter(|o| p(o)).collect::<Vec<_>>();
    show("no subclone in the PCAWG consensus", &f(&|o| o.sub == 0.0), |o| o.all.0);
    show("1 subclone", &f(&|o| o.sub == 1.0), |o| o.all.0);
    show(">= 2 subclones", &f(&|o| o.sub >= 2.0), |o| o.all.0);
    show("no whole-genome doubling", &f(&|o| !o.wgd), |o| o.all.0);
    show("whole-genome doubling", &f(&|o| o.wgd), |o| o.all.0);
    show("purity >= 0.7", &f(&|o| o.purity >= 0.7), |o| o.all.0);
    show("largest group: share 0.85-0.95 (could be a purity error)", &v, |o| if o.all.1 >= 0.85 { o.all.0 } else { 0.0 });
    let l30 = f(&|o| o.all.0 >= 30.0);
    println!("\nsamples with >= 30 Mb ({}): median length {:.0} Mb, median share {:.2}", l30.len(), median(l30.iter().map(|o| o.all.0).collect()), median(l30.iter().map(|o| o.all.1).collect()));
    println!("  expected clonal SNVs on the lost haplotype: median {:.0}, >= 6 in {}", median(l30.iter().map(|o| o.trunk).collect()), rate(l30.iter().filter(|o| o.trunk >= 6.0).count(), l30.len()));
    println!("  expected subclonal SNVs there:              median {:.0}, >= 6 in {}", median(l30.iter().map(|o| o.subs).collect()), rate(l30.iter().filter(|o| o.subs >= 6.0).count(), l30.len()));
    println!("  of all samples: >= 30 Mb and >= 6 clonal SNVs {}; >= 30 Mb and >= 6 subclonal SNVs {}", rate(l30.iter().filter(|o| o.trunk >= 6.0).count(), v.len()), rate(l30.iter().filter(|o| o.subs >= 6.0).count(), v.len()));
    let mut h: BTreeMap<&str, Vec<&Out>> = BTreeMap::new();
    v.iter().for_each(|o| h.entry(&o.hist).or_default().push(o));
    println!("\nby cancer type (>= 20 samples), >= 30 Mb:");
    let mut h: Vec<_> = h.into_iter().filter(|x| x.1.len() >= 20).map(|(k, x)| (x.iter().filter(|o| o.all.0 >= 30.0).count(), x.len(), k)).collect();
    h.sort_by(|a, b| (b.0 * a.1).cmp(&(a.0 * b.1)));
    h.iter().for_each(|x| println!("  {:<18} {}", x.2, rate(x.0, x.1)));
    let mut w = std::fs::File::create(&a[2]).unwrap();
    writeln!(w, "sample\thistology\tnum_subclones\twgd\tpurity\ttotal_mb\tshare\tsingle_mb\tmid_mb\tsclust_mb\tone_copy_mb\ttrunk_snvs\tsubclonal_snvs").unwrap();
    for (k, o) in &out { writeln!(w, "{k}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.1}\t{:.1}", o.hist, o.sub, o.wgd, o.purity, o.all.0, o.all.1, o.single, o.mid.0, o.both.0, o.one.0, o.trunk, o.subs).unwrap(); }
}

#[cfg(test)]
mod tests {
    use super::part_loss;
    #[test]
    fn states() {
        let s = |x: [f64; 6]| part_loss(x.map(Some));
        assert_eq!(s([1.0, 0.0, 0.35, 1.0, 1.0, 0.65]), Some((0.35, true, true)));
        assert_eq!(s([1.0, 1.0, 0.65, 1.0, 0.0, 0.35]), Some((0.35, false, true)));
        assert_eq!(s([2.0, 0.0, 0.40, 2.0, 1.0, 0.60]), Some((0.40, true, false)));
        assert_eq!(s([1.0, 1.0, 0.61, 2.0, 1.0, 0.39]), None); // a gain
        assert_eq!(s([2.0, 0.0, 0.40, 1.0, 0.0, 0.60]), None); // gone in all cells
        assert_eq!(part_loss([Some(1.0), Some(1.0), Some(1.0), None, None, None]), None);
    }
}
