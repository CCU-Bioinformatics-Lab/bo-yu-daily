//! origin table <set:arm> …              群數對的比例，依 purity × 最小 CCF 差
//! origin make <set> <前 N 棵> <標籤> <TPR> <FPR>   purity 0.6 的樹：模擬「read 來自腫瘤或正常細胞」的分類器，只留判成腫瘤的 read
//!   TPR＝腫瘤 read 判成腫瘤的比例，FPR＝正常 read 判成腫瘤的比例。真值只用來決定每條 read 的來源，不給方法。
//! origin grade <set> <前 N 棵> <標籤>    和同一批樹的 t1 配對比較
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
use std::fs;

const W: &str = "/bip8_disk/boyu114/main_work/autoexp/20261224/outer_3/c/work/data";
const GAP: [f64; 5] = [0.0, 0.02, 0.05, 0.1, 1.1];

fn bin(g: f64) -> usize {
    GAP.iter().rposition(|e| g >= *e).unwrap().min(3)
}

fn score(set: &str, seed: u64, ans: &str) -> Option<(bool, i64, bool)> {
    let d = dir(set, seed);
    let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).ok()?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
    let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).ok()?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
    let full = parents(&format!("{d}/in/truth_tree.tsv")).ok()?;
    let s = grade(&clone, &full, &seen, &answer(ans).ok()?);
    Some((s.k_ok, s.k as i64 - s.k5 as i64, s.tree_ok))
}

fn info(set: &str) -> Vec<(u64, f64, f64, String)> {
    table(&format!("{DATA}/{set}/list.tsv")).unwrap().iter().map(|r| (r["seed"].parse().unwrap(), r["purity"].parse().unwrap(), r["min_gap"].parse().unwrap(), r["clones"].clone())).collect()
}

fn tabulate(x: &str) {
    let (set, arm) = x.split_once(':').unwrap();
    let l = info(set);
    let r = parallel(&l, 4, |i| score(set, i.0, &format!("{}/{arm}", dir(set, i.0))));
    for p in [1.0, 0.6] {
        let mut n = [(0, 0); 4];
        let (mut few, mut many) = (0, 0);
        for (i, s) in l.iter().zip(&r) {
            if let (true, Some(s)) = (i.1 == p, s) {
                let b = &mut n[bin(i.2)];
                b.0 += s.0 as usize;
                b.1 += 1;
                few += (!s.0 && s.1 < 0) as usize;
                many += (!s.0 && s.1 > 0) as usize;
            }
        }
        let t = n.iter().fold((0, 0), |s, x| (s.0 + x.0, s.1 + x.1));
        println!("{set}:{arm}\tpurity {p}\t{}/{}\t{}\tfew {few}\tmany {many}", t.0, t.1, n.iter().map(|x| format!("{}/{}", x.0, x.1)).collect::<Vec<_>>().join("\t"));
    }
}

/// 每個 clone 帶有哪些祖先突變：回傳 (clone, 自己的細胞比例, 祖先含自己)
fn cells(tree: &str) -> Vec<(f64, Vec<String>)> {
    let t = table(tree).unwrap();
    let ccf: HashMap<&str, f64> = t.iter().map(|r| (r["clone"].trim(), r["true_ccf"].trim().parse().unwrap())).collect();
    let up: HashMap<&str, &str> = t.iter().map(|r| (r["clone"].trim(), r["parent"].trim())).collect();
    ccf.iter()
        .map(|(c, f)| {
            let kids: f64 = up.iter().filter(|x| x.1 == c).map(|x| ccf[x.0]).sum();
            let (mut a, mut x) = (vec![], *c);
            while x != "root" {
                a.push(x.to_string());
                x = up[x];
            }
            ((f - kids).max(0.0), a)
        })
        .collect()
}

fn make(set: &str, seed: u64, tag: &str, tpr: f64, fpr: f64, rho: f64) {
    let x = format!("{}/in", dir(set, seed));
    let z = format!("{W}/{tag}/s{seed}/in");
    fs::create_dir_all(&z).unwrap();
    let mut r = Rng::new(seed ^ 0x0716);
    let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|q| (q["mutation_id"].clone(), q["clone"].clone())).collect();
    let cell = cells(&format!("{x}/truth_tree.tsv"));
    let tot: f64 = cell.iter().map(|c| c.0).sum();
    // 沒有任何突變的 read 來自正常細胞的機率
    let normal = |m: &[&str]| {
        let none: f64 = cell.iter().filter(|c| m.iter().all(|m| !c.1.contains(&clone[*m]))).map(|c| c.0).sum::<f64>() / tot;
        (1.0 - rho) / (1.0 - rho + rho * none)
    };
    let mut kept = |m: &[&str], alt: bool| {
        let n = !alt && r.unit() < normal(m);
        r.unit() < if n { fpr } else { tpr }
    };
    let t = table(&format!("{x}/data_hp.tsv")).unwrap();
    let mut own: HashMap<String, [i64; 2]> = HashMap::new();
    let mut multi: HashMap<String, [i64; 2]> = HashMap::new();
    let text = fs::read_to_string(format!("{x}/reads.tsv")).unwrap();
    let mut reads = String::new();
    for (i, l) in text.lines().enumerate() {
        if i > 0 {
            let v: Vec<(&str, usize)> = l.split('\t').nth(2).unwrap().trim().split(',').map(|y| { let (m, b) = y.split_once(':').unwrap(); (m, b.parse().unwrap()) }).collect();
            let k = kept(&v.iter().map(|y| y.0).collect::<Vec<_>>(), v.iter().any(|y| y.1 == 1));
            for (m, b) in &v {
                multi.entry(m.to_string()).or_default()[*b] += 1;
                own.entry(m.to_string()).or_default()[*b] += k as i64;
            }
            if !k {
                continue;
            }
        }
        reads += l;
        reads.push('\n');
    }
    let hp: HashMap<String, String> = t.iter().map(|q| (q["mutation_id"].clone(), q["snv_hp"].to_lowercase())).collect();
    for q in t.iter().filter(|q| q["snv_hp"] != "NA") {
        let m = q["mutation_id"].as_str();
        for (b, c) in ["ref", "alt"].iter().enumerate() {
            let n = q[&format!("{c}_{}", hp[m])].parse::<f64>().unwrap() as i64 - multi.get(m).map_or(0, |x| x[b]);
            assert!(n >= 0);
            for _ in 0..n {
                own.entry(m.to_string()).or_default()[b] += kept(&[m], b == 1) as i64;
            }
        }
    }
    let ok = |m: &str| own.get(m).is_some_and(|c| c[1] > 0);
    // 給方法的 purity：原本的誤差照比例帶過去，再換算成留下的 read 裡腫瘤的比例
    let src = fs::read_to_string(format!("{x}/data_hp.tsv")).unwrap();
    let head: Vec<&str> = src.lines().next().unwrap().split('\t').map(|y| y.trim()).collect();
    let col = |n: &str| head.iter().position(|y| *y == n).unwrap();
    let mut o = format!("{}\n", head.join("\t"));
    let mut given = 0.0;
    for l in src.lines().skip(1) {
        let mut f: Vec<String> = l.split('\t').map(|y| y.trim().to_string()).collect();
        if !ok(&f[0]) {
            continue;
        }
        let p: f64 = f[col("tumour_content")].parse().unwrap();
        given = (p * tpr / (p * tpr + (1.0 - p) * fpr)).min(1.0);
        f[col("tumour_content")] = format!("{given:.4}");
        let (c, h) = (own[&f[0]], hp[&f[0]].clone());
        f[col(&format!("ref_{h}"))] = c[0].to_string();
        f[col(&format!("alt_{h}"))] = c[1].to_string();
        o += &format!("{}\n", f.join("\t"));
    }
    fs::write(format!("{z}/data_hp.tsv"), o).unwrap();
    for f in ["pos.tsv", "truth.tsv"] {
        let y = fs::read_to_string(format!("{x}/{f}")).unwrap();
        let c = y.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
        fs::write(format!("{z}/{f}"), exp::mix::keep(&y, c, &ok)).unwrap();
    }
    fs::write(format!("{z}/reads.tsv"), exp::mix::trim_reads(&reads, &ok)).unwrap();
    // 主幹 SNV 留下的 read 裡，突變 read 的比例＝實際的有效 purity
    let trunk: Vec<[i64; 2]> = own.iter().filter(|(m, _)| cell.iter().all(|c| c.1.contains(&clone[*m]))).map(|x| *x.1).collect();
    let s = trunk.iter().fold([0, 0], |a, b| [a[0] + b[0], a[1] + b[1]]);
    println!("s{seed}\t{} -> {} SNV\ttrunk alt share {:.4}\tgiven purity {given:.4}", own.len(), own.values().filter(|c| c[1] > 0).count(), s[1] as f64 / (s[0] + s[1]) as f64);
}

/// 最近那對 clone 的 (CCF 差, 平均 CCF)
fn closest(tree: &str) -> (f64, f64) {
    let v: Vec<f64> = table(tree).unwrap().iter().map(|r| r["true_ccf"].trim().parse().unwrap()).collect();
    let mut best = (9.0, 0.0);
    for i in 0..v.len() {
        for j in 0..i {
            let g = (v[i] - v[j]).abs();
            if g < best.0 {
                best = (g, (v[i] + v[j]) / 2.0);
            }
        }
    }
    best
}

/// 群數對的比例，依 purity × 最近那對 clone 的平均 CCF；`first` 棵以內、最小差在 [lo, hi)
fn place(x: &str, first: usize, lo: f64, hi: f64, list: bool) {
    let (set, arm) = x.split_once(':').unwrap();
    let l: Vec<_> = info(set).into_iter().take(first).collect();
    let r = parallel(&l, 4, |i| (score(set, i.0, &format!("{}/{arm}", dir(set, i.0))), closest(&format!("{}/in/truth_tree.tsv", dir(set, i.0)))));
    for p in [1.0, 0.6] {
        let mut n = [(0, 0); 3];
        for (i, (s, c)) in l.iter().zip(&r) {
            if let (true, Some(s)) = (i.1 == p && c.0 >= lo && c.0 < hi, s) {
                let b = &mut n[(c.1 >= 0.3) as usize + (c.1 >= 0.7) as usize];
                b.0 += s.0 as usize;
                b.1 += 1;
                if list && !s.0 {
                    println!("{}\tpurity {p}\tclones {}\tgap {:.4}\tat {:.3}\tK {:+}", i.0, i.3, c.0, c.1, s.1);
                }
            }
        }
        let t = n.iter().fold((0, 0), |s, x| (s.0 + x.0, s.1 + x.1));
        println!("{set}:{arm}\tpurity {p}\t{}/{}\tCCF<0.3 {}/{}\t0.3-0.7 {}/{}\t>=0.7 {}/{}", t.0, t.1, n[0].0, n[0].1, n[1].0, n[1].1, n[2].0, n[2].1);
    }
}

/// 一條 read 對 CCF 的 Fisher 資訊（purity rho、CCF phi），read 帶有常態分數：腫瘤 N(d,1)、正常 N(0,1)。
/// 回傳 (沒有分數, 軟分數, 只留判成腫瘤的 read（門檻 d/2）, 完美)
fn fisher(rho: f64, phi: f64, d: f64) -> [f64; 4] {
    let f = |x: f64, m: f64| (-(x - m) * (x - m) / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt();
    let alt = rho / phi;
    let (mut soft, mut tpr, mut fpr) = (0.0, 0.0, 0.0);
    let h = 0.001;
    for i in 0..24000 {
        let x = -8.0 + h * (i as f64 + 0.5);
        let (t, n) = (f(x, d), f(x, 0.0));
        soft += h * (rho * t).powi(2) / (rho * (1.0 - phi) * t + (1.0 - rho) * n).max(1e-300);
        if x > d / 2.0 {
            tpr += h * t;
            fpr += h * n;
        }
    }
    let hard = alt * tpr + (rho * tpr).powi(2) / (rho * tpr * (1.0 - phi) + (1.0 - rho) * fpr);
    [alt + rho * rho / (1.0 - rho * phi), alt + soft, hard, alt + rho / (1.0 - phi)]
}

/// AUC = Phi(d / sqrt 2) 的反函數（二分法）
fn dprime(auc: f64) -> f64 {
    let cdf = |z: f64| { let h = z / 4000.0; 0.5 + (0..4000).map(|i| { let x = h * (i as f64 + 0.5); h * (-x * x / 2.0).exp() }).sum::<f64>() / (2.0 * std::f64::consts::PI).sqrt() };
    let (mut a, mut b) = (0.0, 10.0);
    for _ in 0..60 {
        let m = (a + b) / 2.0;
        if cdf(m) < auc { a = m } else { b = m }
    }
    a * 2f64.sqrt()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "table" => a[1..].iter().for_each(|x| tabulate(x)),
        "place" => a[5..].iter().for_each(|x| place(x, a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap(), a[4] == "list")),
        "info" => {
            println!("phi\tAUC\tnone\tsoft\thard\tperfect\t(相對於同樣條數、purity 1 的資訊)");
            for phi in [0.97, 0.9, 0.5, 0.1] {
                let top = 1.0 / phi + 1.0 / (1.0 - phi);
                for auc in [0.93, 0.97, 0.99, 0.999] {
                    let v = fisher(0.6, phi, dprime(auc));
                    println!("{phi}\t{auc}\t{}", v.map(|x| format!("{:.3}", x / top)).join("\t"));
                }
            }
        }
        "make" => {
            let first: usize = a[2].parse().unwrap();
            let (tpr, fpr) = (a[4].parse().unwrap(), a[5].parse().unwrap());
            let l: Vec<_> = info(&a[1]).into_iter().take(first).filter(|i| i.1 == 0.6).collect();
            parallel(&l, 4, |i| make(&a[1], i.0, &a[3], tpr, fpr, 0.6));
        }
        "grade" => {
            let first: usize = a[2].parse().unwrap();
            let (mut b, mut c) = (0, 0);
            println!("seed\tclones\tmin_gap\tt1 K-truth\t{} K-truth\ttree t1\ttree new", a[3]);
            for i in info(&a[1]).into_iter().take(first).filter(|i| i.1 == 0.6) {
                let x = score(&a[1], i.0, &format!("{}/t1", dir(&a[1], i.0)));
                let y = score(&a[1], i.0, &format!("{W}/{}/s{}/t1", a[3], i.0));
                if let (Some(x), Some(y)) = (x, y) {
                    b += (!x.0 && y.0) as usize;
                    c += (x.0 && !y.0) as usize;
                    println!("{}\t{}\t{:.4}\t{}{:+}\t{}{:+}\t{}\t{}", i.0, i.3, i.2, x.0, x.1, y.0, y.1, x.2, y.2);
                }
            }
            println!("better {b}\tworse {c}");
        }
        x => panic!("{x}"),
    }
}
