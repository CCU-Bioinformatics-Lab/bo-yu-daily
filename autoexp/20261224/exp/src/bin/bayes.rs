//! bayes <set,… 或資料夾的絕對路徑> <arm> [jobs] [--particles N] [--sweeps N] [--reps N] [--kmax N] [--short] [--singles] [--trunk-free] [--sim-prior] [--eps X] [--first N] [--purity-sd X] [--min-snvs N] [--median] [--joint-seen] [--raw-share] [--near X] [--dropout] [--drop-mean X --drop-sd Y]
//! 對每個群數積分掉樹、CCF、群大小，選後驗最大的群數。寫 `<arm>/clusters.tsv`、`tree.tsv`、`post.tsv`。
//! `--drop-mean X --drop-sd Y`：漏讀率用外部量到的值（hgdrop 從生殖系 het 量），取代 `--dropout`。
//! `--dropout`：每個 SNV 有自己的漏讀率（細胞有突變、read 沒讀到），分布從同一份讀數估；只適用 purity 接近 1 的樣本。
//! `--tail N`：多一個中性尾巴成分；N＝找 SNV 時至少要幾條突變 read。答案的群數只數 clone，尾巴的 SNV 不寫進 clusters.tsv。
//! `--retry N --from ARM`：先看 ARM 已算好的 post.tsv；第一名和第二名的對數證據差 ≥ 兩次重複的差就照抄，否則每個群數重複 N 次重算。
//! `--raw-share`：群大小的先驗放在「被看到之前」，再乘上看得到的機率。
//! `--near X`：選「剛好這個群數的機率 ＋ X ×（差一群以內的機率）」最大的群數。
//! `--draws`：另外寫 `draws.tsv`：後驗樣本的權重，和主幹以外每一群（≥ `--min-snvs` 個 SNV）的 CCF。
//! `--min-seen N`：SNV 至少要 N 條突變 read 才會被收進來（只有一段定序時用；不能和 --joint-seen 一起）。
//! `--joint-seen`：相連的 SNV「一起被看到」的機率用聯合機率，不逐個相乘。
//! `--median`：答後驗的中位數，不是機率最大的群數（要配 `--min-snvs`）。
//! 上限：`--kmin 3 --kmax 5 --sim-prior`（群數範圍、主幹 SNV 數、clone 比例的 α 都照模擬設定；只供量上限）。
use exp::mix::*;
use exp::sets::*;
use exp::smc::*;
use exp::*;
use std::{fs, path::Path};

struct Args {
    o: Opt,
    short: bool,
    eps: f64,
    first: usize,
    purity_sd: f64,
    min_snvs: usize,
    singles: bool,
    sim: bool,
    median: bool,
    joint: bool,
    dropout: bool,
    drop: (f64, f64),
    raw: bool,
    near: f64,
    tail: usize,
    least: usize,
    side: usize,
    draws: bool,
    retry: usize,
    from: String,
}

/// 第一名和第二名的對數證據差，是否不小於這兩個群數各自「重複之間的差」。
fn settled(post: &str) -> bool {
    let mut v: Vec<(f64, f64)> = post.lines().skip(1).filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect::<Vec<_>>()).map(|f| (f[1].parse().unwrap(), f[2].parse().unwrap())).collect();
    v.sort_by(|a, b| b.0.total_cmp(&a.0));
    v.len() < 2 || v[0].0 - v[1].0 >= v[0].1.max(v[1].1)
}

/// 累積機率第一次到一半的位置。
fn median(p: &[f64]) -> Option<usize> {
    let half = p.iter().sum::<f64>() / 2.0;
    let mut s = 0.0;
    p.iter().position(|x| {
        s += x;
        s >= half
    })
}

fn one(set: &str, seed: u64, arm: &str, a: &Args) -> Res<f64> {
    // 絕對路徑＝單獨一個資料夾（真實資料）
    let w = if set.starts_with('/') { set.to_string() } else { dir(set, seed) };
    let o = format!("{w}/{arm}");
    if Path::new(&format!("{o}/clusters.tsv")).exists() {
        return Ok(0.0);
    }
    let t0 = std::time::Instant::now();
    fs::create_dir_all(&o).map_err(|e| e.to_string())?;
    if a.retry > 0 {
        let old = format!("{w}/{}", a.from);
        let post = fs::read_to_string(format!("{old}/post.tsv")).map_err(|e| format!("{old}: {e}"))?;
        if settled(&post) {
            for f in ["post.tsv", "tree.tsv", "clusters.tsv"] {
                fs::copy(format!("{old}/{f}"), format!("{o}/{f}")).map_err(|e| e.to_string())?;
            }
            return Ok(0.0);
        }
    }
    let mut d = load(&format!("{w}/in"), a.short, a.eps, a.singles)?;
    d.purity_sd = a.purity_sd;
    d.joint = a.joint;
    d.raw = a.raw;
    let own: Vec<(usize, usize)> = d.pre.as_deref().unwrap_or(&d).key.iter().map(|x| (x.0, x.1)).collect();
    let drop = if a.drop.0 > 0.0 { a.drop } else if a.dropout && d.purity >= 0.95 { dropout_from(&own) } else { (0.0, 0.0) };
    if drop.0 > 0.0 {
        d.set_dropout(drop.0, drop.1);
    }
    assert!(d.how.is_empty() == (a.side == 0), "有 side 欄的資料要配 --side N，反過來也是");
    if a.side > 0 {
        let how = d.how.clone();
        d.set_two_ways(a.side, &how);
    }
    if a.least > 1 {
        d.set_least(a.least);
    }
    if a.tail > 0 {
        let first = d.found.clone();
        d.set_tail(a.tail, &first);
    }
    if let Some(p) = d.pre.as_mut() {
        p.purity_sd = a.purity_sd;
        p.raw = a.raw;
    }
    let mut o2 = Opt { seed, ..a.o };
    if a.retry > 0 {
        o2.reps = a.retry;
    }
    if a.sim {
        // 主幹剛好一半的 SNV，除以看得到的 SNV 數
        let i = table(&format!("{DATA}/{set}/list.tsv"))?.into_iter().find(|r| r["seed"] == seed.to_string()).unwrap();
        o2.alpha = i["alpha"].parse().unwrap();
        o2.trunk = Trunk::Fixed((i["snvs"].parse::<f64>().unwrap() / 2.0 / d.len() as f64).min(0.999));
    }
    let f = fit(&d, &o2);
    let post = f.posterior();
    let k = f.z[(0..post.len()).max_by(|&x, &y| post[x].total_cmp(&post[y])).unwrap()].0;
    let mut s = String::from("k\tlnz\tspread\tpost\ttop_shape_share\n");
    for ((q, z, sp), p) in f.z.iter().zip(&post) {
        s += &format!("{q}\t{z:.3}\t{sp:.3}\t{p:.4}\t{:.3}\n", f.best(*q).1);
    }
    // --min-snvs：答「有 ≥ N 個 SNV 的群有幾個」，不是模型的群數
    let mut seen = if a.min_snvs > 0 { f.seen(&d, a.min_snvs, seed) } else { vec![] };
    seen.sort_by_key(|x| x.0);
    // 沒開 `--near` 時 X = 0，就是機率最大的群數
    let gain = |i: usize| seen[i].1 + a.near * seen.iter().filter(|x| x.0.abs_diff(seen[i].0) <= 1).map(|x| x.1).sum::<f64>();
    let pick = if a.median { median(&seen.iter().map(|x| x.1).collect::<Vec<_>>()) } else { (0..seen.len()).max_by(|&x, &y| gain(x).total_cmp(&gain(y))) };
    let (k, t) = match pick.map(|i| &seen[i]) {
        Some((k, _, t)) => (*k, t.clone()),
        None => (k, f.best(k).0.clone()),
    };
    let t = &t;
    seen.iter().for_each(|x| s += &format!("# seen\t{}\t{:.4}\n", x.0, x.1));
    let mut z = d.labels(t);
    // 後驗支持的群數裡，若某群沒有任何 SNV 把它當第一名，把最像它的那個 SNV 給它
    for j in 0..k {
        if !z.contains(&j) {
            let c = t.vaf()[j];
            let i = (0..d.len()).filter(|&i| z.iter().filter(|x| **x == z[i]).count() > 1).max_by(|&x, &y| d.fits(x, c).total_cmp(&d.fits(y, c))).unwrap();
            z[i] = j;
        }
    }
    s += &format!("# split\t{}\n# dropout\t{:.4}\t{:.4}\n", d.split, drop.0, drop.1);
    s += &format!("# purity\t{:.4}\t{:.4}\n", d.purity, t.rho);
    if t.w.len() > k {
        s += &format!("# tail\t{:.4}\t{}\n", t.w[k], z.iter().filter(|x| **x == k).count());
    }
    s += &format!("# secs\t{:.1}\n", t0.elapsed().as_secs_f64());
    fs::write(format!("{o}/post.tsv"), s).map_err(|e| e.to_string())?;
    if a.draws {
        let s: String = f.draws(&d, a.min_snvs.max(1), seed).iter().map(|(w, c)| format!("{w:.3e}\t{}\n", c.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(","))).collect();
        fs::write(format!("{o}/draws.tsv"), format!("weight\tccf\n{s}")).map_err(|e| e.to_string())?;
    }
    let ccf = t.ccf();
    let w = d.share(t, &t.vaf());
    let rows: String = (0..k).map(|j| format!("{j}\t{}\t{:.4}\t{:.4}\n", if t.par[j] == ROOT { "root".into() } else { t.par[j].to_string() }, ccf[j], w[j])).collect();
    fs::write(format!("{o}/tree.tsv"), format!("clone\tparent\tccf\tshare\n{rows}")).map_err(|e| e.to_string())?;
    let rows: String = d.names.iter().zip(&z).filter(|x| *x.1 < k).map(|(m, j)| format!("{m}\t{j}\n")).collect();
    fs::write(format!("{o}/clusters.tsv"), format!("mutation_id\tcluster_id\n{rows}")).map_err(|e| e.to_string())?;
    Ok(t0.elapsed().as_secs_f64())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    const KNOWN: [&str; 27] = ["--side", "--draws", "--min-seen", "--tail", "--retry", "--from", "--drop-mean", "--drop-sd", "--dropout", "--raw-share", "--near", "--joint-seen", "--particles", "--sweeps", "--reps", "--kmin", "--kmax", "--short", "--singles", "--trunk-free", "--sim-prior", "--eps", "--first", "--purity-sd", "--min-snvs", "--median", "--help"];
    if let Some(x) = a.iter().find(|x| x.starts_with("--") && !KNOWN.contains(&x.as_str())) {
        panic!("unknown option {x}");
    }
    let val = |n: &str, d: f64| a.iter().position(|x| x == n).map_or(d, |i| a[i + 1].parse().unwrap());
    let has = |n: &str| a.iter().any(|x| x == n);
    let o = Opt { particles: val("--particles", 200.0) as usize, sweeps: val("--sweeps", 2.0) as usize, kmin: val("--kmin", 1.0) as usize, kmax: val("--kmax", 7.0) as usize, reps: val("--reps", 2.0) as usize, seed: 0, trunk: if has("--trunk-free") { Trunk::Free } else { Trunk::Same }, tail: val("--tail", 0.0) > 0.0, alpha: 1.0 };
    let g = Args { o, short: has("--short"), eps: val("--eps", 1e-6), first: val("--first", 1e9) as usize, purity_sd: val("--purity-sd", PURITY_SD), min_snvs: val("--min-snvs", 0.0) as usize, singles: has("--singles"), sim: has("--sim-prior"), median: has("--median"), joint: has("--joint-seen"), dropout: has("--dropout"), drop: (val("--drop-mean", 0.0), val("--drop-sd", 0.0)), raw: has("--raw-share"), near: val("--near", 0.0), tail: val("--tail", 0.0) as usize, least: val("--min-seen", 1.0) as usize, side: val("--side", 0.0) as usize, draws: has("--draws"), retry: val("--retry", 0.0) as usize, from: a.iter().position(|x| x == "--from").map_or(String::new(), |i| a[i + 1].clone()) };
    let jobs: usize = a.get(2).and_then(|x| x.parse().ok()).unwrap_or(40);
    for set in a[0].split(',') {
        let mut s = if set.starts_with('/') { vec![1] } else { seeds(set).unwrap() };
        s.truncate(g.first);
        let t = std::time::Instant::now();
        let r = parallel(&s, jobs, |x| one(set, *x, &a[1], &g).map_err(|e| format!("{x}: {e}")));
        let bad: Vec<&String> = r.iter().filter_map(|x| x.as_ref().err()).collect();
        let mut sec: Vec<f64> = r.iter().filter_map(|x| x.as_ref().ok()).copied().collect();
        sec.sort_by(f64::total_cmp);
        println!("{set} {}: {} trees, {} failed {bad:?}, {:.0} s; per tree median {:.1} s, max {:.1} s", a[1], s.len(), bad.len(), t.elapsed().as_secs_f64(), sec[sec.len() / 2], sec[sec.len() - 1]);
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn settled_needs_a_margin_above_the_noise() {
        let h = "k\tlnz\tspread\tpost\ttop\n";
        assert!(super::settled(&format!("{h}1\t-50.0\t0.0\t0\t1\n2\t-10.0\t0.5\t0.9\t1\n3\t-12.0\t1.9\t0.1\t1\n# seen\t2\t0.9\n")));
        assert!(!super::settled(&format!("{h}2\t-10.0\t0.5\t0.9\t1\n3\t-12.0\t2.1\t0.1\t1\n")));
    }
    #[test]
    fn median_group_count() {
        // 0.4、0.25、0.35：最大的是第 0 個，中位數是第 1 個
        assert_eq!(super::median(&[0.4, 0.25, 0.35]), Some(1));
        assert_eq!(super::median(&[0.6, 0.4]), Some(0));
        assert_eq!(super::median(&[]), None);
    }
}
