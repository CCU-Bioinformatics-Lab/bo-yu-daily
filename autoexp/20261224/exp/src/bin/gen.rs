//! gen <set,…> [jobs]：產生一組評估資料（模擬＋轉檔），寫 `<set>/list.tsv`；已存在就不重做、不覆蓋。
//! 模擬器的原始輸出寫在每條執行緒重複使用的暫存夾，要看時用同樣指令（seed 固定）重產。
use exp::sets::*;
use exp::*;
use std::sync::Mutex;
use std::{fs, path::Path, process::Command};

/// 真值樹的摘要：有沒有分支，與任兩個 clone 的最小 CCF 差。
fn describe(d: &str) -> Res<(bool, f64)> {
    let f = format!("{d}/in/truth_tree.tsv");
    let t = parents(&f)?;
    let mut c: Vec<f64> = table(&f)?.iter().map(|r| r["true_ccf"].parse().unwrap()).collect();
    c.sort_by(|a, b| b.total_cmp(a));
    let gap = c.windows(2).map(|x| x[0] - x[1]).fold(1.0, f64::min);
    Ok((t.values().any(|p| p != "root" && t.values().filter(|q| *q == p).count() > 1), gap))
}

fn poisson(mean: f64, r: &mut Rng) -> usize {
    let (mut t, mut n) = (r.exp(), 0);
    while t < mean {
        t += r.exp();
        n += 1;
    }
    n
}

/// 同樣本 short read：沒有 HP，alt 的期望比例 = purity × CCF ÷ 2（拷貝數 1+1）。
fn short_reads(d: &str, s: &Spec, seed: u64) -> Res<()> {
    let mut r = Rng::new(seed.wrapping_mul(31) + 7 + s.redraw);
    let mut o = String::from("mutation_id\tref\talt\n");
    for x in table(&format!("{d}/in/truth.tsv"))? {
        let p = x["true_ccf"].parse::<f64>().unwrap() * s.purity / 2.0;
        let n = poisson(s.short as f64, &mut r);
        let a = (0..n).filter(|_| r.unit() < p).count();
        o += &format!("{}\t{}\t{a}\n", x["mutation_id"], n - a);
    }
    fs::write(format!("{d}/in/short.tsv"), o).map_err(|e| e.to_string())
}

/// 把方法讀到的 purity（tumour_content）改成「真值＋常態誤差」，限制在 0.05–1。
fn blur_purity(d: &str, s: &Spec, seed: u64) -> Res<()> {
    let p = (s.purity + s.purity_error * Rng::new(seed.wrapping_mul(17) + 5).normal()).clamp(0.05, 1.0);
    for f in ["data_hp.tsv", "data.tsv"] {
        let f = format!("{d}/in/{f}");
        let Ok(t) = fs::read_to_string(&f) else { continue };
        let mut o = String::new();
        let mut at = 0;
        for (i, l) in t.lines().enumerate() {
            let mut c: Vec<String> = l.split('\t').map(String::from).collect();
            if i == 0 {
                at = c.iter().position(|x| x == "tumour_content").ok_or("no tumour_content")?;
            } else {
                c[at] = format!("{p:.4}");
            }
            o += &(c.join("\t") + "\r\n");
        }
        fs::write(&f, o).map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// 產生一棵；CCF 差不夠大的回傳 None。
fn one(set: &str, seed: u64, tmp: &Mutex<Vec<String>>) -> Res<Option<String>> {
    let (s, d) = (spec(set, seed), dir(set, seed));
    let w = tmp.lock().unwrap().pop().unwrap();
    let r = (|| {
        let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(command(&s, seed, &w)).output().map_err(|e| e.to_string())?;
        if !o.status.success() {
            return Err(format!("{seed} refused: {}", String::from_utf8_lossy(&o.stderr).chars().take(150).collect::<String>()));
        }
        let probe = if s.min_gap > 0.0 { format!("{w}/probe") } else { d.clone() };
        convert(&w, &format!("{probe}/in"))?;
        let (branch, gap) = describe(&probe)?;
        if gap < s.min_gap {
            return Ok(None);
        }
        if probe != d {
            convert(&w, &format!("{d}/in"))?;
        }
        if s.purity_error > 0.0 {
            blur_purity(&d, &s, seed)?;
        }
        if s.short > 0 {
            short_reads(&d, &s, seed)?;
        }
        Ok(Some(format!("{seed}\t{}\t{}\t{}\t{}\t{}\t{gap:.4}", s.clones, s.purity, s.snvs, s.alpha, if branch { "branch" } else { "line" })))
    })();
    tmp.lock().unwrap().push(w);
    r
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(1).map_or(40, |x| x.parse().unwrap());
    let tmp = Mutex::new((0..jobs).map(|i| format!("{DATA}/tmp/sim{}_{i}", std::process::id())).collect::<Vec<_>>());
    for set in a[0].split(',') {
        let list = format!("{DATA}/{set}/list.tsv");
        if Path::new(&list).exists() {
            println!("{set}: already there");
            continue;
        }
        let (first, want) = base(set.split('.').next().unwrap());
        let (mut rows, mut at, mut bad) = (vec![], first, 0);
        while rows.len() < want && at < first + 40 * want as u64 {
            let z: Vec<u64> = (at..at + (want - rows.len()).max(jobs) as u64).collect();
            at += z.len() as u64;
            for r in parallel(&z, jobs, |x| one(set, *x, &tmp)) {
                match r {
                    Ok(Some(l)) => rows.push(l),
                    Ok(None) => {}
                    Err(e) => {
                        bad += 1;
                        println!("{set}: {e}")
                    }
                }
            }
        }
        rows.truncate(want);
        fs::write(&list, format!("seed\tclones\tpurity\tsnvs\talpha\tshape\tmin_gap\n{}\n", rows.join("\n"))).unwrap();
        println!("{set}: {} trees, seeds {first}..{}, {bad} refused", rows.len(), at - 1);
    }
}
