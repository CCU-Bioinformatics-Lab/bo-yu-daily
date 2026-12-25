//! few <set> <jobs> <seed,…>：只產生 `set` 裡指定的幾棵（步驟、seed、purity 誤差都和 gen 相同）；`<set>/list.tsv` 只列這幾棵。
//! 給很深、整組跑不完的設定用。原本的 gen 鎖住不能改，所以另寫一支。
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

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (set, jobs): (&str, usize) = (&a[0], a[1].parse().unwrap());
    let seed: Vec<u64> = a[2].split(',').map(|x| x.parse().unwrap()).collect();
    let list = format!("{DATA}/{set}/list.tsv");
    assert!(!Path::new(&list).exists(), "{set} 已經有了");
    let tmp = Mutex::new((0..jobs).map(|i| format!("{DATA}/tmp/few{}_{i}", std::process::id())).collect::<Vec<_>>());
    let rows = parallel(&seed, jobs, |&x| {
        let (s, d) = (spec(set, x), dir(set, x));
        assert!(s.short == 0 && s.min_gap == 0.0, "這支沒有做 short read 與 CCF 差的篩選");
        let w = tmp.lock().unwrap().pop().unwrap();
        let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(command(&s, x, &w)).output().unwrap();
        assert!(o.status.success(), "{x}: {}", String::from_utf8_lossy(&o.stderr));
        convert(&w, &format!("{d}/in")).unwrap();
        tmp.lock().unwrap().push(w);
        blur_purity(&d, &s, x).unwrap();
        let (branch, gap) = describe(&d).unwrap();
        format!("{x}\t{}\t{}\t{}\t{}\t{}\t{gap:.4}\n", s.clones, s.purity, s.snvs, s.alpha, if branch { "branch" } else { "line" })
    });
    fs::write(&list, format!("seed\tclones\tpurity\tsnvs\talpha\tshape\tmin_gap\n{}", rows.concat())).unwrap();
    println!("{set}: {} trees", rows.len());
}
