//! o3a cross <set>:<score 表> …            依 purity × 最難分那對的 CCF 位置，看群數對幾棵
//! o3a strip <set> <前 N 棵> <輸出夾> <tpr> <fpr>  依真值抽每條 read 的來源（腫瘤／正常），只留分類成腫瘤的 read
//! o3a grade <arm 夾的母夾>:<arm> …        對 strip 出來的樹評分
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};
use std::fs;

const OUT: &str = "/bip8_disk/boyu114/main_work/autoexp/20261224/outer_3/a/work/data";

/// 最小 CCF 差那一對：(差, 較大那個的 CCF)
fn closest(set: &str, s: &str) -> (f64, f64) {
    let mut c: Vec<f64> = table(&format!("{DATA}/{set}/s{s}/in/truth_tree.tsv")).unwrap().iter().map(|r| r["true_ccf"].trim().parse().unwrap()).collect();
    c.sort_by(|a, b| b.total_cmp(a));
    c.windows(2).map(|x| (x[0] - x[1], x[0])).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap()
}

fn cross(a: &[String]) {
    for x in a {
        let (set, f) = x.split_once(':').unwrap();
        let info: HashMap<String, Rec> = table(&format!("{DATA}/{set}/list.tsv")).unwrap().into_iter().map(|r| (r["seed"].clone(), r)).collect();
        let mut n: BTreeMap<(String, &str, &str), (usize, usize)> = BTreeMap::new();
        for r in table(f).unwrap() {
            let s = r["unit"].trim_start_matches('s').to_string();
            let i = &info[&s];
            let (g, top) = closest(set, &s);
            let gb = if g < 0.002 { "a <.002" } else if g < 0.02 { "b .002-.02" } else if g < 0.1 { "c .02-.1" } else { "d >=.1" };
            let hb = if top >= 0.9 { "top>=.9" } else if top >= 0.5 { "top .5-.9" } else { "top<.5" };
            let ok = (r["outcome"] == "ok") as usize;
            for h in [hb, "all"] {
                for q in [gb, "e all"] {
                    let e = n.entry((i["purity"].clone(), q, h)).or_default();
                    e.0 += ok;
                    e.1 += 1;
                }
            }
        }
        println!("== {set}");
        for ((p, g, h), (k, t)) in n {
            println!("purity {p}\t{g}\t{h}\t{k}/{t}\t{:.0}%", 100.0 * k as f64 / t as f64);
        }
    }
}

/// read 蓋到的 clone 集合（真值）全部沒突變的細胞比例 = 1 - 聯集 CCF
fn free(cl: &[&str], par: &Parents, ccf: &HashMap<String, f64>) -> f64 {
    let mut u: Vec<&str> = cl.to_vec();
    u.sort();
    u.dedup();
    let up = |c: &str| {
        let (mut v, mut x) = (vec![], c.to_string());
        while let Some(p) = par.get(&x).filter(|p| *p != "root") {
            v.push(p.clone());
            x = p.clone();
        }
        v
    };
    let s: f64 = u.iter().filter(|c| !up(c).iter().any(|p| u.contains(&p.as_str()))).map(|c| ccf[*c]).sum();
    (1.0 - s).max(0.0)
}

fn strip(a: &[String]) {
    let (set, first, out) = (&a[0], a[1].parse::<usize>().unwrap(), &a[2]);
    let (tpr, fpr): (f64, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let list = table(&format!("{DATA}/{set}/list.tsv")).unwrap();
    // 只用真值挑：purity 0.6、最小 CCF 差 0.002–0.1（真的有機會分開、又不是本來就容易）
    let pick: Vec<u64> = list.iter().take(first).filter(|r| r["purity"] == "0.6" && (0.002..0.1).contains(&r["min_gap"].trim().parse::<f64>().unwrap())).map(|r| r["seed"].parse().unwrap()).collect();
    let stat = parallel(&pick, 4, |&s| {
        let (x, z) = (format!("{}/in", dir(set, s)), format!("{OUT}/{out}/s{s}/in"));
        fs::create_dir_all(&z).unwrap();
        let mut r = Rng::new(s ^ 0x03a);
        let rho: f64 = spec(set, s).purity;
        let par = parents(&format!("{x}/truth_tree.tsv")).unwrap();
        let par: Parents = par.into_iter().map(|(k, v)| (k, v.trim().to_string())).collect();
        let ccf: HashMap<String, f64> = table(&format!("{x}/truth_tree.tsv")).unwrap().iter().map(|r| (r["clone"].clone(), r.iter().find(|y| y.0.trim() == "true_ccf").unwrap().1.trim().parse().unwrap())).collect();
        let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        // 這條 read 留不留：先抽來源（條件於真值與樣式的精確分布），再抽分類器的判斷
        let mut stay = |cl: &[&str], any: bool, n: &mut [usize; 4]| {
            let f = rho * free(cl, &par, &ccf);
            let tumour = any || r.unit() < f / (f + 1.0 - rho);
            let k = r.unit() < if tumour { tpr } else { fpr };
            n[tumour as usize * 2 + k as usize] += 1;
            k
        };
        let mut n = [0usize; 4];
        let mut kept: HashMap<String, [usize; 2]> = HashMap::new();
        let mut multi: HashMap<String, [usize; 2]> = HashMap::new();
        let mut reads = String::from("read_id\thap\tsnvs\n");
        for l in fs::read_to_string(format!("{x}/reads.tsv")).unwrap().lines().skip(1) {
            let v: Vec<(&str, usize)> = l.split('\t').nth(2).unwrap().trim().split(',').map(|y| y.split_once(':').unwrap()).map(|(m, b)| (m, b.parse().unwrap())).collect();
            let cl: Vec<&str> = v.iter().map(|y| clone[y.0].as_str()).collect();
            let k = stay(&cl, v.iter().any(|y| y.1 == 1), &mut n);
            for (m, b) in &v {
                multi.entry(m.to_string()).or_default()[*b] += 1;
                kept.entry(m.to_string()).or_default()[*b] += k as usize;
            }
            if k {
                reads += l;
                reads.push('\n');
            }
        }
        let src = fs::read_to_string(format!("{x}/data_hp.tsv")).unwrap();
        let head: Vec<&str> = src.lines().next().unwrap().split('\t').map(|y| y.trim()).collect();
        let col = |c: &str| head.iter().position(|y| *y == c).unwrap();
        let mut o = format!("{}\n", head.join("\t"));
        let given: f64 = src.lines().nth(1).unwrap().split('\t').nth(col("tumour_content")).unwrap().trim().parse().unwrap();
        let left = rho * tpr / (rho * tpr + (1.0 - rho) * fpr);
        let give = (left + given - rho).clamp(0.05, 1.0);
        let (mut all, mut lost) = (0, 0);
        for l in src.lines().skip(1) {
            let mut f: Vec<String> = l.split('\t').map(|y| y.trim().to_string()).collect();
            let h = f[col("snv_hp")].to_lowercase();
            if h == "na" {
                continue;
            }
            all += 1;
            let c = [&format!("ref_{h}"), &format!("alt_{h}")].map(|k| f[col(k)].parse::<usize>().unwrap());
            let m = multi.get(&f[0]).copied().unwrap_or_default();
            let e = kept.entry(f[0].clone()).or_default();
            for b in 0..2 {
                for _ in 0..c[b] - m[b] {
                    e[b] += stay(&[clone[&f[0]].as_str()], b == 1, &mut n) as usize;
                }
            }
            let e = *e;
            if e[1] == 0 {
                lost += 1;
                continue;
            }
            f[col(&format!("ref_{h}"))] = e[0].to_string();
            f[col(&format!("alt_{h}"))] = e[1].to_string();
            f[col("tumour_content")] = format!("{give:.4}");
            o += &format!("{}\n", f.join("\t"));
        }
        let ok = |m: &str| kept.get(m).is_some_and(|c| c[1] > 0);
        fs::write(format!("{z}/data_hp.tsv"), o).unwrap();
        fs::write(format!("{z}/reads.tsv"), exp::mix::trim_reads(&reads, &ok)).unwrap();
        for f in ["pos.tsv", "truth.tsv", "truth_tree.tsv"] {
            fs::copy(format!("{x}/{f}"), format!("{z}/{f}")).unwrap();
        }
        // 檢查：抽出來的腫瘤 read 比例應該是 purity
        (s, (n[2] + n[3]) as f64 / n.iter().sum::<usize>() as f64, left, give, all, lost)
    });
    for x in &stat {
        println!("s{}\ttumour share {:.3}\tleft purity {:.3}\tgiven {:.3}\tSNVs {}\tlost {}", x.0, x.1, x.2, x.3, x.4, x.5);
    }
}

fn grade_all(a: &[String]) {
    // a[0] = 原本那組；a[1..] = <夾>:<arm>（夾開頭是 @ 就讀原本的組）
    let set = &a[0];
    let mut seeds: Vec<String> = fs::read_dir(format!("{OUT}/{}", a[1])).unwrap().map(|x| x.unwrap().file_name().into_string().unwrap()).collect();
    seeds.sort();
    let mut tot = vec![(0, 0, 0, 0); a.len() - 2];
    for s in &seeds {
        let (g, top) = closest(set, &s[1..]);
        let x = format!("{DATA}/{set}/{s}/in");
        let clone: HashMap<String, String> = table(&format!("{x}/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        // 評分一律用原本那組看得到的 SNV，不因為丟 read 而放寬
        let seen: Vec<String> = table(&format!("{x}/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        let full: Parents = parents(&format!("{x}/truth_tree.tsv")).unwrap().into_iter().map(|(k, v)| (k, v.trim().to_string())).collect();
        let mut line = format!("{s}\tgap {g:.4} at {top:.3}");
        for (i, y) in a[2..].iter().enumerate() {
            let (d, arm) = y.split_once(':').unwrap();
            let d = if d == "@" { format!("{DATA}/{set}/{s}/{arm}") } else { format!("{OUT}/{d}/{s}/{arm}") };
            match answer(&d) {
                Ok(ans) => {
                    let q = grade(&clone, &full, &seen, &ans);
                    tot[i].0 += q.k_ok as usize;
                    tot[i].1 += (q.off <= 1) as usize;
                    tot[i].2 += q.tree_ok as usize;
                    tot[i].3 += 1;
                    line += &format!("\t{} {}/{}", if q.k_ok { "ok" } else { "--" }, q.k, q.k5);
                }
                Err(_) => line += "\tnone",
            }
        }
        println!("{line}");
    }
    for (y, t) in a[2..].iter().zip(&tot) {
        println!("{y}\tK right {}/{}\toff<=1 {}\ttree {}", t.0, t.3, t.1, t.2);
    }
}

/// 同時跑 `jobs` 個 bayes（每棵一個行程）
fn run(a: &[String]) {
    let jobs: usize = a[1].parse().unwrap();
    let mut w = vec![];
    for d in a[2].split(',') {
        let mut v: Vec<String> = fs::read_dir(format!("{OUT}/{d}")).unwrap().map(|x| x.unwrap().path().display().to_string()).collect();
        v.sort();
        w.push(v);
    }
    // 兩種做法交錯，時間不夠時還是成對
    let n = w[0].len();
    let w: Vec<String> = (0..n).flat_map(|i| w.iter().map(move |v| v[i].clone())).collect();
    let r = parallel(&w, jobs, |p| {
        let o = std::process::Command::new(&a[0]).args([p.as_str(), "t1", "1"]).args(&a[3..]).output().unwrap();
        format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
    });
    r.iter().for_each(|x| print!("{x}"));
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a[0].as_str() {
        "cross" => cross(&a[1..]),
        "strip" => strip(&a[1..]),
        "run" => run(&a[1..]),
        "grade" => grade_all(&a[1..]),
        x => panic!("{x}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn free_cells() {
        // 1 -> 2 -> 3，1 -> 4：蓋到 2、3 的 read 全沒突變 = 不在 2 裡；蓋到 2、4 = 不在 2 也不在 4 裡
        let p: Parents = [("1", "root"), ("2", "1"), ("3", "2"), ("4", "1")].iter().map(|x| (x.0.to_string(), x.1.to_string())).collect();
        let c: HashMap<String, f64> = [("1", 1.0), ("2", 0.5), ("3", 0.2), ("4", 0.3)].iter().map(|x| (x.0.to_string(), x.1)).collect();
        assert!((free(&["2", "3"], &p, &c) - 0.5).abs() < 1e-12);
        assert!((free(&["2", "4"], &p, &c) - 0.2).abs() < 1e-12);
        assert!(free(&["1", "3"], &p, &c) < 1e-12);
    }
}
