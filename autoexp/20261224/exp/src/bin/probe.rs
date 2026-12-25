//! probe <twin|k1|trunk80|tail[:組:θ]|m3[:組]|more:倍數> <輸出組> <前 N 棵> [jobs]
//! 審查用的對照資料。同一批 dev.pe4 的樹、同樣的 purity（含誤差）、40×、20 kb、每 Mb 5 個 SNV、無讀錯。
//! twin：把 CCF 最近的一對 clone 併成一個（少一群的雙胞胎），SNV 總數不變。k1：只有主幹。trunk80：主幹占 80% 的 SNV，子群等比例縮小。
//! more:X：每個 clone 的標記數乘 X、同一段基因組（密度也乘 X）；用來模擬把 indel 也當標記。
//! tail：加中性尾巴（θ = 2，CCF 下限 0.005），輸出 `<組>.on`、`<組>.off`（同一批 read，拿掉尾巴的 SNV）。m3：dev.pe4 只留自己 HP 上 ≥ 3 條突變 read 的 SNV。
use exp::mix::{keep, trim_reads};
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
use std::{fs, process::Command, sync::Mutex};

const LOW: f64 = 0.005;


#[derive(Clone, Debug, PartialEq)]
struct Node {
    id: String,
    up: String,
    ccf: f64,
    snvs: usize,
}

/// 併掉 CCF 最近的一對：親子併進親；不是親子就拿掉沒有子代的那個。兩個都有子代就 None。
fn merge(t: &[Node]) -> Option<Vec<Node>> {
    let pairs = (0..t.len()).flat_map(|i| (0..i).map(move |j| (j, i)));
    let (i, j) = pairs.min_by(|a, b| (t[a.0].ccf - t[a.1].ccf).abs().total_cmp(&(t[b.0].ccf - t[b.1].ccf).abs()))?;
    let leaf = |k: usize| !t.iter().any(|x| x.up == t[k].id);
    let (stay, go) = if t[j].up == t[i].id { (i, j) } else if t[i].up == t[j].id { (j, i) } else if leaf(i) { (j, i) } else if leaf(j) { (i, j) } else { return None };
    let mut o = t.to_vec();
    o[stay].snvs += t[go].snvs;
    o.iter_mut().filter(|x| x.up == t[go].id).for_each(|x| x.up = t[stay].id.clone());
    o.remove(go);
    Some(o)
}

/// 主幹占 80%，其他等比例縮小（每個 clone 至少 1 個），總數不變。
fn trunk80(t: &[Node]) -> Vec<Node> {
    let all: usize = t.iter().map(|x| x.snvs).sum();
    let sub: usize = t.iter().filter(|x| x.up != "root").map(|x| x.snvs).sum();
    let mut o = t.to_vec();
    o.iter_mut().filter(|x| x.up != "root").for_each(|x| x.snvs = ((x.snvs as f64 * 0.2 * all as f64 / sub as f64).round() as usize).max(1));
    let rest: usize = o.iter().filter(|x| x.up != "root").map(|x| x.snvs).sum();
    o.iter_mut().filter(|x| x.up == "root").for_each(|x| x.snvs = all - rest);
    o
}

fn poisson(mean: f64, r: &mut Rng) -> usize {
    let (mut t, mut n) = (r.exp(), 0);
    while t < mean {
        t += r.exp();
        n += 1;
    }
    n
}

/// 一個 clone 自己的細胞比例 p 裡，尾巴 SNV 的 CCF（密度 1/x²），由大到小；每個掛在還裝得下它的細胞群底下。
fn tail(p: f64, th: f64, r: &mut Rng) -> Vec<(Option<usize>, f64)> {
    if p <= LOW {
        return vec![];
    }
    let top = p * 0.999;
    let mut v: Vec<f64> = (0..poisson(th * p * (1.0 / LOW - 1.0 / top), r)).map(|_| 1.0 / (1.0 / LOW - r.unit() * (1.0 / LOW - 1.0 / top))).collect();
    v.sort_by(|a, b| b.total_cmp(a));
    let (mut left, mut out) = (vec![p * 0.9995], vec![]);
    for x in v {
        let fit: Vec<usize> = (0..left.len()).filter(|i| left[*i] >= x).collect();
        let i = fit[r.below(fit.len())];
        left[i] -= x;
        left.push(x);
        out.push((i.checked_sub(1), x));
    }
    out
}

/// 只留 `ok` 的 SNV，purity 欄改成 `given`；pairs 兩端都要留下。
fn copy(from: &str, to: &str, ok: &dyn Fn(&str) -> bool, given: &str) {
    fs::create_dir_all(to).unwrap();
    let read = |f: &str| fs::read_to_string(format!("{from}/{f}")).unwrap();
    for f in ["data_hp.tsv", "data.tsv", "pos.tsv", "truth.tsv"] {
        let t = read(f);
        let head: Vec<&str> = t.lines().next().unwrap().split('\t').map(str::trim).collect();
        let at = head.iter().position(|x| *x == "tumour_content");
        let t = keep(&t, 0, ok);
        let t: String = t.lines().enumerate().map(|(n, l)| l.trim_end().split('\t').enumerate().map(|(c, x)| if n > 0 && Some(c) == at { given } else { x }).collect::<Vec<_>>().join("\t") + "\n").collect();
        fs::write(format!("{to}/{f}"), t).unwrap();
    }
    let p = read("pairs.tsv");
    let p: String = p.lines().enumerate().filter(|(i, l)| *i == 0 || l.split('\t').take(2).all(|m| ok(m))).map(|x| format!("{}\n", x.1.trim_end())).collect();
    fs::write(format!("{to}/pairs.tsv"), p).unwrap();
    fs::write(format!("{to}/reads.tsv"), trim_reads(&read("reads.tsv"), ok)).unwrap();
    for f in ["segments.tsv", "truth_tree.tsv"] {
        fs::write(format!("{to}/{f}"), read(f)).unwrap();
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mode, name, first) = (a[0].as_str(), a[1].as_str(), a[2].parse::<usize>().unwrap());
    let times: f64 = mode.strip_prefix("more:").map_or(1.0, |x| x.parse().unwrap());
    let jobs: usize = a.get(3).map_or(8, |x| x.parse().unwrap());
    // m3:組 ＝從哪一組篩（不寫就是 dev.pe4）
    // tail:組:θ ＝用哪一組的樹、尾巴多強（不寫就是 dev.pe4、2）
    let part: Vec<&str> = mode.split(':').collect();
    let from = if ["m3", "tail"].contains(&part[0]) && part.len() > 1 { part[1] } else { "dev.pe4" };
    let theta: f64 = if part[0] == "tail" { part.get(2).map_or(2.0, |x| x.parse().unwrap()) } else { 0.0 };
    let mode = if part[0] == "tail" { "tail" } else { mode };
    let deep = format!("{}.r1.d1000.l100.pe4", from.strip_suffix(".pe4").unwrap_or(from));
    let info = table(&format!("{DATA}/{from}/list.tsv")).unwrap();
    let pool = Mutex::new((0..jobs).map(|i| format!("{DATA}/tmp/probe_{name}_{i}")).collect::<Vec<_>>());
    // 第 5 個參數：跳過前幾棵
    let skip: usize = a.get(4).map_or(0, |x| x.parse().unwrap());
    let info = &info[skip.min(info.len())..(skip + first).min(info.len())];
    let done = parallel(info, jobs, |i| -> Res<Option<String>> {
        let seed: u64 = i["seed"].parse().unwrap();
        let old = format!("{}/in", dir(from, seed));
        let given = table(&format!("{old}/data_hp.tsv")).unwrap()[0]["tumour_content"].trim().to_string();
        let line = |n: usize, shape: &str, gap: f64| format!("{seed}\t{n}\t{}\t{}\t{}\t{shape}\t{gap:.4}\n", i["purity"], i["snvs"], i["alpha"]);
        if mode.starts_with("m3") {
            let ok: HashMap<String, bool> = table(&format!("{old}/data_hp.tsv")).unwrap().iter().map(|t| {
                let h = t["snv_hp"].to_lowercase();
                (t["mutation_id"].clone(), h != "na" && t[&format!("alt_{h}")].parse::<usize>().unwrap() >= 3)
            }).collect();
            copy(&old, &format!("{}/in", dir(name, seed)), &|m| ok.get(m).copied().unwrap_or(false), &given);
            return Ok(Some(line(i["clones"].parse().unwrap(), &i["shape"], i["min_gap"].parse().unwrap())));
        }
        let mut count: HashMap<String, usize> = HashMap::new();
        // 模擬器不輸出完全沒看到的 SNV，所以用同一批樹的 1000× 那組數每個 clone 有幾個
        table(&format!("{}/in/truth.tsv", dir(&deep, seed))).unwrap().iter().for_each(|t| *count.entry(t["clone"].clone()).or_default() += 1);
        let tree: Vec<Node> = table(&format!("{old}/truth_tree.tsv")).unwrap().iter().map(|t| Node { id: t["clone"].clone(), up: t["parent"].trim().into(), ccf: t["true_ccf"].trim().parse().unwrap(), snvs: count.get(&t["clone"]).copied().unwrap_or(1) }).collect();
        let new = match mode {
            "twin" => match merge(&tree) {
                Some(t) => t,
                None => return Ok(None),
            },
            "k1" => vec![Node { snvs: tree.iter().map(|x| x.snvs).sum(), ..tree.iter().find(|x| x.up == "root").unwrap().clone() }],
            "trunk80" => trunk80(&tree),
            "tail" => tree.clone(),
            m if m.starts_with("more:") => tree.iter().map(|x| Node { snvs: ((x.snvs as f64 * times).round() as usize).max(1), ..x.clone() }).collect(),
            x => panic!("unknown mode {x}"),
        };
        let mut rows: String = new.iter().map(|n| format!("clone c{} {} {} {}\n", n.id, if n.up == "root" { "root".into() } else { format!("c{}", n.up) }, n.ccf, n.snvs)).collect();
        // host[模擬器編號 − 1]＝尾巴 SNV 所在的 clone
        let mut host: Vec<String> = new.iter().map(|n| n.id.clone()).collect();
        if mode == "tail" {
            let mut r = Rng::new(seed ^ 0x7A11);
            for n in &new {
                let own = n.ccf - new.iter().filter(|x| x.up == n.id).map(|x| x.ccf).sum::<f64>();
                let at = host.len();
                for (up, x) in tail(own, theta * i["snvs"].parse::<f64>().unwrap() / 1000.0, &mut r) {
                    rows += &format!("clone t{} {} {x:.6} 1\n", host.len(), up.map_or(format!("c{}", n.id), |u| format!("t{}", at + u)));
                    host.push(n.id.clone());
                }
            }
        }
        let w = pool.lock().unwrap().pop().unwrap();
        fs::create_dir_all(&w).unwrap();
        fs::write(format!("{w}/design.tsv"), rows).unwrap();
        let cmd = format!("--design {w}/design.tsv --seed {seed} --read-seed {} --coverage 40 --min-tumour-purity {p} --max-tumour-purity {p} --read-length 20000 --snvs-per-mb {} --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {w}/sim", 9_000_000 + seed, 5.0 * times, p = i["purity"]);
        let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(cmd.split(' ')).output().unwrap();
        let r = if !o.status.success() {
            Err(format!("{seed}: {}", String::from_utf8_lossy(&o.stderr).chars().take(200).collect::<String>()))
        } else {
            convert(&format!("{w}/sim"), &format!("{w}/x")).unwrap();
            if mode == "tail" {
                let no: HashMap<String, usize> = table(&format!("{w}/x/truth.tsv")).unwrap().iter().map(|t| (t["mutation_id"].clone(), t["clone"].parse::<usize>().unwrap() - 1)).collect();
                for (arm, all) in [("on", true), ("off", false)] {
                    let z = format!("{}/in", dir(&format!("{name}.{arm}"), seed));
                    copy(&format!("{w}/x"), &z, &|m| no.get(m).is_some_and(|k| all || *k < new.len()), &given);
                    let t: String = table(&format!("{z}/truth.tsv")).unwrap().iter().map(|x| format!("{}\t{}\t{}\t{}\t{}\n", x["mutation_id"], host[no[&x["mutation_id"]]], x["allele"], x["true_ccf"].trim(), (no[&x["mutation_id"]] >= new.len()) as u8)).collect();
                    fs::write(format!("{z}/truth.tsv"), format!("mutation_id\tclone\tallele\ttrue_ccf\ttail\n{t}")).unwrap();
                    fs::write(format!("{z}/truth_tree.tsv"), fs::read_to_string(format!("{old}/truth_tree.tsv")).unwrap()).unwrap();
                }
            } else {
                copy(&format!("{w}/x"), &format!("{}/in", dir(name, seed)), &|_| true, &given);
            }
            let mut c: Vec<f64> = new.iter().map(|x| x.ccf).collect();
            c.sort_by(|a, b| b.total_cmp(a));
            let gap = c.windows(2).map(|x| x[0] - x[1]).fold(1.0, f64::min);
            let branch = new.iter().any(|x| x.up != "root" && new.iter().filter(|y| y.up == x.up).count() > 1);
            Ok(Some(line(new.len(), if branch { "branch" } else { "line" }, gap)))
        };
        pool.lock().unwrap().push(w);
        r
    });
    let bad: Vec<&String> = done.iter().filter_map(|x| x.as_ref().err()).collect();
    let good: String = done.iter().filter_map(|x| x.as_ref().ok()?.clone()).collect();
    let out = if mode == "tail" { vec![format!("{name}.on"), format!("{name}.off")] } else { vec![name.to_string()] };
    for o in &out {
        fs::write(format!("{DATA}/{o}/list.tsv"), format!("seed\tclones\tpurity\tsnvs\talpha\tshape\tmin_gap\n{good}")).unwrap();
    }
    println!("{mode} {name}: {} trees, {} skipped, {} refused {bad:?}", good.lines().count(), done.iter().filter(|x| matches!(x, Ok(None))).count(), bad.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    fn n(id: &str, up: &str, ccf: f64, snvs: usize) -> Node {
        Node { id: id.into(), up: up.into(), ccf, snvs }
    }
    #[test]
    fn merges_the_closest_pair() {
        // 親子最近：b（0.50）和它的子代 c（0.45）併成 b，c 的子代 d 接到 b
        let t = [n("a", "root", 1.0, 100), n("b", "a", 0.5, 10), n("c", "b", 0.45, 20), n("d", "c", 0.1, 5)];
        assert_eq!(merge(&t).unwrap(), vec![n("a", "root", 1.0, 100), n("b", "a", 0.5, 30), n("d", "b", 0.1, 5)]);
        // 兄弟最近：沒有子代的 c 拿掉，SNV 給 b
        let t = [n("a", "root", 1.0, 100), n("b", "a", 0.5, 10), n("c", "a", 0.45, 20), n("d", "b", 0.1, 5)];
        assert_eq!(merge(&t).unwrap(), vec![n("a", "root", 1.0, 100), n("b", "a", 0.5, 30), n("d", "b", 0.1, 5)]);
        // 兩個都有子代：跳過
        let t = [n("a", "root", 1.0, 100), n("b", "a", 0.5, 10), n("c", "a", 0.45, 20), n("d", "b", 0.1, 5), n("e", "c", 0.2, 5)];
        assert!(merge(&t).is_none());
    }
    #[test]
    fn trunk_gets_eighty_percent() {
        let t = trunk80(&[n("a", "root", 1.0, 500), n("b", "a", 0.5, 300), n("c", "a", 0.2, 200)]);
        assert_eq!(t.iter().map(|x| x.snvs).collect::<Vec<_>>(), vec![800, 120, 80]);
    }
}
