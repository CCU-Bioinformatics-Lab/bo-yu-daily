//! tail <θ> <最少幾條突變 read 才收> <前 N 棵> <輸出名> [jobs] [跳過幾棵] [第二段深度] [SNV 倍數]
//! 在 dev 的樹上加「中性尾巴」：clone 擴張時一直產生的突變，每個 SNV 的 CCF 各自不同。CCF > x 的尾巴 SNV，每 1000 個 clone SNV 期望有 θ·Σπ_k/x 個（x < π_k）。
//! 同一次模擬輸出兩組：`<輸出名>.on`（有尾巴）、`<輸出名>.off`（拿掉尾巴的 SNV，其他 read 完全相同）。
//! 第 9 個參數寫 raw：不照第一段的清單過濾，另外輸出 `<輸出名>.first.on/.off`（第一段）與 `<輸出名>.deep.on/.off`（第二段），給 target 和 side 用。
//! 定序：100 kb、40× 找 SNV，再獨立抽 300×；purity 誤差沿用 dev.pe4。尾巴的 SNV 在真值裡歸給它所在的 clone，樹不變，所以不算新的 clone。
use exp::mix::{keep, trim_reads};
use exp::sets::*;
use exp::*;
use std::collections::HashMap;
use std::{fs, process::Command, sync::Mutex};

/// 每 1000 個 clone SNV 的尾巴只產生到這個 CCF；更低的幾乎不會有 ≥ 3 條突變 read
const LOW: f64 = 0.02;

fn poisson(mean: f64, r: &mut Rng) -> usize {
    let (mut t, mut n) = (r.exp(), 0);
    while t < mean {
        t += r.exp();
        n += 1;
    }
    n
}

/// 一個 clone（自己的細胞比例 p）裡的尾巴 SNV 的 CCF，由大到小。
fn tail(p: f64, th: f64, r: &mut Rng) -> Vec<f64> {
    if p <= LOW {
        return vec![];
    }
    let top = p * 0.999;
    let n = poisson(th * p * (1.0 / LOW - 1.0 / top), r);
    let mut v: Vec<f64> = (0..n).map(|_| 1.0 / (1.0 / LOW - r.unit() * (1.0 / LOW - 1.0 / top))).collect();
    v.sort_by(|a, b| b.total_cmp(a));
    v
}

/// 由大到小，把每個尾巴 SNV 掛在還裝得下它的細胞群底下（隨機挑）。回傳 (掛在誰底下：None = clone 自己, CCF)。
fn nest(v: &[f64], p: f64, r: &mut Rng) -> Vec<(Option<usize>, f64)> {
    let mut left = vec![p * 0.9995];
    let mut out = vec![];
    for &x in v {
        let fit: Vec<usize> = (0..left.len()).filter(|i| left[*i] >= x).collect();
        // 前一個 SNV 的細胞群一定不小於 x，所以至少有一個選擇
        let i = fit[r.below(fit.len())];
        left[i] -= x;
        left.push(x);
        out.push((i.checked_sub(1), x));
    }
    out
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (theta, min, first): (f64, usize, usize) = (a[0].parse().unwrap(), a[1].parse().unwrap(), a[2].parse().unwrap());
    let jobs: usize = a.get(4).map_or(8, |x| x.parse().unwrap());
    let src = "dev.pe4";
    let list = fs::read_to_string(format!("{DATA}/{src}/list.tsv")).unwrap();
    let info = table(&format!("{DATA}/{src}/list.tsv")).unwrap();
    let pool = Mutex::new((0..jobs).map(|i| format!("{DATA}/tmp/tail{i}")).collect::<Vec<_>>());
    // 第 6 個參數：跳過前幾棵
    let skip: usize = a.get(5).map_or(0, |x| x.parse().unwrap());
    // 第 7、8 個參數：第二段深度、SNV 數的倍數（同一段基因組，密度也乘上去）
    let deep: u32 = a.get(6).map_or(300, |x| x.parse().unwrap());
    let times: usize = a.get(7).map_or(1, |x| x.parse().unwrap());
    let raw = a.get(8).is_some_and(|x| x == "raw");
    let done = parallel(&info[skip..skip + first], jobs, |i| {
        let seed: u64 = i["seed"].parse().unwrap();
        let w = pool.lock().unwrap().pop().unwrap();
        fs::create_dir_all(&w).unwrap();
        let old = format!("{}/in", dir(src, seed));
        let tree = table(&format!("{old}/truth_tree.tsv")).unwrap();
        let ccf: Vec<f64> = tree.iter().map(|t| t["true_ccf"].trim().parse().unwrap()).collect();
        let mut count: HashMap<String, usize> = HashMap::new();
        // 模擬器不輸出完全沒看到的 SNV，所以用同一批樹的 1000× 那組數每個 clone 有幾個
        table(&format!("{}/in/truth.tsv", dir("dev.r1.d1000.l100.pe4", seed))).unwrap().iter().for_each(|t| *count.entry(t["clone"].clone()).or_default() += 1);
        let mut r = Rng::new(seed ^ 0x7A11);
        let th = theta * times as f64 * i["snvs"].parse::<f64>().unwrap() / 1000.0;
        // 原本的 clone 寫在前面：模擬器依列的順序編號 1, 2, …；host[編號 − 1] = 原本的 clone
        let (mut rows, mut extra, mut host) = (String::new(), String::new(), vec![]);
        for (t, c) in tree.iter().zip(&ccf) {
            rows += &format!("clone c{} {} {c} {}\n", t["clone"], if t["parent"] == "root" { "root".into() } else { format!("c{}", t["parent"]) }, count.get(&t["clone"]).map_or(1, |n| (n * times).max(1)));
            host.push(t["clone"].clone());
        }
        for (t, c) in tree.iter().zip(&ccf) {
            let own = c - tree.iter().zip(&ccf).filter(|x| x.0["parent"] == t["clone"]).map(|x| x.1).sum::<f64>();
            let at = host.len();
            for (up, x) in nest(&tail(own, th, &mut r), own, &mut r) {
                extra += &format!("clone t{} {} {x:.6} 1\n", host.len(), up.map_or(format!("c{}", t["clone"]), |u| format!("t{}", at + u)));
                host.push(t["clone"].clone());
            }
        }
        fs::write(format!("{w}/design.tsv"), rows + &extra).unwrap();
        let mut found: HashMap<String, usize> = HashMap::new();
        for (depth, read_seed, out) in [(40, 0, "x"), (deep, 1, "y")] {
            let cmd = format!("--design {w}/design.tsv --seed {seed} --read-seed {} --coverage {depth} --min-tumour-purity {p} --max-tumour-purity {p} --read-length 100000 --snvs-per-mb {} --read-patterns --bad-read-frac 0.000001 --bad-read-alt-to-ref 0 --bad-read-ref-to-alt 0 --out {w}/sim", 9_000_000 + seed + 1_000_000 * read_seed, 5 * times, p = i["purity"]);
            let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(cmd.split(' ')).output().unwrap();
            if !o.status.success() {
                pool.lock().unwrap().push(w);
                return Err(format!("{seed}: {}", String::from_utf8_lossy(&o.stderr).chars().take(200).collect::<String>()));
            }
            convert(&format!("{w}/sim"), &format!("{w}/{out}")).unwrap();
        }
        let tail_of = |t: &Rec| t["clone"].parse::<usize>().unwrap() - 1;
        let truth: HashMap<String, usize> = table(&format!("{w}/y/truth.tsv")).unwrap().iter().map(|t| (t["mutation_id"].clone(), tail_of(t))).collect();
        for t in table(&format!("{w}/x/data_hp.tsv")).unwrap() {
            let h = t["snv_hp"].to_lowercase();
            if h == "na" {
                continue;
            }
            let n = |c: &str| t[&format!("{c}_{h}")].parse::<usize>().unwrap();
            if n("alt") >= min && truth.contains_key(&t["mutation_id"]) {
                found.insert(t["mutation_id"].clone(), n("alt") + n("ref"));
            }
        }
        let is_tail = |m: &str| truth[m] >= tree.len();
        // purity 給方法的值（含誤差）沿用 dev.pe4
        let given = table(&format!("{old}/data_hp.tsv")).unwrap()[0]["tumour_content"].clone();
        for (arm, all) in [("on", true), ("off", false)] {
            if raw {
                let p = format!("{DATA}/{}.first.{arm}/s{seed}/in", a[3]);
                fs::create_dir_all(&p).unwrap();
                let t = fs::read_to_string(format!("{w}/x/data_hp.tsv")).unwrap();
                let col = t.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
                fs::write(format!("{p}/data_hp.tsv"), keep(&t, col, &|m: &str| truth.contains_key(m) && (all || !is_tail(m)))).unwrap();
                fs::write(format!("{p}/truth_tree.tsv"), fs::read_to_string(format!("{old}/truth_tree.tsv")).unwrap()).unwrap();
            }
            let z = format!("{DATA}/{}{}.{arm}/s{seed}/in", a[3], if raw { ".deep" } else { "" });
            fs::create_dir_all(&z).unwrap();
            let ok = |m: &str| (raw || found.contains_key(m)) && (all || !is_tail(m));
            let read = |f: &str| fs::read_to_string(format!("{w}/y/{f}")).unwrap();
            for f in ["data_hp.tsv", "pos.tsv"] {
                let t = read(f);
                let head: Vec<&str> = t.lines().next().unwrap().split('\t').map(str::trim).collect();
                let t = keep(&t, head.iter().position(|x| *x == "mutation_id").unwrap(), &ok);
                let at = head.iter().position(|x| *x == "tumour_content");
                let t: String = t.lines().enumerate().map(|(n, l)| l.split('\t').enumerate().map(|(c, x)| if n > 0 && Some(c) == at { given.as_str() } else { x }).collect::<Vec<_>>().join("\t") + "\n").collect();
                fs::write(format!("{z}/{f}"), t).unwrap();
            }
            fs::write(format!("{z}/reads.tsv"), trim_reads(&read("reads.tsv"), &ok)).unwrap();
            fs::write(format!("{z}/truth_tree.tsv"), fs::read_to_string(format!("{old}/truth_tree.tsv")).unwrap()).unwrap();
            let mut t = String::from("mutation_id\tclone\tallele\ttrue_ccf\ttail\n");
            for x in table(&format!("{w}/y/truth.tsv")).unwrap().iter().filter(|x| ok(&x["mutation_id"])) {
                t += &format!("{}\t{}\t{}\t{}\t{}\n", x["mutation_id"], host[tail_of(x)], x["allele"], x["true_ccf"].trim(), is_tail(&x["mutation_id"]) as u8);
            }
            fs::write(format!("{z}/truth.tsv"), t).unwrap();
            let mut v: Vec<_> = found.iter().filter(|x| ok(x.0)).collect();
            v.sort();
            fs::write(format!("{z}/found.tsv"), format!("mutation_id\tdepth\n{}\n", v.iter().map(|x| format!("{}\t{}", x.0, x.1)).collect::<Vec<_>>().join("\n"))).unwrap();
        }
        pool.lock().unwrap().push(w);
        Ok((seed, host.len() - tree.len(), found.keys().filter(|m| is_tail(m)).count(), found.len()))
    });
    let bad: Vec<&String> = done.iter().filter_map(|x| x.as_ref().err()).collect();
    let good: Vec<_> = done.iter().filter_map(|x| x.as_ref().ok()).collect();
    for arm in if raw { vec!["first.on", "first.off", "deep.on", "deep.off"] } else { vec!["on", "off"] } {
        let t: String = list.lines().enumerate().filter(|(i, l)| *i == 0 || good.iter().any(|g| l.starts_with(&format!("{}\t", g.0)))).map(|x| format!("{}\n", x.1)).collect();
        fs::write(format!("{DATA}/{}.{arm}/list.tsv", a[3]), t).unwrap();
    }
    let m = |f: fn(&&(u64, usize, usize, usize)) -> usize| good.iter().map(f).sum::<usize>() as f64 / good.len() as f64;
    println!("{} trees, {} refused {bad:?}; tail SNVs simulated {:.1}, kept {:.1} of {:.1} SNVs per tree", good.len(), bad.len(), m(|x| x.1), m(|x| x.2), m(|x| x.3));
}

#[cfg(test)]
mod tests {
    use super::*;
    /// CCF > x 的期望個數是 θ·p/x（扣掉上限以上的）；掛法不會超過任何一群的容量。
    #[test]
    fn tail_density_and_nesting() {
        let mut r = Rng::new(3);
        let (mut n, mut hi) = (0, 0);
        for _ in 0..2000 {
            let v = tail(0.5, 2.0, &mut r);
            n += v.len();
            hi += v.iter().filter(|x| **x > 0.1).count();
            let t = nest(&v, 0.5, &mut r);
            for i in 0..=v.len() {
                let cap = if i == 0 { 0.5 } else { v[i - 1] };
                let used: f64 = t.iter().filter(|x| x.0 == i.checked_sub(1)).map(|x| x.1).sum();
                assert!(used <= cap + 1e-12);
            }
        }
        assert!((n as f64 / 2000.0 - 2.0 * 0.5 * (50.0 - 1.0 / 0.4995)).abs() < 1.0, "{n}");
        assert!((hi as f64 / 2000.0 - 2.0 * 0.5 * (10.0 - 1.0 / 0.4995)).abs() < 0.3, "{hi}");
    }
}
