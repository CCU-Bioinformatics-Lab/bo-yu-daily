//! calib <set,…> <arm> [只看前 N 棵]：群數後驗準不準，以及由後驗推出的「這份資料預期最多對幾棵」。
//! 只看 `post.tsv` 與評分，不改答案。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n: usize = a.get(2).map_or(usize::MAX, |x| x.parse().unwrap());
    for set in a[0].split(',') {
        println!("==== {set} {}", a[1]);
        one(set, &a[1], n);
    }
}

fn one(set: &str, arm: &str, first: usize) {
    // (真群數 k5, k1, 後驗[1..])
    let mut v: Vec<(usize, usize, Vec<f64>, Rec)> = vec![];
    for i in table(&format!("{DATA}/{set}/list.tsv")).unwrap().into_iter().take(first) {
        let d = dir(set, i["seed"].parse().unwrap());
        let Ok(t) = std::fs::read_to_string(format!("{d}/{arm}/post.tsv")) else { continue };
        let lnz = exp::smc::read_post(&t);
        let clone: HashMap<String, String> = table(&format!("{d}/in/truth.tsv")).unwrap().into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
        let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).unwrap().into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
        let full = parents(&format!("{d}/in/truth_tree.tsv")).unwrap();
        let s = grade(&clone, &full, &seen, &answer(&format!("{d}/{arm}")).unwrap());
        v.push((s.k5, s.k1, lnz, i));
    }
    let norm = |z: &[f64], ok: &dyn Fn(usize) -> bool| -> Vec<f64> {
        let l: Vec<f64> = z.iter().enumerate().map(|(i, x)| if ok(i + 1) { *x } else { f64::NEG_INFINITY }).collect();
        let s = exp::smc::logsum(&l);
        l.iter().map(|x| (x - s).exp()).collect()
    };
    let best = |p: &[f64]| (0..p.len()).max_by(|&x, &y| p[x].total_cmp(&p[y])).unwrap();
    for (name, f) in [("K 1-7 flat", (|_| true) as fn(usize) -> bool), ("K 3-5 flat (模擬的範圍，只當參考)", |k| (3..=5).contains(&k))] {
        let r: Vec<(bool, f64, usize, bool)> = v
            .iter()
            .map(|(k5, k1, z, _)| {
                let p = norm(z, &f);
                let b = best(&p);
                // 差一群以內的期望最佳答案
                (b + 1 == *k5 || b + 1 == *k1, p[b], *k5, (b as i64 + 1 - *k5 as i64).abs() <= 1 || (b as i64 + 1 - *k1 as i64).abs() <= 1)
            })
            .collect();
        println!("{name}: {} trees, right {}, expected right {:.1}, off<=1 {}", r.len(), r.iter().filter(|x| x.0).count(), r.iter().map(|x| x.1).sum::<f64>(), r.iter().filter(|x| x.3).count());
        for (lo, hi) in [(0.0, 0.35), (0.35, 0.45), (0.45, 0.6), (0.6, 0.8), (0.8, 0.95), (0.95, 1.01)] {
            let q: Vec<_> = r.iter().filter(|x| x.1 >= lo && x.1 < hi).collect();
            println!("  把握度 {lo}-{hi}\t{} trees\tright {}\texpected {:.1}", q.len(), q.iter().filter(|x| x.0).count(), q.iter().map(|x| x.1).sum::<f64>());
        }
    }
    // 報一個範圍：從機率最大的群數往機率較大的鄰居擴，直到加起來 ≥ 目標；看真群數有沒有落在裡面
    for goal in [0.8, 0.9, 0.95] {
        let (mut hit, mut size, mut two) = (0, 0, 0);
        for (k5, k1, z, _) in &v {
            let p = norm(z, &|_| true);
            let (mut lo, mut hi) = (best(&p), best(&p));
            while p[lo..=hi].iter().sum::<f64>() < goal {
                let (a, b) = (if lo > 0 { p[lo - 1] } else { -1.0 }, p.get(hi + 1).copied().unwrap_or(-1.0));
                if a.max(b) < 0.0 {
                    break;
                }
                if a > b { lo -= 1 } else { hi += 1 }
            }
            let ok = |k: usize| (lo + 1..=hi + 1).contains(&k);
            hit += (ok(*k5) || ok(*k1)) as usize;
            size += hi - lo + 1;
            two += (hi - lo < 2) as usize;
        }
        let n = v.len().max(1) as f64;
        println!("範圍機率 ≥ {goal}：{} 棵裡 {hit} 棵涵蓋真群數（{:.0}%），平均寬 {:.2} 個群數，寬度 1–2 的 {two} 棵", v.len(), 100.0 * hit as f64 / n, size as f64 / n);
    }
    // 換答法：同一份後驗，挑「前後各一群加起來最大」的中心，或中位數；看「對」和「最多差一群」怎麼換
    for (name, pick) in [("機率最大", 0), ("前後各一群加起來最大", 1), ("中位數", 2)] {
        let (mut hit, mut near) = (0, 0);
        for (k5, k1, z, _) in &v {
            let p = norm(z, &|_| true);
            let b = match pick {
                0 => best(&p),
                1 => best(&(0..p.len()).map(|i| p[i.saturating_sub(1)..=(i + 1).min(p.len() - 1)].iter().sum::<f64>() + 1e-6 * p[i]).collect::<Vec<_>>()),
                _ => (0..p.len()).find(|&i| p[..=i].iter().sum::<f64>() >= 0.5).unwrap(),
            } as i64
                + 1;
            hit += (b == *k5 as i64 || b == *k1 as i64) as usize;
            near += ((b - *k5 as i64).abs() <= 1 || (b - *k1 as i64).abs() <= 1) as usize;
        }
        println!("答法「{name}」：對 {hit}，最多差一群 {near}／{}", v.len());
    }
    // 真群數和各鄰近群數的後驗平均
    for k in 3..=5 {
        let q: Vec<_> = v.iter().filter(|x| x.0 == k).collect();
        let mut m = [0.0; 8];
        q.iter().for_each(|x| norm(&x.2, &|_| true).iter().enumerate().for_each(|(i, p)| m[i + 1] += p / q.len() as f64));
        println!("看得到 {k} 群的 {} 棵：平均後驗 {}", q.len(), (1..8).map(|i| format!("{i}:{:.2}", m[i])).collect::<Vec<_>>().join(" "));
    }
}
