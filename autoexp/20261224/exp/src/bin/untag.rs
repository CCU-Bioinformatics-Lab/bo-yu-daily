//! untag <來源組> <輸出組> <het.tsv> <read 長度>
//! 真實度檢查：read 沒蓋到任何生殖系 het 就分不出 HP，不能用。het 的位置取自真實樣本（HG008 正常細胞，染色體同號、每棵樹隨機平移）。
//! 每條 read 的起點在「和它蓋到的 SNV 相符」的範圍內均勻抽，範圍內沒有 het 就整條拿掉（同一條 read 上的 SNV 一起拿掉）。
//! > 500 kb 沒有 het 的區段（著絲粒、組裝缺口）縮成 500 kb，因為那裡本來就不會找到 SNV。
use exp::mix::keep;
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};
use std::fs;

const GAP: i64 = 500_000;

/// 長缺口縮短後的 het 座標
fn squeeze(v: &[i64]) -> Vec<i64> {
    let mut o: Vec<i64> = vec![];
    for (i, p) in v.iter().enumerate() {
        o.push(if i == 0 { 0 } else { o[i - 1] + (p - v[i - 1]).min(GAP) });
    }
    o
}

/// 起點在 [lo, hi] 均勻抽、長度 len 的 read 有沒有蓋到 het
fn tagged(h: &[i64], lo: i64, hi: i64, len: i64, r: &mut Rng) -> bool {
    let s = lo + (r.unit() * (hi - lo + 1).max(1) as f64) as i64;
    h.partition_point(|x| *x < s + len) > h.partition_point(|x| *x < s)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let len: i64 = a[3].parse().unwrap();
    let mut raw: HashMap<String, Vec<i64>> = HashMap::new();
    for l in fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        raw.entry(f[0].trim_start_matches("chr").into()).or_default().push(f[1].parse().unwrap());
    }
    let het: HashMap<String, Vec<i64>> = raw.into_iter().map(|(c, mut v)| { v.sort(); (c, squeeze(&v)) }).collect();
    let seed = seeds(&a[0]).unwrap();
    let out = parallel(&seed, 16, |&s| {
        let (x, z) = (format!("{}/in", dir(&a[0], s)), format!("{}/in", dir(&a[1], s)));
        let mut r = Rng::new(s ^ 0x7a6);
        let t = table(&format!("{x}/data_hp.tsv")).unwrap();
        let hp: HashMap<String, String> = t.iter().map(|q| (q["mutation_id"].clone(), q["snv_hp"].to_lowercase())).collect();
        // 自己 HP 的 (突變, 正常)
        let mut own: HashMap<String, [i64; 2]> = t.iter().filter(|q| q["snv_hp"] != "NA").map(|q| {
            let n = |c: &str| q[&format!("{c}_{}", q["snv_hp"].to_lowercase())].parse::<f64>().unwrap() as i64;
            (q["mutation_id"].clone(), [n("ref"), n("alt")])
        }).collect();
        let pos: HashMap<String, (String, i64)> = table(&format!("{x}/pos.tsv")).unwrap().into_iter().map(|q| (q["mutation_id"].clone(), (q["chr"].clone(), q["pos"].parse().unwrap()))).collect();
        // 每條染色體平移到真實染色體上的隨機一段
        let mut far: BTreeMap<String, i64> = BTreeMap::new();
        pos.values().for_each(|(c, p)| { let e = far.entry(c.clone()).or_default(); *e = (*e).max(*p) });
        let shift: HashMap<String, i64> = far.iter().map(|(c, m)| { let e = *het[c].last().unwrap(); (c.clone(), (r.unit() * (e - m).max(0) as f64) as i64) }).collect();
        let at = |m: &str| { let (c, p) = &pos[m]; (c.clone(), p + shift[c]) };
        // 同一條 HP 上的左右鄰居：只蓋到一個 SNV 的 read 不能碰到它們
        let mut line: BTreeMap<(String, String), Vec<(i64, String)>> = BTreeMap::new();
        own.keys().for_each(|m| { let (c, p) = at(m); line.entry((c, hp[m].clone())).or_default().push((p, m.clone())) });
        line.values_mut().for_each(|v| v.sort());
        let (mut all, mut gone) = (0i64, 0i64);
        let text = fs::read_to_string(format!("{x}/reads.tsv")).unwrap();
        let mut reads = String::new();
        let mut multi: HashMap<String, [i64; 2]> = HashMap::new();
        for (i, l) in text.lines().enumerate() {
            if i > 0 {
                let v: Vec<(&str, usize)> = l.split('\t').nth(2).unwrap().trim().split(',').map(|y| { let (m, b) = y.split_once(':').unwrap(); (m, b.parse().unwrap()) }).collect();
                let p: Vec<(String, i64)> = v.iter().map(|y| at(y.0)).collect();
                let (lo, hi) = (p.iter().map(|y| y.1).max().unwrap() - len + 1, p.iter().map(|y| y.1).min().unwrap());
                let ok = tagged(&het[&p[0].0], lo.min(hi), hi, len, &mut r);
                all += 1;
                gone += !ok as i64;
                for (m, b) in &v {
                    multi.entry(m.to_string()).or_default()[*b] += 1;
                    if !ok {
                        own.get_mut(*m).unwrap()[*b] -= 1;
                    }
                }
                if !ok {
                    continue;
                }
            }
            reads += l;
            reads.push('\n');
        }
        for ((c, _), v) in &line {
            for (i, (p, m)) in v.iter().enumerate() {
                let lo = (p - len + 1).max(if i > 0 { v[i - 1].0 + 1 } else { i64::MIN });
                let hi = (*p).min(if i + 1 < v.len() { v[i + 1].0 - len } else { i64::MAX });
                let before = multi.get(m).copied().unwrap_or_default();
                let q: Vec<&Rec> = t.iter().filter(|q| q["mutation_id"] == *m).collect();
                let first = |b: usize| q[0][&format!("{}_{}", ["ref", "alt"][b], hp[m])].parse::<f64>().unwrap() as i64;
                for b in 0..2 {
                    for _ in 0..first(b) - before[b] {
                        let ok = tagged(&het[c], lo.min(hi), hi.max(lo), len, &mut r);
                        all += 1;
                        gone += !ok as i64;
                        own.get_mut(m).unwrap()[b] -= !ok as i64;
                    }
                }
            }
        }
        assert!(own.values().all(|c| c[0] >= 0 && c[1] >= 0));
        let ok = |m: &str| own.get(m).is_some_and(|c| c[1] > 0);
        fs::create_dir_all(&z).unwrap();
        // 改寫 data_hp 的自己 HP 讀數
        let src = fs::read_to_string(format!("{x}/data_hp.tsv")).unwrap();
        let head: Vec<&str> = src.lines().next().unwrap().split('\t').map(|y| y.trim()).collect();
        let col = |n: &str| head.iter().position(|y| *y == n).unwrap();
        let mut o = format!("{}\n", head.join("\t"));
        for l in src.lines().skip(1) {
            let mut f: Vec<String> = l.split('\t').map(|y| y.trim().to_string()).collect();
            if !ok(&f[0]) {
                continue;
            }
            let (c, h) = (own[&f[0]], hp[&f[0]].clone());
            f[col(&format!("ref_{h}"))] = c[0].to_string();
            f[col(&format!("alt_{h}"))] = c[1].to_string();
            o += &format!("{}\n", f.join("\t"));
        }
        fs::write(format!("{z}/data_hp.tsv"), o).unwrap();
        for f in ["pos.tsv", "truth.tsv"] {
            let y = fs::read_to_string(format!("{x}/{f}")).unwrap();
            let c = y.lines().next().unwrap().split('\t').position(|x| x.trim() == "mutation_id").unwrap();
            fs::write(format!("{z}/{f}"), keep(&y, c, &ok)).unwrap();
        }
        fs::write(format!("{z}/reads.tsv"), exp::mix::trim_reads(&reads, &ok)).unwrap();
        fs::copy(format!("{x}/truth_tree.tsv"), format!("{z}/truth_tree.tsv")).unwrap();
        (all, gone, own.values().filter(|c| c[1] == 0).count())
    });
    fs::copy(format!("{DATA}/{}/list.tsv", a[0]), format!("{DATA}/{}/list.tsv", a[1])).unwrap();
    let (n, g, l) = out.iter().fold((0, 0, 0), |x, y| (x.0 + y.0, x.1 + y.1, x.2 + y.2));
    println!("{} trees; reads without a het {:.2}%; SNVs lost {:.2} per tree", seed.len(), 100.0 * g as f64 / n as f64, l as f64 / seed.len() as f64);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reads_need_a_het_inside() {
        assert_eq!(squeeze(&[100, 200, 900_000, 900_010]), [0, 100, 500_100, 500_110]);
        let mut r = Rng::new(1);
        // 起點 0–9、長 10，het 在 5：起點 0–5 蓋到，機率 0.6
        let n = (0..20000).filter(|_| tagged(&[5], 0, 9, 10, &mut r)).count();
        assert!((n as f64 / 20000.0 - 0.6).abs() < 0.015, "{n}");
    }
}
