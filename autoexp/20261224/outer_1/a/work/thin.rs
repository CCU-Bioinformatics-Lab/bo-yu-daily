// thin <來源集> <清單 seeds.txt> <輸出根目錄> <arm: u40|u80|c|r>
// 同一批 160x read 抽稀成不同的分配。c：用 u40 的分群結果挑非主幹 SNV（有同讀數鄰居的先）留 160x，其餘 40x。
use std::{collections::*, env, fs};
struct R(u64);
impl R { fn f(&mut self) -> f64 { self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15); let mut z = self.0; z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64 } }
fn rd(p: &str) -> Vec<Vec<String>> { fs::read_to_string(p).expect(p).lines().map(|l| l.split('\t').map(String::from).collect()).collect() }
fn main() {
    let a: Vec<String> = env::args().collect();
    let (src, list, out, arm) = (&a[1], &a[2], &a[3], a[4].as_str());
    let mut tot = 0.0; let mut n = 0.0;
    for s in fs::read_to_string(list).unwrap().split_whitespace() {
        let d = format!("{src}/{s}/in");
        let t = rd(&format!("{d}/data_hp.tsv")); let h = &t[0];
        let c = |x: &str| h.iter().position(|y| y == x).unwrap();
        let (ih, cols) = (c("snv_hp"), [c("ref_hp1"), c("alt_hp1"), c("ref_hp2"), c("alt_hp2")]);
        let reads = rd(&format!("{d}/reads.tsv"));
        let id: HashMap<&str, usize> = t[1..].iter().enumerate().map(|(i, r)| (r[0].as_str(), i)).collect();
        let m = t.len() - 1;
        let rs: Vec<Vec<(usize, usize)>> = reads[1..].iter().map(|r| r[2].split(',').map(|x| { let (q, b) = x.split_once(':').unwrap(); (id[q], (b == "1") as usize) }).collect()).collect();
        // 每個 arm 用自己的亂數；u40 固定種子，c 的 40x 部分因此不同於 u40（獨立抽稀，保守）
        let sd: u64 = s.trim_start_matches('s').parse().unwrap();
        let mut g = R(sd * 1000 + match arm { "u40" => 1, "u80" => 2, "c" => 3, _ => 4 });
        let mut multi = vec![[0usize; 2]; m]; let mut paired = vec![false; m];
        for r in &rs { for &(i, b) in r { multi[i][b] += 1; if r.len() > 1 { paired[i] = true } } }
        let want = m / 3;
        let p: Vec<f64> = match arm {
            "u40" => vec![0.25; m], "u80" => vec![0.5; m], "full" => vec![1.0; m],
            _ => {
                let mut o: Vec<(f64, usize)> = if arm == "r" { (0..m).map(|i| (g.f(), i)).collect() } else {
                    let tr = rd(&format!("{out}/u40/{s}/t/tree.tsv")); // clone parent ccf share
                    let root = tr[1..].iter().max_by(|x, y| x[2].parse::<f64>().unwrap().total_cmp(&y[2].parse().unwrap())).unwrap()[0].clone();
                    let z: HashMap<String, String> = rd(&format!("{out}/u40/{s}/t/clusters.tsv"))[1..].iter().map(|r| (r[0].clone(), r[1].clone())).collect();
                    (0..m).map(|i| { let k = z.get(&t[i + 1][0]); let trunk = k.map_or(true, |k| *k == root); ((if trunk { 2.0 } else { 0.0 }) + (if paired[i] { 0.0 } else { 1.0 }) + g.f() * 0.5, i) }).collect()
                };
                o.sort_by(|x, y| x.0.total_cmp(&y.0));
                let mut p = vec![0.25; m]; for x in &o[..want] { p[x.1] = 1.0 } p
            }
        };
        let mut cnt = vec![[0usize; 2]; m]; let mut kept = 0usize;
        let mut lines = String::from("read_id\thap\tsnvs\n");
        for (r, l) in rs.iter().zip(&reads[1..]) {
            let q = r.iter().map(|x| p[x.0]).fold(0.0, f64::max);
            if g.f() < q { kept += 1; for &(i, b) in r { cnt[i][b] += 1 } lines += &l.join("\t"); lines.push('\n'); }
        }
        let mut dat = h.join("\t") + "\n";
        for i in 0..m {
            let mut r = t[i + 1].clone();
            let k = if r[ih] == "HP1" { 0 } else { 2 };
            for b in 0..2 {
                let full: usize = r[cols[k + b]].parse().unwrap();
                for _ in 0..full - multi[i][b] { if g.f() < p[i] { cnt[i][b] += 1; kept += 1 } }
                r[cols[k + b]] = cnt[i][b].to_string();
            }
            dat += &(r.join("\t") + "\n");
        }
        let o = format!("{out}/{arm}/{s}/in"); fs::create_dir_all(&o).unwrap();
        fs::write(format!("{o}/data_hp.tsv"), dat).unwrap(); fs::write(format!("{o}/reads.tsv"), lines).unwrap();
        fs::copy(format!("{d}/pos.tsv"), format!("{o}/pos.tsv")).unwrap();
        tot += kept as f64; n += 1.0;
    }
    println!("{arm}: 每棵平均留下 {:.0} 條（SNV 自己那條 HP）", tot / n);
}
