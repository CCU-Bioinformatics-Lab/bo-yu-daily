//! dup <來源資料夾> <輸出資料夾> <幾棵> <每個分子兩股都被讀到的機率>
//! 沒有雜訊的模擬資料：每條 read 當成一個 DNA 分子，以機率 p 再被讀一次（內容、HP 相同）。SNV 清單、真值不變，所以資訊量和原資料完全相同。
use exp::*;
use std::collections::HashMap;

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (n, p): (usize, f64) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let list = std::fs::read_to_string(format!("{}/list.tsv", a[0])).unwrap();
    let keep: Vec<&str> = list.lines().take(n + 1).collect();
    std::fs::create_dir_all(&a[1]).unwrap();
    std::fs::write(format!("{}/list.tsv", a[1]), keep.join("\n") + "\n").unwrap();
    let mut names: Vec<String> = std::fs::read_dir(&a[0]).unwrap().map(|x| x.unwrap().file_name().into_string().unwrap()).filter(|x| x.starts_with('s') && list.contains(&x[1..])).collect();
    names.sort();
    for (k, s) in names.iter().take(n).enumerate() {
        let mut g = Rng(777 + k as u64);
        let (i, o) = (format!("{}/{s}/in", a[0]), format!("{}/{s}/in", a[1]));
        std::fs::create_dir_all(&o).unwrap();
        for f in std::fs::read_dir(&i).unwrap().map(|x| x.unwrap().file_name().into_string().unwrap()).filter(|f| f != "data_hp.tsv" && f != "reads.tsv") {
            std::fs::copy(format!("{i}/{f}"), format!("{o}/{f}")).unwrap();
        }
        // 蓋到 ≥ 2 個 SNV 的 read：整條再抄一次；記下每個 SNV 有幾條這種 read、多了幾條
        let text = std::fs::read_to_string(format!("{i}/reads.tsv")).unwrap();
        let mut out = String::new();
        let mut multi: HashMap<String, [i64; 4]> = HashMap::new(); // [突變, 沒突變, 多的突變, 多的沒突變]
        for (l, line) in text.lines().enumerate() {
            out += &format!("{line}\n");
            if l == 0 { continue }
            let again = g.f() < p;
            let (id, rest) = line.split_once('\t').unwrap();
            if again { out += &format!("{id}d\t{rest}\n") }
            for (m, c) in rest.split('\t').nth(1).unwrap().trim().split(',').map(|x| x.split_once(':').unwrap()) {
                let e = multi.entry(m.into()).or_default();
                e[(c == "0") as usize] += 1;
                e[2 + (c == "0") as usize] += again as i64;
            }
        }
        std::fs::write(format!("{o}/reads.tsv"), out).unwrap();
        let text = std::fs::read_to_string(format!("{i}/data_hp.tsv")).unwrap();
        let mut l = text.lines();
        let head = l.next().unwrap().trim_end();
        let col = |c: &str| head.split('\t').position(|x| x == c).unwrap();
        let (h, r, x) = (col("snv_hp"), col("ref_counts"), col("alt_counts"));
        let hp = [[col("ref_hp1"), col("alt_hp1")], [col("ref_hp2"), col("alt_hp2")]];
        let mut out = format!("{head}\r\n");
        for line in l {
            let mut f: Vec<String> = line.trim_end().split('\t').map(String::from).collect();
            let m = multi.get(&f[0]).copied().unwrap_or_default();
            let own = if f[h] == "HP1" { Some(0) } else if f[h] == "HP2" { Some(1) } else { None };
            for (q, c) in hp.iter().enumerate() {
                let link = if own == Some(q) { m } else { [0; 4] };
                for (alt, &j) in c.iter().enumerate() {
                    let v: i64 = f[j].parse().unwrap();
                    let (used, more) = (link[1 - alt], link[3 - alt]);
                    assert!(v >= used, "{s} {}: {v} < {used}", f[0]);
                    f[j] = (v + more + (0..v - used).filter(|_| g.f() < p).count() as i64).to_string();
                }
            }
            let sum = |k: usize| hp.iter().map(|c| f[c[k]].parse::<i64>().unwrap()).sum::<i64>().to_string();
            (f[r], f[x]) = (sum(0), sum(1));
            out += &format!("{}\r\n", f.join("\t"));
        }
        std::fs::write(format!("{o}/data_hp.tsv"), out).unwrap();
    }
}
