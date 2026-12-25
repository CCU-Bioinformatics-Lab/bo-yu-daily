//! strand <bam> <in/data_hp.tsv> <het.tsv> <輸出前綴> [執行緒] [het 每幾個 SNV 取一個]
//! 把每個位點的讀數拆成正股、反股：漏讀是跟著股（序列前後文）走，還是兩股一起（細胞裡真的沒有、比對、HP 標錯）。
//! 生殖系 het：單倍型用其他 het 決定。體細胞 SNV：單倍型用全部 het 決定，只看帶突變的那條。只讀 BAM。
use exp::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
#[path = "../../../../exp/src/bamline.rs"]
mod bamline;
use bamline::{bases, blocks};

fn call(a: usize, b: usize) -> u8 {
    let t = a + b;
    if t < 2 { 0 } else if a as f64 >= 0.7 * t as f64 { 1 } else if b as f64 >= 0.7 * t as f64 { 2 } else { 0 }
}

/// 每個位點 [正股自己, 正股另一個, 反股自己, 反股另一個] → 共同變異、股內變異（都已扣掉抽樣）、各股平均漏讀
pub fn parts(v: &[[f64; 4]]) -> (f64, f64, f64, f64, usize) {
    let w: Vec<&[f64; 4]> = v.iter().filter(|x| x[0] + x[1] >= 4.0 && x[2] + x[3] >= 4.0).collect();
    let n = w.len() as f64;
    let d = |x: &[f64; 4], s: usize| x[2 * s + 1] / (x[2 * s] + x[2 * s + 1]);
    let m = [0, 1].map(|s| w.iter().map(|x| d(x, s)).sum::<f64>() / n);
    let both = w.iter().map(|x| (d(x, 0) - m[0]) * (d(x, 1) - m[1])).sum::<f64>() / n;
    // 同一股內任兩條 read 都漏讀的機率 − 平均² = 位點間變異
    let within = [0, 1].map(|s| w.iter().map(|x| { let (o, k) = (x[2 * s + 1], x[2 * s] + x[2 * s + 1]); o * (o - 1.0) / (k * (k - 1.0)) }).sum::<f64>() / n - m[s] * m[s]);
    (both, (within[0] + within[1]) / 2.0, m[0], m[1], w.len())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(4).map_or(6, |x| x.parse().unwrap());
    let step: usize = a.get(5).map_or(4, |x| x.parse().unwrap());
    let mut snv: Vec<(String, i64, u8, u8, u8, String)> = table(&a[1]).unwrap().iter().filter(|r| r["snv_hp"] != "NA").map(|r| {
        let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
        (f[3].to_string(), f[2].parse().unwrap(), f[1].as_bytes()[0], f[0].as_bytes()[0], if r["snv_hp"] == "HP1" { 1 } else { 2 }, r["mutation_id"].clone())
    }).collect();
    snv.sort();
    let mut het: HashMap<String, Vec<(i64, u8, u8, bool)>> = HashMap::new();
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (p, r, x) = (f[1].parse().unwrap(), f[2].as_bytes()[0], f[3].as_bytes()[0]);
        het.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (p, r, x, false) } else { (p, x, r, true) });
    }
    het.values_mut().for_each(|v| v.sort());
    let work: Vec<usize> = (0..snv.len()).collect();
    // 體細胞：[正 alt, 正 ref, 反 alt, 反 ref]；het：(read, het 編號, hp, 反股, 是自己的)
    let out: Vec<([f64; 4], Vec<(String, usize, u8, bool, bool)>)> = parallel(&work, jobs, |&w| {
        let (c, p, r, x, own, _) = &snv[w];
        let h = &het[c];
        let (mut s, mut o, mut seen) = ([0.0; 4], vec![], HashSet::new());
        let mut ch = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", &a[0], &format!("{c}:{p}-{p}")]).stdout(Stdio::piped()).spawn().unwrap();
        for l in BufReader::new(ch.stdout.take().unwrap()).lines() {
            let l = l.unwrap();
            let f: Vec<&str> = l.splitn(12, '\t').collect();
            if !seen.insert(f[0].to_string()) { continue }
            let rev = f[1].parse::<u32>().unwrap() & 16 != 0;
            let start: i64 = f[3].parse().unwrap();
            let (bl, end) = blocks(start, f[5]);
            let (i, j) = (h.partition_point(|y| y.0 < start), h.partition_point(|y| y.0 < end));
            let v: Vec<u8> = bases(f[9].as_bytes(), &bl, h[i..j].iter().map(|y| y.0)).zip(&h[i..j]).map(|(q, y)| if q == Some(y.1) { 1 } else if q == Some(y.2) { 2 } else { 0 }).collect();
            let n = [1, 2].map(|k| v.iter().filter(|x| **x == k).count());
            if call(n[0], n[1]) == *own {
                let b = bases(f[9].as_bytes(), &bl, std::iter::once(*p)).next().unwrap();
                if b == Some(*x) { s[2 * rev as usize] += 1.0 } else if b == Some(*r) { s[2 * rev as usize + 1] += 1.0 }
            }
            if w % step == 0 {
                for (k, &y) in v.iter().enumerate().filter(|y| *y.1 > 0) {
                    let hp = call(n[0] - (y == 1) as usize, n[1] - (y == 2) as usize);
                    if hp > 0 { o.push((f[0].to_string(), i + k, hp, rev, y == hp)) }
                }
            }
        }
        assert!(ch.wait().unwrap().success());
        (s, o)
    });
    let mut t = String::from("mutation_id\tfwd_alt\tfwd_ref\trev_alt\trev_ref\n");
    for (w, (s, _)) in snv.iter().zip(&out) { t += &format!("{}\t{}\t{}\t{}\t{}\n", w.5, s[0], s[1], s[2], s[3]); }
    std::fs::write(format!("{}.somatic.tsv", a[3]), t).unwrap();
    let mut seen: HashSet<(&str, &str, usize)> = HashSet::new();
    let mut cnt: BTreeMap<(&str, usize, bool), [f64; 4]> = BTreeMap::new();
    for (w, (_, o)) in snv.iter().zip(&out) {
        for (name, i, hp, rev, ok) in o {
            if seen.insert((&w.0, name, *i)) {
                let alt = (*hp == 1) == het[&w.0][*i].3;
                cnt.entry((&w.0, *i, alt)).or_default()[2 * *rev as usize + !*ok as usize] += 1.0;
            }
        }
    }
    let mut t = String::from("chr\tpos\tcarries\tfwd_own\tfwd_other\trev_own\trev_other\n");
    for ((c, i, alt), v) in &cnt { t += &format!("{c}\t{}\t{}\t{}\t{}\t{}\t{}\n", het[*c][*i].0, ["REF", "ALT"][*alt as usize], v[0], v[1], v[2], v[3]); }
    std::fs::write(format!("{}.germ.tsv", a[3]), t).unwrap();
    for alt in [true, false] {
        let v: Vec<[f64; 4]> = cnt.iter().filter(|x| x.0 .2 == alt).map(|x| *x.1).collect();
        let (b, w, m0, m1, n) = parts(&v);
        println!("germline {}\tsites {n}\tmiss fwd {m0:.4} rev {m1:.4}\tshared variance {b:.6}\twithin-strand variance {w:.6}\tshared fraction {:.2}", if alt { "ALT" } else { "REF" }, b / w);
        // 漏讀 ≥ 3 條、兩股各 ≥ 4 條的位點：漏讀多的那股占幾成
        let k: Vec<&[f64; 4]> = v.iter().filter(|x| x[1] + x[3] >= 3.0 && x[0] + x[1] >= 4.0 && x[2] + x[3] >= 4.0).collect();
        let one = k.iter().filter(|x| x[1] == 0.0 || x[3] == 0.0).count();
        // 同樣的漏讀數隨機分到兩股時，全在同一股的期望數
        let exp: f64 = k.iter().map(|x| {
            let (o, f, r) = (x[1] + x[3], x[0] + x[1], x[2] + x[3]);
            let g = |m: f64| if m < o { 0.0 } else { (0..o as i64).map(|i| (m - i as f64) / (f + r - i as f64)).product::<f64>() };
            g(f) + g(r)
        }).sum();
        println!("germline {}\tsites with >= 3 misses {}\tall on one strand {one}\texpected by chance {exp:.1}", if alt { "ALT" } else { "REF" }, k.len());
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn shared_and_one_strand() {
        // 兩股一起漏讀：共同變異 = 股內變異；只有一股：共同變異 ≤ 0
        let both = super::parts(&[[4.0, 4.0, 4.0, 4.0], [8.0, 0.0, 8.0, 0.0]]);
        assert!((both.0 - 0.0625).abs() < 1e-12);
        let one = super::parts(&[[4.0, 4.0, 8.0, 0.0], [8.0, 0.0, 4.0, 4.0]]);
        assert!(one.0 < 0.0 && one.1 > 0.0);
    }
}
