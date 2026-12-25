//! strand <bam> <data_hp.tsv> <het.tsv> <輸出前綴> [執行緒]
//! 每個體細胞 SNV、每個生殖系 het：同一條 HP 上依正反股分開數突變 read；並找同一分子被讀兩次的 read（起訖都差 ≤ 100 bp）。
use exp::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
#[path = "../../../../exp/src/bamline.rs"]
mod bamline;
use bamline::{bases, blocks};

fn call(a: u32, b: u32) -> u8 {
    let t = a + b;
    if t < 2 { 0 } else if a as f64 >= 0.7 * t as f64 { 1 } else if b as f64 >= 0.7 * t as f64 { 2 } else { 0 }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(4).map_or(6, |x| x.parse().unwrap());
    let rows = table(&a[1]).unwrap();
    let mut het: HashMap<String, Vec<(i64, u8, u8, bool)>> = HashMap::new();
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (p, r, x) = (f[1].parse().unwrap(), f[2].as_bytes()[0], f[3].as_bytes()[0]);
        het.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (p, r, x, false) } else { (p, x, r, true) });
    }
    het.values_mut().for_each(|v| v.sort());
    let work: Vec<(usize, &Rec)> = rows.iter().enumerate().filter(|x| x.1["snv_hp"] != "NA").collect();
    type G = (String, String, usize, u8, bool, bool);
    let out: Vec<(String, Vec<G>)> = parallel(&work, jobs, |(k, r)| {
        let id = &r["mutation_id"];
        let f: Vec<&str> = id.rsplitn(4, '_').collect();
        let (c, p, rf, al) = (f[3], f[2].parse::<i64>().unwrap(), f[1].as_bytes()[0], f[0].as_bytes()[0]);
        let own = if r["snv_hp"] == "HP1" { 1u8 } else { 2 };
        let h = &het[c];
        let mut germ = vec![];
        let mut v: Vec<(i64, i64, bool, bool)> = vec![]; // 起、訖、反股、突變
        let mut ch = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", &a[0], &format!("{c}:{p}-{p}")]).stdout(Stdio::piped()).spawn().unwrap();
        for l in BufReader::new(ch.stdout.take().unwrap()).lines() {
            let l = l.unwrap();
            let f: Vec<&str> = l.splitn(12, '\t').collect();
            let rev = f[1].parse::<u32>().unwrap() & 16 != 0;
            let start: i64 = f[3].parse().unwrap();
            let (bl, end) = blocks(start, f[5]);
            let (i, j) = (h.partition_point(|y| y.0 < start), h.partition_point(|y| y.0 < end));
            let s = f[9].as_bytes();
            let vote: Vec<u8> = bases(s, &bl, h[i..j].iter().map(|y| y.0)).zip(&h[i..j]).map(|(q, y)| if q == Some(y.1) { 1 } else if q == Some(y.2) { 2 } else { 0 }).collect();
            let (n1, n2) = (vote.iter().filter(|x| **x == 1).count() as u32, vote.iter().filter(|x| **x == 2).count() as u32);
            if k % 4 == 0 {
                for (m, &x) in vote.iter().enumerate().filter(|x| *x.1 > 0) {
                    let hp = call(n1 - (x == 1) as u32, n2 - (x == 2) as u32);
                    if hp > 0 {
                        germ.push((c.to_string(), f[0].to_string(), i + m, hp, rev, x == hp));
                    }
                }
            }
            if call(n1, n2) != own {
                continue;
            }
            let q = bases(s, &bl, [p].into_iter()).next().unwrap();
            match q {
                Some(q) if q == al => v.push((start, end, rev, true)),
                Some(q) if q == rf => v.push((start, end, rev, false)),
                _ => {}
            }
        }
        assert!(ch.wait().unwrap().success());
        let n = |rev: bool, m: bool| v.iter().filter(|x| x.2 == rev && (x.3 || !m)).count();
        // 同一分子：起訖都差 ≤ 100 bp
        let near = |x: &(i64, i64, bool, bool), y: &(i64, i64, bool, bool)| (x.0 - y.0).abs() <= 100 && (x.1 - y.1).abs() <= 100;
        let (mut opp, mut same, mut agree) = (0, 0, 0);
        let mut uniq: Vec<(i64, i64, bool, bool)> = vec![];
        for (i, x) in v.iter().enumerate() {
            for y in &v[..i] {
                if near(x, y) {
                    if x.2 != y.2 { opp += 1 } else { same += 1 }
                    agree += (x.3 == y.3) as usize;
                }
            }
            if !uniq.iter().any(|y| near(x, y)) {
                uniq.push(*x);
            }
        }
        (format!("{id}\t{}\t{}\t{}\t{}\t{opp}\t{same}\t{agree}\t{}\t{}\n", n(false, true), n(false, false), n(true, true), n(true, false), uniq.iter().filter(|x| x.3).count(), uniq.len()), germ)
    });
    let mut t = String::from("mutation_id\taf\tnf\tar\tnr\topp\tsame\tagree\tau\tnu\n");
    out.iter().for_each(|x| t += &x.0);
    std::fs::write(format!("{}.snv.tsv", a[3]), t).unwrap();
    let mut seen: HashSet<(&str, &str, usize)> = HashSet::new();
    let mut cnt: BTreeMap<(&str, usize, u8), [usize; 4]> = BTreeMap::new();
    for (c, name, i, hp, rev, ok) in out.iter().flat_map(|x| &x.1) {
        if seen.insert((c, name, *i)) {
            let x = cnt.entry((c, *i, *hp)).or_default();
            x[2 * *rev as usize] += *ok as usize;
            x[2 * *rev as usize + 1] += 1;
        }
    }
    let mut t = String::from("chr\tpos\thp\tcarries\taf\tnf\tar\tnr\n");
    for ((c, i, hp), x) in &cnt {
        let y = het[*c][*i];
        t += &format!("{c}\t{}\t{hp}\t{}\t{}\t{}\t{}\t{}\n", y.0, ["REF", "ALT"][((*hp == 1) == y.3) as usize], x[0], x[1], x[2], x[3]);
    }
    std::fs::write(format!("{}.germ.tsv", a[3]), t).unwrap();
    println!("{} SNVs, {} het x HP", work.len(), cnt.len());
}
