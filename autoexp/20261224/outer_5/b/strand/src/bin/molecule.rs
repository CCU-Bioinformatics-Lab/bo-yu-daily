//! molecule <bam> <in/data_hp.tsv> <het.tsv> <輸出.tsv> [執行緒] [每幾個 SNV 取一個]
//! 同一個 DNA 分子的正、反兩股都被讀到時，會是兩條方向相反、一端參考座標相同的 read。數這種配對有多少，
//! 並比較「數 read」和「數分子」時，HP1／HP2 的條數比 0.5 的二項分布散多少。同方向、端點相同的配對當偶然的對照。只讀 BAM。
use exp::*;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
#[path = "../../../../../exp/src/bamline.rs"]
mod bamline;
use bamline::{bases, blocks};

const NEAR: i64 = 5;
/// 對照：兩端都差 ≤ 100（hgreads 的 mol 條件）

#[derive(Clone, Copy)]
struct R { start: i64, end: i64, rev: bool, hp: u8, call: u8 }

fn both() -> bool { std::env::var("BOTH_ENDS").is_ok() }

/// 貪婪配對：方向相反（或相同，當對照）、起點或終點差 ≤ NEAR
fn mates(v: &[R], opposite: bool) -> Vec<(usize, usize)> {
    let mut used = vec![false; v.len()];
    let mut o = vec![];
    for i in 0..v.len() {
        for j in i + 1..v.len() {
            if used[i] || used[j] || (v[i].rev != v[j].rev) != opposite { continue }
            let (s, e) = ((v[i].start - v[j].start).abs(), (v[i].end - v[j].end).abs());
            if (if both() { s <= 100 && e <= 100 } else { s <= NEAR || e <= NEAR }) {
                used[i] = true;
                used[j] = true;
                o.push((i, j));
            }
        }
    }
    o
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(4).map_or(6, |x| x.parse().unwrap());
    let step: usize = a.get(5).map_or(1, |x| x.parse().unwrap());
    let mut snv: Vec<(String, i64, u8, u8, u8, String)> = table(&a[1]).unwrap().iter().filter(|r| r["snv_hp"] != "NA").map(|r| {
        let f: Vec<&str> = r["mutation_id"].rsplitn(4, '_').collect();
        (f[3].to_string(), f[2].parse().unwrap(), f[1].as_bytes()[0], f[0].as_bytes()[0], if r["snv_hp"] == "HP1" { 1 } else { 2 }, r["mutation_id"].clone())
    }).collect();
    snv.sort();
    let mut het: HashMap<String, Vec<(i64, u8, u8)>> = HashMap::new();
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (p, r, x) = (f[1].parse().unwrap(), f[2].as_bytes()[0], f[3].as_bytes()[0]);
        het.entry(f[0].into()).or_default().push(if f[4] == "0|1" { (p, r, x) } else { (p, x, r) });
    }
    het.values_mut().for_each(|v| v.sort());
    let work: Vec<usize> = (0..snv.len()).step_by(step).collect();
    let out: Vec<Vec<R>> = parallel(&work, jobs, |&w| {
        let (c, p, r, x, _, _) = &snv[w];
        let h = &het[c];
        let (mut o, mut seen) = (vec![], HashSet::new());
        let mut ch = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", &a[0], &format!("{c}:{p}-{p}")]).stdout(Stdio::piped()).spawn().unwrap();
        for l in BufReader::new(ch.stdout.take().unwrap()).lines() {
            let l = l.unwrap();
            let f: Vec<&str> = l.splitn(12, '\t').collect();
            if !seen.insert(f[0].to_string()) { continue }
            let start: i64 = f[3].parse().unwrap();
            let (bl, end) = blocks(start, f[5]);
            let (i, j) = (h.partition_point(|y| y.0 < start), h.partition_point(|y| y.0 < end));
            let mut n = [0usize; 2];
            for (q, y) in bases(f[9].as_bytes(), &bl, h[i..j].iter().map(|y| y.0)).zip(&h[i..j]) {
                n[0] += (q == Some(y.1)) as usize;
                n[1] += (q == Some(y.2)) as usize;
            }
            let t = (n[0] + n[1]) as f64;
            let hp = if t < 2.0 { 0 } else if n[0] as f64 >= 0.7 * t { 1 } else if n[1] as f64 >= 0.7 * t { 2 } else { 0 };
            let b = bases(f[9].as_bytes(), &bl, std::iter::once(*p)).next().unwrap();
            o.push(R { start, end, rev: f[1].parse::<u32>().unwrap() & 16 != 0, hp, call: if b == Some(*x) { 1 } else if b == Some(*r) { 2 } else { 0 } });
        }
        assert!(ch.wait().unwrap().success());
        o
    });
    let mut t = String::from("mutation_id\tsnv_hp\treads\tpairs\tsame_strand\thp1\thp2\tmol_hp1\tmol_hp2\talt\tref\tmol_alt\tmol_ref\tpair11\tpair10\tpair00\n");
    let (mut reads, mut pairs, mut same, mut hp_eq, mut hp_ne, mut s_eq, mut s_ne) = (0, 0, 0, 0, 0, 0, 0);
    for (w, v) in work.iter().zip(&out) {
        let own = snv[*w].4;
        let (m, c) = (mates(v, true), mates(v, false));
        reads += v.len();
        pairs += m.len();
        same += c.len();
        let drop: HashSet<usize> = m.iter().map(|x| x.1).collect(); // 每個分子只留一條
        let count = |f: &dyn Fn(&R) -> bool, mol: bool| v.iter().enumerate().filter(|(i, r)| f(r) && !(mol && drop.contains(i))).count();
        for (list, eq, ne) in [(&m, &mut hp_eq, &mut hp_ne), (&c, &mut s_eq, &mut s_ne)] {
            for (i, j) in list.iter().filter(|x| v[x.0].hp > 0 && v[x.1].hp > 0) {
                if v[*i].hp == v[*j].hp { *eq += 1 } else { *ne += 1 }
            }
        }
        let mut q = [0; 3];
        for (i, j) in m.iter().filter(|x| v[x.0].hp == own && v[x.1].hp == own && v[x.0].call > 0 && v[x.1].call > 0) {
            q[(v[*i].call == 2) as usize + (v[*j].call == 2) as usize] += 1;
        }
        t += &format!("{}\t{own}\t{}\t{}\t{}", snv[*w].5, v.len(), m.len(), c.len());
        for mol in [false, true] { t += &format!("\t{}\t{}", count(&|r| r.hp == 1, mol), count(&|r| r.hp == 2, mol)); }
        for mol in [false, true] { t += &format!("\t{}\t{}", count(&|r| r.hp == own && r.call == 1, mol), count(&|r| r.hp == own && r.call == 2, mol)); }
        t += &format!("\t{}\t{}\t{}\n", q[0], q[1], q[2]);
    }
    std::fs::write(&a[3], t).unwrap();
    println!("sites {}\treads {reads}\topposite-strand pairs {pairs} ({:.1}% of reads)\tsame-strand pairs {same} ({:.1}%)", work.len(), 200.0 * pairs as f64 / reads as f64, 200.0 * same as f64 / reads as f64);
    println!("same haplotype: opposite {hp_eq} yes {hp_ne} no\tsame-strand {s_eq} yes {s_ne} no");
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shared_end_and_other_strand() {
        let r = |start, end, rev| R { start, end, rev, hp: 1, call: 1 };
        let v = [r(100, 900, false), r(400, 903, true), r(100, 500, false), r(700, 990, true)];
        assert_eq!(mates(&v, true), [(0, 1)]);
        assert_eq!(mates(&v, false), [(0, 2)]);
    }
}
