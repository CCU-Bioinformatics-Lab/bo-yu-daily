//! hgreads <bam[,bam…]> <data_hp.tsv> <het.tsv> <輸出夾> [同時幾個 samtools] [100 kb 內最多幾個 SNV]
//! 從原始 BAM 逐條 read 取出：單倍型（read 上所有已定相的生殖系 het，≥ 2 個、≥ 70% 一致）、蓋到的每個體細胞 SNV 有沒有突變。
//! 寫出和模擬轉檔同格式的 data_hp.tsv、reads.tsv、pos.tsv（多個 BAM 時合併計數）。只讀 BAM，不讀任何 clone 標籤。
use exp::*;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};

struct Snv {
    id: String,
    pos: i64,
    r: u8,
    a: u8,
}
/// 一條 read：單倍型 0 = 判不出、1、2；(SNV 編號, 有沒有突變)
struct Read {
    hp: u8,
    v: Vec<(usize, bool)>,
}

/// 比對到參考的區段：(參考起點, read 上的起點, 長度)
fn blocks(start: i64, cigar: &str) -> (Vec<(i64, usize, i64)>, i64) {
    let (mut q, mut r, mut n, mut o) = (0usize, start, 0i64, vec![]);
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as i64;
            continue;
        }
        match c {
            b'M' | b'=' | b'X' => {
                o.push((r, q, n));
                q += n as usize;
                r += n;
            }
            b'I' | b'S' => q += n as usize,
            b'D' | b'N' => r += n,
            _ => {}
        }
        n = 0;
    }
    (o, r)
}

/// 遞增的位置清單在這條 read 上各是什麼鹼基。
fn bases<'a>(seq: &'a [u8], b: &'a [(i64, usize, i64)], pos: impl Iterator<Item = i64> + 'a) -> impl Iterator<Item = Option<u8>> + 'a {
    let mut i = 0;
    pos.map(move |p| {
        while i < b.len() && b[i].0 + b[i].2 <= p {
            i += 1;
        }
        (i < b.len() && b[i].0 <= p).then(|| seq[b[i].1 + (p - b[i].0) as usize])
    })
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let jobs: usize = a.get(4).map_or(12, |x| x.parse().unwrap());
    let rows = table(&a[1]).unwrap();
    let mut chr: BTreeMap<String, Vec<Snv>> = BTreeMap::new();
    for r in &rows {
        let id = &r["mutation_id"];
        let f: Vec<&str> = id.rsplitn(4, '_').collect(); // alt, ref, pos, chr
        chr.entry(f[3].into()).or_default().push(Snv { id: id.clone(), pos: f[2].parse().unwrap(), r: f[1].as_bytes()[0], a: f[0].as_bytes()[0] });
    }
    chr.values_mut().for_each(|v| v.sort_by_key(|s| s.pos));
    // 100 kb 內擠了 ≥ max 個 SNV 的區塊整塊不用：同一次事件或重複區的假 SNV，不是各自獨立的突變
    let max: usize = a.get(5).map_or(usize::MAX, |x| x.parse().unwrap());
    let before: usize = chr.values().map(|v| v.len()).sum();
    for v in chr.values_mut() {
        let mut n: HashMap<i64, usize> = HashMap::new();
        v.iter().for_each(|s| *n.entry(s.pos / 100_000).or_default() += 1);
        v.retain(|s| n[&(s.pos / 100_000)] < max);
    }
    chr.retain(|_, v| !v.is_empty());
    let after: usize = chr.values().map(|v| v.len()).sum();
    println!("SNVs {before}, dropped {} in crowded 100-kb bins", before - after);
    // 生殖系 het：(位置, HP1 鹼基, HP2 鹼基)
    let mut het: HashMap<String, Vec<(i64, u8, u8)>> = HashMap::new();
    for l in std::fs::read_to_string(&a[2]).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (r, x) = (f[2].as_bytes()[0], f[3].as_bytes()[0]);
        let v = if f[4] == "0|1" { (f[1].parse().unwrap(), r, x) } else { (f[1].parse().unwrap(), x, r) };
        het.entry(f[0].into()).or_default().push(v);
    }
    het.values_mut().for_each(|v| v.sort());
    // 每個工作：一條染色體上連續 40 個 SNV
    let work: Vec<(usize, String, usize, usize)> = a[0].split(',').enumerate().flat_map(|(b, _)| chr.iter().flat_map(move |(c, v)| (0..v.len()).step_by(40).map(move |i| (b, c.clone(), i, (i + 40).min(v.len()))))).collect();
    let bam: Vec<&str> = a[0].split(',').collect();
    let out: Vec<Vec<(String, Read)>> = parallel(&work, jobs, |(b, c, from, to)| {
        let (s, h) = (&chr[c], &het[c]);
        let mut o = vec![];
        for i in *from..*to {
            let p = s[i].pos;
            let mut ch = Command::new("samtools").args(["view", "-F", "2308", "-q", "20", bam[*b], &format!("{c}:{p}-{p}")]).stdout(Stdio::piped()).spawn().unwrap();
            for l in BufReader::new(ch.stdout.take().unwrap()).lines() {
                let l = l.unwrap();
                let f: Vec<&str> = l.splitn(12, '\t').collect();
                let start: i64 = f[3].parse().unwrap();
                // 已經在前一個 SNV 讀過
                if i > 0 && s[i - 1].pos >= start {
                    continue;
                }
                let seq = f[9].as_bytes();
                let (bl, end) = blocks(start, f[5]);
                let x = &h[h.partition_point(|y| y.0 < start)..h.partition_point(|y| y.0 < end)];
                let (mut v1, mut v2) = (0, 0);
                for (q, y) in bases(seq, &bl, x.iter().map(|y| y.0)).zip(x) {
                    v1 += (q == Some(y.1)) as u32;
                    v2 += (q == Some(y.2)) as u32;
                }
                let t = v1 + v2;
                let hp = if t < 2 { 0 } else if v1 as f64 >= 0.7 * t as f64 { 1 } else if v2 as f64 >= 0.7 * t as f64 { 2 } else { 0 };
                let n = s.partition_point(|y| y.pos < end);
                let v = bases(seq, &bl, s[i..n].iter().map(|y| y.pos)).enumerate().filter_map(|(k, q)| match q {
                    Some(q) if q == s[i + k].a => Some((i + k, true)),
                    Some(q) if q == s[i + k].r => Some((i + k, false)),
                    _ => None,
                });
                o.push((format!("{b}:{}", f[0]), Read { hp, v: v.collect() }));
            }
            assert!(ch.wait().unwrap().success());
        }
        o
    });
    // 計數
    let mut cnt: HashMap<(String, usize), [[usize; 2]; 3]> = HashMap::new();
    let (mut n, mut tagged) = (0usize, 0usize);
    for ((_, c, _, _), o) in work.iter().zip(&out) {
        for (_, r) in o {
            n += 1;
            tagged += (r.hp > 0) as usize;
            for &(i, x) in &r.v {
                cnt.entry((c.clone(), i)).or_default()[r.hp as usize][x as usize] += 1;
            }
        }
    }
    let own = |c: &String, i: usize| -> u8 {
        let x = cnt.get(&(c.clone(), i)).copied().unwrap_or_default();
        if x[1][1] == x[2][1] { 0 } else if x[1][1] > x[2][1] { 1 } else { 2 }
    };
    std::fs::create_dir_all(&a[3]).unwrap();
    let mut hp = String::from("mutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content\tsnv_hp\tcn_hp1\tcn_hp2\tref_hp1\talt_hp1\tref_hp2\talt_hp2\tref_unphased\talt_unphased\n");
    let mut pos = String::from("mutation_id\tchr\tpos\n");
    for (c, v) in &chr {
        for (i, s) in v.iter().enumerate() {
            let x = cnt.get(&(c.clone(), i)).copied().unwrap_or_default();
            let sum = |k: usize| x[0][k] + x[1][k] + x[2][k];
            hp += &format!("{}\tS1\t{}\t{}\t1\t1\t2\t1.0\t{}\t1\t1\t{}\t{}\t{}\t{}\t{}\t{}\n", s.id, sum(0), sum(1), ["NA", "HP1", "HP2"][own(c, i) as usize], x[1][0], x[1][1], x[2][0], x[2][1], x[0][0], x[0][1]);
            pos += &format!("{}\t{c}\t{}\n", s.id, s.pos);
        }
    }
    let mut rd = String::from("read_id\thap\tsnvs\n");
    let mut kept = 0;
    for ((_, c, _, _), o) in work.iter().zip(&out) {
        for (name, r) in o {
            let v: Vec<String> = r.v.iter().filter(|x| r.hp > 0 && own(c, x.0) == r.hp).map(|x| format!("{}:{}", chr[c][x.0].id, x.1 as u8)).collect();
            if v.len() > 1 {
                kept += 1;
                rd += &format!("{name}\tHP{}\t{}\n", r.hp, v.join(","));
            }
        }
    }
    for (f, t) in [("data_hp.tsv", hp), ("pos.tsv", pos), ("reads.tsv", rd)] {
        std::fs::write(format!("{}/{f}", a[3]), t).unwrap();
    }
    println!("{after} SNVs, {n} reads, {tagged} with a haplotype, {kept} covering two or more SNVs on their own haplotype");
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bases_follow_the_cigar() {
        // 參考 101 起：2S 3M 1I 2M 2D 2M
        let (b, end) = blocks(101, "2S3M1I2M2D2M");
        assert_eq!((b.clone(), end), (vec![(101, 2, 3), (104, 6, 2), (108, 8, 2)], 110));
        let s = b"nnACGtTTGA";
        let v: Vec<Option<u8>> = bases(s, &b, [100, 101, 103, 104, 106, 108, 109, 110].into_iter()).collect();
        assert_eq!(v, vec![None, Some(b'A'), Some(b'G'), Some(b'T'), None, Some(b'G'), Some(b'A'), None]);
    }
}
