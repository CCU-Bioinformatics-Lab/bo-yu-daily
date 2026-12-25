//! HCC1395 混合檔：read 名稱前綴＝來源真值（SRR25005626 腫瘤、SRR25005625 正常）。
//! 算：混合檔之間 read 是否重複、LOH 區被丟掉那條 HP 上的 read、read 起點的離散程度。
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};

const D: &str = "/big8_disk/boyu114/hcc1395_hp_split";
const R: &str = "/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta";
const REG: [(&str, i64, i64, &str); 4] = [
    ("chr1", 10_000_000, 12_500_000, "LOH_3+0"),
    ("chr1", 110_000_000, 112_500_000, "LOH_2+0"),
    ("chr1", 172_000_000, 174_500_000, "2+1"),
    ("chr1", 243_000_000, 245_500_000, "1+1"),
];
const MIX: [&str; 5] = ["t10_n40", "t20_n30", "t30_n20", "t40_n10", "t50_n00"];

struct Rd { id: u64, tum: bool, s: i64, e: i64, hp: u8, ps: i64, hets: usize }

fn hets() -> HashMap<String, Vec<i64>> {
    let o = Command::new("zcat").arg(format!("{D}/phased_fix.vcf.gz")).output().unwrap();
    let mut m: HashMap<String, Vec<i64>> = HashMap::new();
    for l in String::from_utf8_lossy(&o.stdout).lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[9].starts_with("0|1") || f[9].starts_with("1|0") { m.entry(f[0].into()).or_default().push(f[1].parse().unwrap()); }
    }
    m
}

fn load(mix: &str, r: &(&str, i64, i64, &str), h: &HashMap<String, Vec<i64>>) -> Vec<Rd> {
    let mut c = Command::new("samtools")
        .env("REF_PATH", "/nonexistent").env("REF_CACHE", "/nonexistent")
        // QNAME FLAG RNAME POS MAPQ CIGAR AUX：不解鹼基
        .args(["view", "-F", "2308", "-q", "20", "--input-fmt-option", "required_fields=0x83f", "--input-fmt-option", "decode_md=0", "-T", R])
        .arg(format!("{D}/tagged_{mix}.cram")).arg(format!("{}:{}-{}", r.0, r.1, r.2)).stdout(Stdio::piped()).spawn().unwrap();
    let hh = &h[r.0];
    let mut v = vec![];
    for l in BufReader::new(c.stdout.take().unwrap()).lines() {
        let l = l.unwrap();
        let f: Vec<&str> = l.split('\t').collect();
        let s: i64 = f[3].parse().unwrap();
        let (mut e, mut n) = (s, 0i64);
        for b in f[5].bytes() {
            if b.is_ascii_digit() { n = n * 10 + (b - b'0') as i64 } else { if b"MDN=X".contains(&b) { e += n } n = 0 }
        }
        let t = |k: &str| f[11..].iter().find_map(|x| x.strip_prefix(k)).and_then(|x| x.parse::<i64>().ok()).unwrap_or(0);
        let (pre, id) = f[0].split_once('.').unwrap();
        assert!(pre == "SRR25005626" || pre == "SRR25005625", "{}", f[0]);
        v.push(Rd { id: id.parse().unwrap(), tum: pre == "SRR25005626", s, e, hp: t("HP:i:") as u8, ps: t("PS:i:"), hets: hh.partition_point(|&p| p < e) - hh.partition_point(|&p| p < s) });
    }
    assert!(c.wait().unwrap().success());
    v
}

fn pct(a: usize, b: usize) -> f64 { 100.0 * a as f64 / b.max(1) as f64 }

fn main() {
    let h = hets();
    for r in &REG {
        println!("\n== {} {}:{}-{} het={}", r.3, r.0, r.1, r.2, h[r.0].partition_point(|&p| p < r.2) - h[r.0].partition_point(|&p| p < r.1));
        let d: Vec<Vec<Rd>> = std::thread::scope(|s| { let t: Vec<_> = MIX[..4].iter().map(|m| s.spawn(|| load(m, r, &h))).collect(); t.into_iter().map(|x| x.join().unwrap()).collect::<Vec<_>>() }).into_iter().chain([load(MIX[4], r, &h)]).collect();
        let ov = |x: &Rd| (x.e.min(r.2) - x.s.max(r.1)).max(0) as f64;
        // 1 組成、重複
        let ids: Vec<HashSet<(bool, u64)>> = d.iter().map(|v| v.iter().map(|x| (x.tum, x.id)).collect()).collect();
        for (i, v) in d.iter().enumerate() {
            let dep = |t: bool| v.iter().filter(|x| x.tum == t).map(ov).sum::<f64>() / (r.2 - r.1) as f64;
            let n50 = |t: bool| { let mut l: Vec<i64> = v.iter().filter(|x| x.tum == t).map(|x| x.e - x.s).collect(); l.sort(); let tot: i64 = l.iter().sum(); let mut a = 0; l.into_iter().rev().find(|x| { a += x; a * 2 >= tot }).unwrap_or(0) };
            let nest = |t: bool, j: usize| { let a: Vec<_> = ids[i].iter().filter(|x| x.0 == t).collect(); pct(a.iter().filter(|x| ids[j].contains(x)).count(), a.len()) };
            println!("{} reads={} depthT={:.1} depthN={:.1} DNA_T={:.3} N50_T={} N50_N={} | T reads also in next-higher={:.1}% in t50={:.1}% | N reads also in t10_n40={:.1}%",
                MIX[i], v.len(), dep(true), dep(false), dep(true) / (dep(true) + dep(false)), n50(true), n50(false), nest(true, (i + 1).min(4)), nest(true, 4), nest(false, 0));
        }
        // 2 HP × 來源；PS 內以全部 read 的多數 HP 當「留下的」
        for (i, v) in d.iter().enumerate() {
            let mut ps: BTreeMap<i64, [f64; 3]> = BTreeMap::new();
            v.iter().filter(|x| x.hp > 0).for_each(|x| ps.entry(x.ps).or_default()[x.hp as usize] += ov(x));
            let keep = |p: i64| if ps[&p][1] >= ps[&p][2] { 1u8 } else { 2 };
            let mut n = [[0usize; 3]; 2]; // 來源 × (未標, 留下, 丟掉)
            let mut b = [[0f64; 3]; 2];
            for x in v { let k = if x.hp == 0 { 0 } else if x.hp == keep(x.ps) { 1 } else { 2 }; n[x.tum as usize][k] += 1; b[x.tum as usize][k] += ov(x); }
            let (rt, lt) = (b[0][1] + b[1][1], b[0][2] + b[1][2]);
            let (tt, nn) = (b[1][1] + b[1][2], b[0][1] + b[0][2]);
            println!("{} PS={} T untag/major/minor={:?} minor%={:.2} | N {:?} minor%={:.2} | DNA_T from HP={:.3} true(tagged)={:.3}",
                MIX[i], ps.len(), n[1], pct(n[1][2], n[1][1] + n[1][2]), n[0], pct(n[0][2], n[0][1] + n[0][2]), (rt - lt) / (rt + lt), tt / (tt + nn));
            if i == 4 {
                for (lo, hi) in [(1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 9999)] {
                    let a: Vec<&Rd> = v.iter().filter(|x| x.hp > 0 && x.hets >= lo && x.hets <= hi).collect();
                    let m = a.iter().filter(|x| x.hp != keep(x.ps)).count();
                    println!("   t50 hets {lo}-{hi}: tagged={} minor={} ({:.2}%)", a.len(), m, pct(m, a.len()));
                }
                let mut bin: BTreeMap<i64, [usize; 2]> = BTreeMap::new();
                v.iter().filter(|x| x.hp > 0).for_each(|x| bin.entry(x.s.max(r.1) / 100_000).or_default()[(x.hp != keep(x.ps)) as usize] += 1);
                let tot: usize = bin.values().map(|x| x[1]).sum();
                let mut top: Vec<_> = bin.iter().map(|(k, x)| (x[1], x[0], *k)).collect();
                top.sort(); top.reverse();
                println!("   minor reads by 100kb: total {tot}, top5 (minor,major,100kb) {:?}; bins with 0 minor: {}/{}", &top[..5.min(top.len())], bin.values().filter(|x| x[1] == 0).count(), bin.len());
            }
        }
        // 3 read 起點每 10 kb 的 變異數/平均（Poisson = 1）；同一批視窗的 T 與 N
        let w = 10_000;
        let cnt = |v: &Vec<Rd>, t: bool| { let mut c = vec![0f64; ((r.2 - r.1) / w) as usize]; v.iter().filter(|x| x.tum == t && x.s >= r.1 && x.s < r.2).for_each(|x| c[((x.s - r.1) / w) as usize] += 1.0); c };
        let vmr = |c: &[f64]| { let m = c.iter().sum::<f64>() / c.len() as f64; (m, c.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (c.len() - 1) as f64 / m) };
        let (t, n) = (cnt(&d[4], true), cnt(&d[0], false));
        let ((mt, vt), (mn, vn)) = (vmr(&t), vmr(&n));
        let cov = t.iter().zip(&n).map(|(a, b)| (a - mt) * (b - mn)).sum::<f64>() / (t.len() - 1) as f64;
        println!("starts/10kb: T(t50) mean={mt:.2} VMR={vt:.2} | N(t10_n40) mean={mn:.2} VMR={vn:.2} | r(T,N)={:.2}", cov / (vt * mt * vn * mn).sqrt());
    }
}
