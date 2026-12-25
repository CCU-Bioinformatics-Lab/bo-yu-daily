//! 純腫瘤 t50_n00：ASCAT 說 1+1 的區段，兩條 HP 的深度各是幾份拷貝（每份 18.6×，由 chr1 的 3+0、2+0、2+1 三段得到）。
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
const CRAM: &str = "/big8_disk/boyu114/hcc1395_hp_split/tagged_t50_n00.cram";
const R: &str = "/big8_disk/yungjen114/data/HG008/reference/GRCh38-GIABv3/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta";
const SEG: &str = "/big8_disk/boyu114/hcc1395_ascat_5khz/HCC1395_5khz.segments.txt";
const ONE: f64 = 18.6;

/// 區域內：總深度、每個 PS 的 (HP1, HP2) 深度與 read 數
fn depth(c: &str, a: i64, b: i64) -> (f64, BTreeMap<i64, [f64; 4]>) {
    let mut p = Command::new("samtools").env("REF_PATH", "/nonexistent").env("REF_CACHE", "/nonexistent")
        .args(["view", "-F", "2308", "-q", "20", "--input-fmt-option", "required_fields=0x83f", "--input-fmt-option", "decode_md=0", "-T", R, CRAM, &format!("{c}:{a}-{b}")]).stdout(Stdio::piped()).spawn().unwrap();
    let (mut tot, mut m) = (0.0, BTreeMap::<i64, [f64; 4]>::new());
    for l in BufReader::new(p.stdout.take().unwrap()).lines() {
        let l = l.unwrap();
        let f: Vec<&str> = l.split('\t').collect();
        let s: i64 = f[3].parse().unwrap();
        let (mut e, mut n) = (s, 0i64);
        for x in f[5].bytes() { if x.is_ascii_digit() { n = n * 10 + (x - b'0') as i64 } else { if b"MDN=X".contains(&x) { e += n } n = 0 } }
        let o = (e.min(b) - s.max(a)).max(0) as f64 / (b - a) as f64;
        tot += o;
        let t = |k: &str| f[11..].iter().find_map(|x| x.strip_prefix(k)).and_then(|x| x.parse::<i64>().ok()).unwrap_or(0);
        let h = t("HP:i:") as usize;
        if h > 0 { let y = m.entry(t("PS:i:")).or_default(); y[h - 1] += o; y[h + 1] += 1.0; }
    }
    assert!(p.wait().unwrap().success());
    (tot, m)
}

fn show(tag: &str, c: &str, a: i64, b: i64) -> Option<(f64, f64)> {
    let (t, m) = depth(c, a, b);
    // 只用最大的 PS，免得不同 PS 的 HP 標號相混
    let (ps, x) = m.iter().max_by(|u, v| (u.1[2] + u.1[3]).total_cmp(&(v.1[2] + v.1[3])))?;
    let n = x[2] + x[3];
    let mi = x[0].min(x[1]) / (x[0] + x[1]);
    let nm = x[2].min(x[3]) / n;
    let cn = t / ONE;
    println!("{tag}\t{c}:{a}-{b}\tdepth {t:.1}\ttotalCN {cn:.2}\tminor HP depth frac {mi:.3} (reads {n}, minor read frac {nm:.3}, SE {:.3})\tCN per HP {:.2}+{:.2}\tPS {ps} of {}", (nm * (1.0 - nm) / n).sqrt(), cn * (1.0 - mi), cn * mi, m.len());
    (n >= 100.0).then_some((cn, mi))
}

fn main() {
    println!("chr1 1+1 window in 250 kb steps");
    for i in 0..10 { show("step", "chr1", 243_000_000 + i * 250_000, 243_250_000 + i * 250_000); }
    let seg: Vec<(String, i64, i64, String)> = std::fs::read_to_string(SEG).unwrap().lines().skip(1).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (format!("chr{}", f[1]), f[2].parse().unwrap(), f[3].parse().unwrap(), format!("{}+{}", f[4], f[5])) }).filter(|s: &(String, i64, i64, String)| s.0 != "chrX" && s.2 - s.1 >= 1_000_000).collect();
    for st in ["1+1", "2+2"] {
        let v: Vec<_> = seg.iter().filter(|s| s.3 == st).collect();
        let k = v.len().min(24);
        println!("\n{st}: autosomal segments >=1Mb = {}, sampled {k}, centre 200 kb each", v.len());
        let r: Vec<(f64, f64)> = (0..k).filter_map(|i| { let s = v[i * v.len() / k]; let c = (s.1 + s.2) / 2; show(st, &s.0, c - 100_000, c + 100_000) }).collect();
        let want = if st == "1+1" { 2.0 } else { 4.0 };
        println!("{st}: usable {}; minor frac <0.45: {}; total CN off by >0.25: {}; both ok: {}", r.len(), r.iter().filter(|x| x.1 < 0.45).count(), r.iter().filter(|x| (x.0 - want).abs() > 0.25).count(), r.iter().filter(|x| x.1 >= 0.45 && (x.0 - want).abs() <= 0.25).count());
    }
}
