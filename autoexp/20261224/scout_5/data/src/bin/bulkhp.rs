// bulkhp <bam> <phased.vcf.gz> <sites.tsv> <out.tsv> : ref/alt reads per haplotype at SNVs; read HP = germline hets on the whole read (>= 2 informative, >= 90% agree), site left out
use scout5::*; use std::collections::HashMap; use std::io::{BufRead, BufReader, Write}; use std::process::{Command, Stdio}; use std::sync::{Arc, Mutex};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut het: HashMap<String, Vec<(u32, u8, u8)>> = HashMap::new(); // pos, hap1 base, hap2 base
    for l in gz(&a[2]).lines() { let l = l.unwrap(); if l.starts_with('#') { continue } let f: Vec<&str> = l.split('\t').collect(); if f[3].len() != 1 || f[4].len() != 1 { continue } let g = f[9].split(':').next().unwrap(); let (r, al) = (f[3].as_bytes()[0], f[4].as_bytes()[0]); let (x, y) = match g { "1|0" => (al, r), "0|1" => (r, al), _ => continue }; het.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), x, y)); }
    for v in het.values_mut() { v.sort(); v.dedup_by_key(|x| x.0); }
    let mut sites: HashMap<String, Vec<(u32, u8, u8, String)>> = HashMap::new();
    for l in gz(&a[3]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); sites.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), f[2].as_bytes()[0], f[3].as_bytes()[0], f[4].into())); }
    for v in sites.values_mut() { v.sort() }
    let mut ch: Vec<String> = sites.keys().cloned().collect(); ch.sort_by_key(|c| sites[c].len());
    let (het, sites, ch) = (Arc::new(het), Arc::new(sites), Arc::new(Mutex::new(ch)));
    let mut o = std::fs::File::create(&a[4]).unwrap(); writeln!(o, "chrom\tpos\tref\talt\tlabel\th1_alt\th1_ref\th2_alt\th2_ref\tun_alt\tun_ref").unwrap(); let o = Arc::new(Mutex::new(o));
    let th: Vec<_> = (0..2).map(|_| { let (het, sites, ch, o, bam) = (het.clone(), sites.clone(), ch.clone(), o.clone(), a[1].clone()); std::thread::spawn(move || loop {
        let c = match ch.lock().unwrap().pop() { Some(c) => c, None => break }; let sv = &sites[&c]; let hv = match het.get(&c) { Some(h) => h, None => continue }; let mut n = vec![[0u32; 6]; sv.len()];
        let mut cmd = Command::new("samtools"); cmd.args(["view", "-M", "-F", "0xF00", "-q", "20", &bam]); for s in sv { cmd.arg(format!("{c}:{}-{}", s.0, s.0)); }
        let mut p = cmd.stdout(Stdio::piped()).stderr(Stdio::null()).spawn().unwrap(); let mut r = BufReader::with_capacity(1 << 20, p.stdout.take().unwrap()); let mut l = Vec::new();
        loop { l.clear(); if r.read_until(b'\n', &mut l).unwrap() == 0 { break } let mut f = l.split(|&x| x == b'\t'); let p0: u32 = std::str::from_utf8(f.nth(3).unwrap()).unwrap().parse().unwrap(); let cig = f.nth(1).unwrap(); let seq = f.nth(3).unwrap(); let qual = f.next().unwrap(); if seq.len() < 2 { continue }
            let (mut rp, mut q, mut num) = (p0, 0usize, 0usize); let mut hi = hv.partition_point(|x| x.0 < p0); let mut si = sv.partition_point(|x| x.0 < p0); let mut hs: Vec<(u32, u8)> = vec![]; let mut ss: Vec<(usize, u8)> = vec![];
            for &b in cig { if b.is_ascii_digit() { num = num * 10 + (b - b'0') as usize; continue } match b { b'M' | b'=' | b'X' => { let e = rp + num as u32;
                        while hi < hv.len() && hv[hi].0 < e { let k = q + (hv[hi].0 - rp) as usize; if qual.len() < seq.len() || qual[k] >= 43 { if seq[k] == hv[hi].1 { hs.push((hv[hi].0, 1)) } else if seq[k] == hv[hi].2 { hs.push((hv[hi].0, 2)) } } hi += 1 }
                        while si < sv.len() && sv[si].0 < e { let k = q + (sv[si].0 - rp) as usize; if qual.len() < seq.len() || qual[k] >= 43 { ss.push((si, seq[k])) } si += 1 }
                        rp = e; q += num } b'I' | b'S' => q += num, b'D' | b'N' => { rp += num as u32; while hi < hv.len() && hv[hi].0 < rp { hi += 1 } while si < sv.len() && sv[si].0 < rp { si += 1 } } _ => {} } num = 0 }
            for (i, b) in ss { let (mut x, mut y) = (0, 0); for h in &hs { if h.0 != sv[i].0 { if h.1 == 1 { x += 1 } else { y += 1 } } } let t = x + y; let hp = if t < 2 || (x.max(y) as f64) < 0.9 * t as f64 { 2 } else if x > y { 0 } else { 1 }; let k = if b == sv[i].2 { 0 } else if b == sv[i].1 { 1 } else { continue }; n[i][hp * 2 + k] += 1 } }
        p.wait().unwrap(); let mut s = String::new(); for (i, v) in sv.iter().enumerate() { s += &format!("{c}\t{}\t{}\t{}\t{}\t{}\n", v.0, v.1 as char, v.2 as char, v.3, n[i].iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t")) } o.lock().unwrap().write_all(s.as_bytes()).unwrap(); }) }).collect();
    for t in th { t.join().unwrap() } println!("done");
}
