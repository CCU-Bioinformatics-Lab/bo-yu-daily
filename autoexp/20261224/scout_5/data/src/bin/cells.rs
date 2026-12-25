// cells <calls_dir> <phased.vcf.gz> <sites.tsv: chrom pos ref alt label> <out_prefix> : per cell, detection of germline het alleles per haplotype in 1 Mb bins, and calls at listed SNVs
use scout5::*; use std::collections::HashMap; use std::io::{BufRead, Write}; use std::sync::{Arc, Mutex, atomic::{AtomicUsize, Ordering}};
const BIN: u32 = 1_000_000;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut het: HashMap<String, Vec<(u32, u8, u8, u8)>> = HashMap::new(); // pos, ref, alt, hap carrying ALT
    for l in gz(&a[2]).lines() { let l = l.unwrap(); if l.starts_with('#') { continue } let f: Vec<&str> = l.split('\t').collect(); if f[3].len() != 1 || f[4].len() != 1 { continue } let g = f[9].split(':').next().unwrap(); let h = match g { "1|0" => 1, "0|1" => 2, _ => continue }; het.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), f[3].as_bytes()[0], f[4].as_bytes()[0], h)); }
    for v in het.values_mut() { v.sort(); v.dedup_by_key(|x| x.0); }
    eprintln!("hets {}", het.values().map(|v| v.len()).sum::<usize>());
    let mut sites: HashMap<String, HashMap<u32, (u8, u8, String)>> = HashMap::new();
    for l in gz(&a[3]).lines().skip(1) { let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); sites.entry(f[0].into()).or_default().insert(f[1].parse().unwrap(), (f[2].as_bytes()[0], f[3].as_bytes()[0], f[4].into())); }
    let mut files: Vec<_> = std::fs::read_dir(&a[1]).unwrap().map(|e| e.unwrap().path()).collect(); files.sort();
    let (het, sites, files, next) = (Arc::new(het), Arc::new(sites), Arc::new(files), Arc::new(AtomicUsize::new(0)));
    let mut b = std::io::BufWriter::new(std::fs::File::create(format!("{}_bins.tsv", a[4])).unwrap()); writeln!(b, "cell\tchrom\tbin\tn1\tc1\thom1\tn2\tc2\thom2\talt1\tdp1\talt2\tdp2").unwrap(); let b = Arc::new(Mutex::new(b));
    let mut s = std::io::BufWriter::new(std::fs::File::create(format!("{}_sites.tsv", a[4])).unwrap()); writeln!(s, "chrom\tpos\tref\talt\tlabel\tcell\tnalt\tdp\tqual").unwrap(); let s = Arc::new(Mutex::new(s));
    let th: Vec<_> = (0..4).map(|_| { let (het, sites, files, next, b, s) = (het.clone(), sites.clone(), files.clone(), next.clone(), b.clone(), s.clone()); std::thread::spawn(move || loop {
        let i = next.fetch_add(1, Ordering::SeqCst); if i >= files.len() { break } let p = &files[i]; let cell = p.file_name().unwrap().to_str().unwrap().split('.').next().unwrap().to_string();
        let mut c: HashMap<&str, Vec<[u32; 10]>> = HashMap::new();
        for (ch, v) in het.iter() { let e = c.entry(ch).or_insert_with(|| vec![[0; 10]; (v.last().unwrap().0 / BIN + 1) as usize]); for x in v { e[(x.0 / BIN) as usize][if x.3 == 1 { 0 } else { 3 }] += 1 } }
        let (mut cur, mut j) = (String::new(), 0usize); let mut hv: &[(u32, u8, u8, u8)] = &[]; let mut sm: Option<&HashMap<u32, (u8, u8, String)>> = None; let mut so = String::new();
        let mut r = gz(p.to_str().unwrap()); let mut l = String::new();
        loop { l.clear(); if r.read_line(&mut l).unwrap() == 0 { break } let mut it = l.trim_end().split('\t'); let ch = it.next().unwrap(); let pos: u32 = it.next().unwrap().parse().unwrap();
            if ch != cur { cur = ch.into(); j = 0; hv = het.get(ch).map(|v| &v[..]).unwrap_or(&[]); sm = sites.get(ch) }
            while j < hv.len() && hv[j].0 < pos { j += 1 }
            let is_h = j < hv.len() && hv[j].0 == pos; let st = sm.and_then(|m| m.get(&pos)); if !is_h && st.is_none() { continue }
            let rf = it.next().unwrap().as_bytes()[0]; let al = it.next().unwrap().as_bytes()[0]; let gt = it.next().unwrap(); let na: u32 = it.next().unwrap().parse().unwrap_or(0); let dp: u32 = it.next().unwrap().parse().unwrap_or(0); let q = it.next().unwrap_or(".");
            if is_h && hv[j].1 == rf && hv[j].2 == al { let e = &mut c.get_mut(ch).unwrap()[(pos / BIN) as usize]; let o = if hv[j].3 == 1 { 0 } else { 3 }; e[o + 1] += 1; if gt == "1/1" || gt == "1|1" { e[o + 2] += 1 } let k = if o == 0 { 6 } else { 8 }; e[k] += na; e[k + 1] += dp; }
            if let Some((r0, a0, lab)) = st { if *r0 == rf && *a0 == al { so += &format!("{ch}\t{pos}\t{}\t{}\t{lab}\t{cell}\t{na}\t{dp}\t{q}\n", rf as char, al as char) } } }
        let mut o = String::new(); for (ch, v) in &c { for (k, e) in v.iter().enumerate() { if e[0] + e[3] > 0 { o += &format!("{cell}\t{ch}\t{k}\t{}\n", e.iter().map(|x| x.to_string()).collect::<Vec<_>>().join("\t")) } } }
        b.lock().unwrap().write_all(o.as_bytes()).unwrap(); s.lock().unwrap().write_all(so.as_bytes()).unwrap(); }) }).collect();
    for t in th { t.join().unwrap() } println!("done {} cells", files.len());
}
