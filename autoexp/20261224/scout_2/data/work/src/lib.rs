use std::io::{BufRead, BufReader};
use std::process::{Command, Stdio};
/// Calls f for every line of a (possibly gzipped) file.
pub fn lines(path: &str, mut f: impl FnMut(&str)) {
    if path.ends_with(".gz") {
        let mut c = Command::new("zcat").arg(path).stdout(Stdio::piped()).spawn().unwrap();
        for l in BufReader::new(c.stdout.take().unwrap()).lines() { f(&l.unwrap()); }
        assert!(c.wait().unwrap().success(), "zcat failed: {path}");
    } else {
        for l in BufReader::new(std::fs::File::open(path).unwrap()).lines() { f(&l.unwrap()); }
    }
}
pub fn mean(v: &[f64]) -> f64 { v.iter().sum::<f64>() / v.len() as f64 }
pub fn var(v: &[f64]) -> f64 { let m = mean(v); v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() as f64 - 1.0) }
pub fn quant(v: &mut [f64], q: f64) -> f64 { v.sort_by(|a, b| a.partial_cmp(b).unwrap()); v[((v.len() - 1) as f64 * q).round() as usize] }
