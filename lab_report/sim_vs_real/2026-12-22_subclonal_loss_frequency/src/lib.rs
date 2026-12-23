//! Shared parts: table reading, merging of loss segments, Wilson interval.
use std::collections::HashMap;

/// Rows of a tab-separated table as maps from column name to value.
pub struct Table { pub col: HashMap<String, usize>, pub rows: Vec<Vec<String>> }

impl Table {
    pub fn parse(text: &str) -> Table {
        let mut it = text.lines();
        let col = it.next().expect("header").split('\t').enumerate().map(|(i, c)| (c.trim_matches('"').to_string(), i)).collect();
        Table { col, rows: it.map(|l| l.split('\t').map(|x| x.trim_matches('"').to_string()).collect()).collect() }
    }
    pub fn read(path: &str) -> Table { Table::parse(&std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"))) }
    pub fn i(&self, name: &str) -> usize { *self.col.get(name).unwrap_or_else(|| panic!("no column {name}")) }
}

pub fn num(x: &str) -> Option<f64> { x.parse::<f64>().ok().filter(|v| v.is_finite()) }

/// A stretch lost in the share `f` of the tumour cells.
#[derive(Clone, Debug, PartialEq)]
pub struct Loss { pub chr: String, pub start: f64, pub end: f64, pub len: f64, pub f: f64 }

/// Neighbouring segments (same chromosome, gap <= `gap`, share within `tol` of the event's mean) become one event.
pub fn merge(mut s: Vec<Loss>, gap: f64, tol: f64) -> Vec<Loss> {
    s.sort_by(|a, b| a.chr.cmp(&b.chr).then(a.start.total_cmp(&b.start)));
    let mut out: Vec<Loss> = Vec::new();
    for x in s {
        match out.last_mut() {
            Some(e) if e.chr == x.chr && x.start - e.end <= gap && (e.f - x.f).abs() <= tol => {
                e.f = (e.f * e.len + x.f * x.len) / (e.len + x.len);
                e.len += x.len;
                e.end = x.end;
            }
            _ => out.push(x),
        }
    }
    out
}

/// Largest total length of events whose shares fit in one window of the given width, and their mean share.
pub fn best_group(ev: &[Loss], width: f64) -> (f64, f64) {
    ev.iter().map(|a| {
        let g: Vec<&Loss> = ev.iter().filter(|b| b.f >= a.f && b.f <= a.f + width).collect();
        let l: f64 = g.iter().map(|b| b.len).sum();
        (l, g.iter().map(|b| b.f * b.len).sum::<f64>() / l)
    }).fold((0.0, 0.0), |m, x| if x.0 > m.0 { x } else { m })
}

/// "k/n = p% (Wilson 95% interval)"
pub fn rate(k: usize, n: usize) -> String {
    if n == 0 { return "0/0".into(); }
    let (p, n1, z) = (k as f64 / n as f64, n as f64, 1.959964);
    let (d, c) = (1.0 + z * z / n1, p + z * z / (2.0 * n1));
    let h = z * (p * (1.0 - p) / n1 + z * z / (4.0 * n1 * n1)).sqrt();
    format!("{k}/{n} = {:.0}% ({:.0}-{:.0})", 100.0 * p, (100.0 * (c - h) / d).max(0.0), 100.0 * (c + h) / d)
}

pub fn median(mut x: Vec<f64>) -> f64 {
    if x.is_empty() { return f64::NAN; }
    x.sort_by(f64::total_cmp);
    if x.len() % 2 == 1 { x[x.len() / 2] } else { (x[x.len() / 2 - 1] + x[x.len() / 2]) / 2.0 }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn l(chr: &str, a: f64, b: f64, f: f64) -> Loss { Loss { chr: chr.into(), start: a, end: b, len: b - a, f } }
    #[test]
    fn merging() {
        let e = merge(vec![l("8", 48.0, 76.0, 0.168), l("8", 2.0, 43.0, 0.163), l("8", 77.0, 143.0, 0.30), l("9", 143.0, 150.0, 0.30)], 6.0, 0.05);
        assert_eq!(e.len(), 3);
        assert_eq!(e[0].len, 69.0);
        assert!((e[0].f - (41.0 * 0.163 + 28.0 * 0.168) / 69.0).abs() < 1e-12);
    }
    #[test]
    fn grouping() {
        let e = [l("1", 0.0, 10.0, 0.17), l("2", 0.0, 25.0, 0.35), l("3", 0.0, 15.0, 0.39), l("4", 0.0, 30.0, 0.45)];
        let (len, f) = best_group(&e, 0.05);
        assert_eq!(len, 40.0);
        assert!((f - (25.0 * 0.35 + 15.0 * 0.39) / 40.0).abs() < 1e-12);
        assert_eq!(best_group(&[], 0.05), (0.0, 0.0));
    }
    #[test]
    fn intervals() {
        assert_eq!(rate(5, 10), "5/10 = 50% (24-76)"); // Wilson 0.2366-0.7634
        assert_eq!(median(vec![3.0, 1.0, 2.0, 10.0]), 2.5);
    }
}
