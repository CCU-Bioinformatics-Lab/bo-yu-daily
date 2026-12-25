use std::io::{BufRead, BufReader, Read};
use std::collections::HashMap;
pub fn gz(p: &str) -> Box<dyn BufRead + Send> {
    let f = std::fs::File::open(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    if p.ends_with(".gz") || p.ends_with(".RDS") { Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)))) } else { Box::new(BufReader::with_capacity(1 << 20, f)) }
}
pub fn median(v: &mut Vec<f64>) -> f64 { if v.is_empty() { return f64::NAN } v.sort_by(|a, b| a.partial_cmp(b).unwrap()); let n = v.len(); if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 } }
pub fn quant(v: &mut Vec<f64>, q: f64) -> f64 { if v.is_empty() { return f64::NAN } v.sort_by(|a, b| a.partial_cmp(b).unwrap()); let x = q * (v.len() - 1) as f64; let i = x.floor() as usize; let j = (i + 1).min(v.len() - 1); v[i] + (x - i as f64) * (v[j] - v[i]) }
#[derive(Clone, Debug)]
pub enum R { Null, Lgl(Vec<i32>), Int(Vec<i32>), Real(Vec<f64>), Str(Vec<Option<String>>), List(Vec<Obj>), Pair(Vec<(String, Obj)>), Other(u8) }
#[derive(Clone, Debug)]
pub struct Obj { pub v: R, pub a: HashMap<String, Obj> }
impl Obj {
    fn new(v: R) -> Obj { Obj { v, a: HashMap::new() } }
    pub fn strs(&self) -> Vec<String> { match &self.v { R::Str(s) => s.iter().map(|x| x.clone().unwrap_or("NA".into())).collect(), R::Int(s) => { if let Some(l) = self.a.get("levels") { let l = l.strs(); s.iter().map(|&i| if i < 1 { "NA".into() } else { l[i as usize - 1].clone() }).collect() } else { s.iter().map(|x| x.to_string()).collect() } } R::Real(s) => s.iter().map(|x| x.to_string()).collect(), R::Lgl(s) => s.iter().map(|x| x.to_string()).collect(), _ => vec![] } }
    pub fn names(&self) -> Vec<String> { self.a.get("names").map(|x| x.strs()).unwrap_or_default() }
    pub fn dim(&self) -> Vec<i32> { match self.a.get("dim").map(|x| &x.v) { Some(R::Int(d)) => d.clone(), _ => vec![] } }
    pub fn dimnames(&self, i: usize) -> Vec<String> { match self.a.get("dimnames").map(|x| &x.v) { Some(R::List(d)) => d[i].strs(), _ => vec![] } }
    pub fn get(&self, n: &str) -> Option<&Obj> { if let R::List(l) = &self.v { self.names().iter().position(|x| x == n).map(|i| &l[i]) } else { None } }
    pub fn len(&self) -> usize { match &self.v { R::Lgl(x) | R::Int(x) => x.len(), R::Real(x) => x.len(), R::Str(x) => x.len(), R::List(x) => x.len(), R::Pair(x) => x.len(), _ => 0 } }
    pub fn is_empty(&self) -> bool { self.len() == 0 }
    pub fn show(&self, d: usize, max: usize, name: &str) { let k = match &self.v { R::Null => "NULL", R::Lgl(_) => "lgl", R::Int(_) => "int", R::Real(_) => "real", R::Str(_) => "str", R::List(_) => "list", R::Pair(_) => "pairlist", R::Other(_) => "other" }; let s = self.strs(); println!("{}{} <{}> n={} dim={:?} {:?}", "  ".repeat(d), name, k, self.len(), self.dim(), s.iter().take(6).collect::<Vec<_>>()); if d < max { if let R::List(l) = &self.v { let n = self.names(); for (i, o) in l.iter().enumerate().take(60) { o.show(d + 1, max, n.get(i).map(|s| s.as_str()).unwrap_or("-")) } } } }
}
pub struct Rds { b: Vec<u8>, p: usize, refs: Vec<Obj> }
impl Rds {
    pub fn read(path: &str) -> Obj { let mut b = vec![]; gz(path).read_to_end(&mut b).unwrap(); let mut r = Rds { b, p: 0, refs: vec![] }; assert_eq!(&r.b[..2], b"X\n"); r.p = 2; let v = r.i(); r.p += 8; if v == 3 { let n = r.i() as usize; r.p += n } r.item() }
    fn i(&mut self) -> i32 { let x = i32::from_be_bytes(self.b[self.p..self.p + 4].try_into().unwrap()); self.p += 4; x }
    fn f(&mut self) -> f64 { let x = f64::from_be_bytes(self.b[self.p..self.p + 8].try_into().unwrap()); self.p += 8; x }
    fn n(&mut self) -> usize { let x = self.i(); if x == -1 { let h = self.i() as u32 as usize; let l = self.i() as u32 as usize; (h << 32) | l } else { x as usize } }
    fn attrs(&mut self, o: &mut Obj) { if let R::Pair(p) = self.item().v { for (k, v) in p { o.a.insert(k, v); } } }
    fn item(&mut self) -> Obj {
        let fl = self.i() as u32; let t = (fl & 255) as u8; let ha = fl & 512 != 0; let ht = fl & 1024 != 0;
        match t {
            254 | 253 | 242 | 241 | 251 | 252 => Obj::new(R::Null),
            255 => { let mut k = (fl >> 8) as usize; if k == 0 { k = self.i() as usize } self.refs[k - 1].clone() }
            1 => { let s = self.item(); self.refs.push(s.clone()); s }
            249 | 250 => { self.i(); let n = self.i(); for _ in 0..n { self.item(); } let o = Obj::new(R::Other(t)); self.refs.push(o.clone()); o }
            4 => { self.i(); let o = Obj::new(R::Other(4)); self.refs.push(o.clone()); for _ in 0..4 { self.item(); } o }
            2 | 6 | 3 | 5 | 239 | 240 => { let mut out = vec![]; let mut o = Obj::new(R::Null); let at = if t == 239 || t == 240 { true } else { ha }; if at { let mut d = Obj::new(R::Null); self.attrs(&mut d); if out.is_empty() { o.a = d.a } } let tg = if ht { self.item().strs().first().cloned().unwrap_or_default() } else { String::new() }; out.push((tg, self.item()));
                let cdr = self.item(); if let R::Pair(p) = cdr.v { out.extend(p) } o.v = R::Pair(out); o }
            9 => { let n = self.i(); if n == -1 { return Obj::new(R::Str(vec![None])) } let s = String::from_utf8_lossy(&self.b[self.p..self.p + n as usize]).into_owned(); self.p += n as usize; Obj::new(R::Str(vec![Some(s)])) }
            10 | 13 => { let n = self.n(); let v = (0..n).map(|_| self.i()).collect(); let mut o = Obj::new(if t == 10 { R::Lgl(v) } else { R::Int(v) }); if ha { self.attrs(&mut o) } o }
            14 => { let n = self.n(); let v = (0..n).map(|_| self.f()).collect(); let mut o = Obj::new(R::Real(v)); if ha { self.attrs(&mut o) } o }
            16 => { let n = self.n(); let v = (0..n).map(|_| if let R::Str(s) = self.item().v { s[0].clone() } else { None }).collect(); let mut o = Obj::new(R::Str(v)); if ha { self.attrs(&mut o) } o }
            19 | 20 => { let n = self.n(); let v = (0..n).map(|_| self.item()).collect(); let mut o = Obj::new(R::List(v)); if ha { self.attrs(&mut o) } o }
            238 => { let info = self.item(); let state = self.item(); let mut o = Obj::new(R::Null); let at = self.item(); let cls = if let R::Pair(p) = &info.v { p[0].1.strs().first().cloned().unwrap_or_default() } else { String::new() };
                o.v = match (cls.as_str(), &state.v) { ("compact_intseq", R::Real(x)) => R::Int((0..x[0] as usize).map(|k| (x[1] + k as f64 * x[2]) as i32).collect()), ("deferred_string", R::Pair(p)) => R::Str(p[0].1.strs().into_iter().map(Some).collect()), (c, R::Pair(p)) if c.starts_with("wrap") => p[0].1.v.clone(), (c, R::List(p)) if c.starts_with("wrap") => p[0].v.clone(), _ => panic!("altrep {cls}") };
                if let R::Pair(p) = at.v { for (k, v) in p { o.a.insert(k, v); } } o }
            7 | 8 => { let n = self.i() as usize; self.p += n; Obj::new(R::Other(t)) }
            _ => panic!("type {t} at {}", self.p),
        }
    }
}
