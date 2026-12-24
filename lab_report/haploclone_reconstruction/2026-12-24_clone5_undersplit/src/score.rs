// Copied unchanged from ../2026-12-23_validation_sets/src/main.rs (tested there).
type Row = HashMap<String, String>;
type Res<T> = Result<T, String>;
type Parents = BTreeMap<String, String>;
fn table(p: &str) -> Res<Vec<Row>> {
    let t = fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let mut l = t.lines();
    let h: Vec<&str> = l.next().ok_or(format!("{p}: empty"))?.split('\t').collect();
    Ok(l.map(|x| h.iter().map(|c| c.to_string()).zip(x.split('\t').map(String::from)).collect()).collect())
}
fn parents(p: &str) -> Res<Parents> { Ok(table(p)?.iter().map(|r| (r["clone"].clone(), r["parent"].clone())).collect()) }
fn newick(t: &str) -> Parents {
    let (mut out, mut open, mut top): (Parents, Vec<Vec<String>>, Vec<String>) = (Parents::new(), vec![], vec![]);
    let (mut name, mut kids): (String, Vec<String>) = (String::new(), vec![]);
    for ch in t.trim().chars() {
        match ch {
            '(' => open.push(std::mem::take(&mut top)),
            ',' | ')' | ';' => {
                let n = name.split(':').next().unwrap().to_string();
                name.clear();
                for k in kids.drain(..) { out.insert(k, n.clone()); }
                top.push(n);
                if ch == ')' { kids = std::mem::replace(&mut top, open.pop().expect("balanced brackets")); }
            }
            _ => name.push(ch),
        }
    }
    out
}
fn shape(par: &Parents) -> String {
    fn f(c: Option<&str>, par: &Parents) -> String {
        let mut k: Vec<String> = par.iter().filter(|(_, p)| c.map_or(!par.contains_key(*p), |c| *p == c)).map(|(x, _)| f(Some(x), par)).collect();
        k.sort();
        format!("({})", k.concat())
    }
    f(None, par)
}
fn truth(tree: &Parents, seen: &HashMap<String, usize>, m: usize) -> Parents {
    let mut t = tree.clone();
    let drop: Vec<String> = tree.keys().filter(|c| seen.get(*c).copied().unwrap_or(0) < m).cloned().collect();
    for c in drop {
        let up = t.remove(&c).unwrap();
        for p in t.values_mut() { if *p == c { *p = up.clone(); } }
    }
    t
}
fn sign(up: usize, down: usize) -> f64 {
    let (n, t) = (up + down, up.abs_diff(down));
    let (mut c, mut s) = (1f64, 0.0);
    for k in 0..=n {
        if k > 0 { c = c * (n - k + 1) as f64 / k as f64; }
        if k.abs_diff(n - k) >= t { s += c; }
    }
    (s / 2f64.powi(n as i32)).min(1.0)
}
fn holm(p: &[f64]) -> Vec<f64> {
    let mut i: Vec<usize> = (0..p.len()).collect();
    i.sort_by(|a, b| p[*a].total_cmp(&p[*b]));
    let (mut out, mut top) = (vec![0.0; p.len()], 0f64);
    for (r, j) in i.into_iter().enumerate() { top = top.max((p[j] * (p.len() - r) as f64).min(1.0)); out[j] = top; }
    out
}
