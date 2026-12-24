//! 這次執行共用的讀檔、轉檔、評分、檢定。每個步驟一個 src/bin/<步驟>.rs。
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;
use std::sync::Mutex;
use std::{fs, io};

pub mod mix;
pub mod sets;
pub mod smc;

pub type Res<T> = Result<T, String>;
pub type Rec = HashMap<String, String>;
/// clone -> 親代（主幹的親代是 "root"）
pub type Parents = BTreeMap<String, String>;

/// 一個評估單位的結果；gate 用它算分數、配對差值與 p 值。
pub struct Row {
    /// 評估單位，例如 `210001.r0`；不同做法要用同樣的名稱
    pub unit: String,
    /// 獨立單位，例如同一棵樹的多次重抽都寫 `210001`
    pub group: String,
    /// 主指標：這個單位整個答對了嗎
    pub ok: bool,
    /// 中間量：連續、每個單位都算得出來（`gate mid` 登記的那一個）
    pub mid: f64,
    /// 能支持正解的證據有幾筆
    pub evidence: u64,
    /// 那些證據最後被放到哪裡（答錯而且 evidence > 0 時必填）
    pub place: String,
}

pub fn trace(rows: &[Row]) -> String {
    let mut s = String::from("unit\tgroup\toutcome\tmid\tevidence\twhere\n");
    for r in rows {
        s += &format!("{}\t{}\t{}\t{}\t{}\t{}\n", r.unit, r.group, if r.ok { "ok" } else { "wrong" }, r.mid, r.evidence, r.place);
    }
    s
}

pub fn write_trace(path: impl AsRef<Path>, rows: &[Row]) -> io::Result<()> {
    fs::write(path, trace(rows))
}

// ---------- 讀檔與平行 ----------
pub fn table(p: &str) -> Res<Vec<Rec>> {
    let t = fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let mut l = t.lines();
    let h: Vec<&str> = l.next().ok_or(format!("{p}: empty"))?.split('\t').collect();
    Ok(l.map(|x| h.iter().map(|c| c.to_string()).zip(x.split('\t').map(String::from)).collect()).collect())
}

/// 對所有工作執行 `f`，用 `n` 條執行緒；結果照工作順序。
pub fn parallel<J: Sync, R: Send>(jobs: &[J], n: usize, f: impl Fn(&J) -> R + Sync) -> Vec<R> {
    let next = Mutex::new(0usize);
    let out: Mutex<Vec<Option<R>>> = Mutex::new((0..jobs.len()).map(|_| None).collect());
    std::thread::scope(|s| {
        for _ in 0..n.min(jobs.len()).max(1) {
            s.spawn(|| loop {
                let i = {
                    let mut g = next.lock().unwrap();
                    let i = *g;
                    *g += 1;
                    i
                };
                if i >= jobs.len() {
                    break;
                }
                let r = f(&jobs[i]);
                out.lock().unwrap()[i] = Some(r);
            });
        }
    });
    out.into_inner().unwrap().into_iter().map(|x| x.unwrap()).collect()
}

// ---------- 轉檔（取代 tools/diplosim_to_haploclone.py 的 1+1 路徑，輸出逐位元相同） ----------
fn int(x: &str) -> Res<i64> {
    x.parse::<f64>().map(|v| v.trunc() as i64).map_err(|e| format!("{x}: {e}"))
}

/// Python 的 round(x, 4) 後用 repr 印出。
fn round4(x: f64) -> String {
    format!("{:?}", format!("{x:.4}").parse::<f64>().unwrap())
}

/// diplosim 的輸出資料夾 -> haploclone 輸入＋真值＋`reads.tsv`（每條蓋到 ≥ 2 個同 HP SNV 的 read）。只收拷貝數 1+1。
pub fn convert(src: &str, out: &str) -> Res<()> {
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    let rows = table(&format!("{src}/diplosim.tsv"))?;
    let edges = table(&format!("{src}/diplosim_treeedges.tsv"))?;
    let props = table(&format!("{src}/diplosim_cloneprops.tsv"))?;
    let base_cols = "mutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content";
    let mut base = format!("{base_cols}\r\n");
    let mut hp = format!("{base_cols}\tsnv_hp\tcn_hp1\tcn_hp2\tref_hp1\talt_hp1\tref_hp2\talt_hp2\tref_unphased\talt_unphased\tsegment_id\r\n");
    let mut truth = String::from("mutation_id\tclone\tallele\ttrue_ccf\r\n");
    let mut own: HashMap<&str, &str> = HashMap::new();
    for r in &rows {
        for c in ["CN_A", "CN_B"] {
            if r[c].parse::<f64>().map_err(|e| e.to_string())? != 1.0 {
                return Err(format!("{src}: {c} is not 1 at SNV {}", r["VAR_POS"]));
            }
        }
        let (rf, al) = (int(&r["REF_COUNT"])?, int(&r["VAR_COUNT"])?);
        let (r1, a1, r2, a2) = (int(&r["HP1_REF"])?, int(&r["HP1_ALT"])?, int(&r["HP2_REF"])?, int(&r["HP2_ALT"])?);
        if rf != r1 + r2 || al != a1 + a2 {
            return Err(format!("{src}: HP counts do not add up at SNV {}", r["VAR_POS"]));
        }
        let h = if a1 > a2 { "HP1" } else if a2 > a1 { "HP2" } else { "NA" };
        own.insert(&r["VAR_POS"], h);
        let b = format!("m{}\tS1\t{rf}\t{al}\t1\t1\t2\t{}", r["VAR_POS"], r["PURITY"]);
        base += &format!("{b}\r\n");
        hp += &format!("{b}\t{h}\t1\t1\t{r1}\t{a1}\t{r2}\t{a2}\t0\t0\ts1\r\n");
        truth += &format!("m{}\t{}\t{}\t{}\r\n", r["VAR_POS"], r["CLUSTER"], r["ALLELE"], r["TRUE_CCF"]);
    }
    let mut pos = String::from("mutation_id\tchr\tpos\n");
    for r in &rows {
        pos += &format!("m{}\t{}\t{}\n", r["VAR_POS"], r["CHR"], r["POS"]);
    }
    let mut pairs = String::from("mutation_i\tmutation_j\thap\tn11\tn10\tn01\tn00\r\n");
    for q in table(&format!("{src}/diplosim_pairs.tsv"))? {
        pairs += &format!("m{}\tm{}\t{}\t{}\t{}\t{}\t{}\r\n", q["VAR_POS_I"], q["VAR_POS_J"], q["HAP"], q["N11"], q["N10"], q["N01"], q["N00"]);
    }
    let mut reads = String::from("read_id\thap\tsnvs\n");
    for q in table(&format!("{src}/diplosim_read_patterns.tsv"))? {
        let s: Vec<String> = q["SNVS"]
            .split([',', ';'])
            .filter_map(|x| x.split_once(':'))
            .filter(|(v, _)| own.get(v).is_some_and(|h| *h == q["HP"]))
            .map(|(v, a)| format!("m{v}:{a}"))
            .collect();
        if s.len() > 1 {
            reads += &format!("{}\t{}\t{}\n", q["READ_ID"], q["HP"], s.join(","));
        }
    }
    // 真值樹：從 normal 往下，先走完一個子代的整支再走下一個（和舊程式同序）
    let normal = props.iter().find(|r| r["Is_Normal"] == "Yes").ok_or("no normal clone")?;
    let share: HashMap<&str, f64> = props.iter().map(|r| (r["Clone"].as_str(), r["Proportion"].parse().unwrap())).collect();
    let mut kids: HashMap<&str, Vec<&str>> = HashMap::new();
    for e in &edges {
        kids.entry(&e["Parent"]).or_default().push(&e["Child"]);
    }
    fn subtree<'a>(n: &'a str, kids: &HashMap<&'a str, Vec<&'a str>>) -> Vec<&'a str> {
        let mut v = vec![n];
        for c in kids.get(n).into_iter().flatten() {
            v.extend(subtree(c, kids));
        }
        v
    }
    let root = normal["Clone"].as_str();
    let purity = 1.0 - share[root];
    let up: HashMap<&str, &str> = edges.iter().map(|e| (e["Child"].as_str(), e["Parent"].as_str())).collect();
    let mut tree = String::from("clone\tparent\ttrue_ccf\r\n");
    for c in &subtree(root, &kids)[1..] {
        let s: f64 = subtree(c, &kids).iter().map(|m| share[m]).sum();
        tree += &format!("{c}\t{}\t{}\r\n", if up[c] == root { "root" } else { up[c] }, round4(s / purity));
    }
    let seg = "segment_id\tsample_id\ta_hp1\ta_hp2\tb_hp1\tb_hp2\tphi\ns1\tS1\t1\t1\t1\t1\t0\n";
    let files = [("data.tsv", base.as_str()), ("data_hp.tsv", &hp), ("truth.tsv", &truth), ("pairs.tsv", &pairs), ("segments.tsv", seg), ("truth_tree.tsv", &tree), ("reads.tsv", &reads), ("pos.tsv", &pos)];
    for (f, t) in files {
        fs::write(format!("{out}/{f}"), t).map_err(|e| format!("{out}/{f}: {e}"))?;
    }
    Ok(())
}

// ---------- 樹 ----------
pub fn parents(p: &str) -> Res<Parents> {
    Ok(table(p)?.iter().map(|r| (r["clone"].clone(), r["parent"].clone())).collect())
}

/// newick（內部節點有名字，例如 (((2)1)0)root;）-> {節點: 親代}
pub fn newick(t: &str) -> Parents {
    let (mut out, mut open, mut top): (Parents, Vec<Vec<String>>, Vec<String>) = (Parents::new(), vec![], vec![]);
    let (mut name, mut kids): (String, Vec<String>) = (String::new(), vec![]);
    for ch in t.trim().chars() {
        match ch {
            '(' => open.push(std::mem::take(&mut top)),
            ',' | ')' | ';' => {
                let n = name.split(':').next().unwrap().to_string();
                name.clear();
                for k in kids.drain(..) {
                    out.insert(k, n.clone());
                }
                top.push(n);
                if ch == ')' {
                    kids = std::mem::replace(&mut top, open.pop().expect("balanced brackets"));
                }
            }
            _ => name.push(ch),
        }
    }
    out
}

/// 有根、不看名字的樹形，寫成排序過的括號字串。
pub fn shape(par: &Parents) -> String {
    fn f(c: Option<&str>, par: &Parents) -> String {
        let mut k: Vec<String> =
            par.iter().filter(|(_, p)| c.map_or(!par.contains_key(*p), |c| *p == c)).map(|(x, _)| f(Some(x), par)).collect();
        k.sort();
        format!("({})", k.concat())
    }
    f(None, par)
}

/// 拿掉看得到的 SNV 少於 `m` 個的 clone（子代接到它的親代）。
pub fn prune(tree: &Parents, seen: &HashMap<String, usize>, m: usize) -> Parents {
    let mut t = tree.clone();
    for c in tree.keys().filter(|c| seen.get(*c).copied().unwrap_or(0) < m) {
        let up = t.remove(c).unwrap();
        for p in t.values_mut() {
            if p == c {
                *p = up.clone();
            }
        }
    }
    t
}

// ---------- 評分 ----------
/// 一個做法在一棵樹上的答案。
pub struct Answer {
    /// mutation_id -> 群
    pub cluster: HashMap<String, String>,
    /// 群 -> 親代群
    pub tree: Parents,
}

/// `<arm>/clusters.tsv`（mutation_id, cluster_id）與 `<arm>/tree.tsv`（clone, parent）。
pub fn answer(dir: &str) -> Res<Answer> {
    let cluster = table(&format!("{dir}/clusters.tsv"))?.into_iter().map(|r| (r["mutation_id"].clone(), r["cluster_id"].clone())).collect();
    Ok(Answer { cluster, tree: parents(&format!("{dir}/tree.tsv"))? })
}

#[derive(Debug, Clone, PartialEq)]
pub struct Score {
    /// 看得到 ≥ 5 個、≥ 1 個 SNV 的真 clone 數，與全部真 clone 數
    pub k5: usize,
    pub k1: usize,
    pub all: usize,
    /// 答案的群數
    pub k: usize,
    pub k_ok: bool,
    pub tree_ok: bool,
    /// 群數和真值差幾群（取 k5、k1 中較近的）
    pub off: usize,
    /// 最難分的那對真 clone 在答案裡的分離度（0＝完全混在一起，1＝完全分開）
    pub sep: f64,
    pub worst: (String, String),
}

/// 兩個 clone 的 SNV 在各群的分布差（總變異距離）。
fn apart(a: &HashMap<&str, f64>, b: &HashMap<&str, f64>) -> f64 {
    let keys: HashSet<&str> = a.keys().chain(b.keys()).copied().collect();
    let (sa, sb): (f64, f64) = (a.values().sum(), b.values().sum());
    0.5 * keys.iter().map(|k| (a.get(k).unwrap_or(&0.0) / sa - b.get(k).unwrap_or(&0.0) / sb).abs()).sum::<f64>()
}

/// `seen`：看得到的 SNV（自己 HP 上 alt ≥ 1）。`clone`：真值。
pub fn grade(clone: &HashMap<String, String>, full: &Parents, seen: &[String], ans: &Answer) -> Score {
    let mut n: HashMap<String, usize> = HashMap::new();
    let mut spread: BTreeMap<&str, HashMap<&str, f64>> = BTreeMap::new();
    let mut used: HashSet<&str> = HashSet::new();
    for m in seen {
        *n.entry(clone[m].clone()).or_default() += 1;
        if let Some(c) = ans.cluster.get(m) {
            *spread.entry(&clone[m]).or_default().entry(c).or_default() += 1.0;
            used.insert(c);
        }
    }
    let (t5, t1) = (prune(full, &n, 5), prune(full, &n, 1));
    let k = used.len();
    // 沒有 SNV 的群不算
    let cnt: HashMap<String, usize> = ans.tree.keys().map(|c| (c.clone(), used.contains(c.as_str()) as usize)).collect();
    let s = shape(&prune(&ans.tree, &cnt, 1));
    let k_ok = k == t5.len() || k == t1.len();
    let mut worst = (1.0, (String::new(), String::new()));
    let big: Vec<&&str> = spread.keys().filter(|c| n[**c] >= 5).collect();
    for (i, a) in big.iter().enumerate() {
        for b in &big[i + 1..] {
            let d = apart(&spread[**a], &spread[**b]);
            if d < worst.0 {
                worst = (d, (a.to_string(), b.to_string()));
            }
        }
    }
    Score {
        k5: t5.len(), k1: t1.len(), all: full.len(), k, k_ok,
        tree_ok: k_ok && (s == shape(&t5) || s == shape(&t1)),
        off: k.abs_diff(t5.len()).min(k.abs_diff(t1.len())), sep: worst.0, worst: worst.1,
    }
}

/// 雙尾精確符號檢定。
pub fn sign(up: usize, down: usize) -> f64 {
    let (n, t) = (up + down, up.abs_diff(down));
    let (mut c, mut s) = (1f64, 0.0);
    for k in 0..=n {
        if k > 0 {
            c = c * (n - k + 1) as f64 / k as f64;
        }
        if k.abs_diff(n - k) >= t {
            s += c;
        }
    }
    (s / 2f64.powi(n as i32)).min(1.0)
}

// ---------- 亂數（結果只由 seed 決定） ----------
#[derive(Clone)]
pub struct Rng(u64, Option<f64>);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x5DEE_CE66_D123_4567, None)
    }
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// [0, 1)
    pub fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.unit() * n as f64) as usize
    }
    pub fn normal(&mut self) -> f64 {
        if let Some(x) = self.1.take() {
            return x;
        }
        let (u, v) = (1.0 - self.unit(), self.unit());
        let r = (-2.0 * u.ln()).sqrt();
        let (s, c) = (2.0 * std::f64::consts::PI * v).sin_cos();
        self.1 = Some(r * s);
        r * c
    }
    pub fn exp(&mut self) -> f64 {
        -(1.0 - self.unit()).ln()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn par(x: &[(&str, &str)]) -> Parents {
        x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect()
    }
    fn map(x: &[(&str, &str)]) -> HashMap<String, String> {
        x.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect()
    }

    #[test]
    fn trace_format() {
        let r = Row { unit: "t1.r0".into(), group: "t1".into(), ok: false, mid: -1.5, evidence: 2, place: "混雜群".into() };
        assert_eq!(trace(&[r]), "unit\tgroup\toutcome\tmid\tevidence\twhere\nt1.r0\tt1\twrong\t-1.5\t2\t混雜群\n");
    }
    #[test]
    fn newick_and_shape() {
        assert_eq!(newick("(((5,6)2,3)1)root;"), par(&[("1", "root"), ("2", "1"), ("3", "1"), ("5", "2"), ("6", "2")]));
        let chain = par(&[("1", "root"), ("2", "1"), ("3", "2")]);
        assert_eq!(shape(&chain), shape(&par(&[("0", "root"), ("1", "2"), ("2", "0")])));
        assert_ne!(shape(&chain), shape(&par(&[("0", "root"), ("1", "0"), ("2", "0")])));
        assert_eq!(prune(&chain, &[("1".to_string(), 9), ("3".to_string(), 9)].into(), 5), par(&[("1", "root"), ("3", "1")]));
    }
    #[test]
    fn grade_by_hand() {
        // 三個 clone 各 6 個 SNV；答案把 2 和 3 併成一群，但 3 有 2 個落在主幹群
        let names: Vec<String> = (0..18).map(|i| format!("m{i}")).collect();
        let clone: HashMap<String, String> = names.iter().enumerate().map(|(i, m)| (m.clone(), (i / 6 + 1).to_string())).collect();
        let full = par(&[("1", "root"), ("2", "1"), ("3", "2")]);
        let z = |i: usize| if i < 6 || i >= 16 { "a" } else { "b" };
        let ans = Answer { cluster: names.iter().enumerate().map(|(i, m)| (m.clone(), z(i).to_string())).collect(), tree: par(&[("a", "root"), ("b", "a")]) };
        let s = grade(&clone, &full, &names, &ans);
        assert_eq!((s.k5, s.k, s.k_ok, s.tree_ok, s.off), (3, 2, false, false, 1));
        assert!((s.sep - 2.0 / 6.0).abs() < 1e-12); // clone 2 全在 b；clone 3 有 4/6 在 b、2/6 在 a
        assert_eq!(s.worst, ("2".to_string(), "3".to_string()));
        let right = Answer { cluster: clone.clone(), tree: full.clone() };
        let s = grade(&clone, &full, &names, &right);
        assert!(s.k_ok && s.tree_ok && s.off == 0 && s.sep == 1.0);
    }
    #[test]
    fn small_clones_are_accepted_either_way() {
        // clone 3 只有 1 個看得到的 SNV：分出來或沒分出來都算對
        let clone = map(&[("a", "1"), ("b", "1"), ("c", "1"), ("d", "1"), ("e", "1"), ("f", "2"), ("g", "2"), ("h", "2"), ("i", "2"), ("j", "2"), ("k", "3")]);
        let seen: Vec<String> = "abcdefghijk".chars().map(String::from).collect();
        let full = par(&[("1", "root"), ("2", "1"), ("3", "2")]);
        let mut two = clone.clone();
        two.insert("k".into(), "2".into());
        assert!(grade(&clone, &full, &seen, &Answer { cluster: two, tree: par(&[("1", "root"), ("2", "1")]) }).k_ok);
        assert!(grade(&clone, &full, &seen, &Answer { cluster: clone.clone(), tree: full.clone() }).k_ok);
    }
    #[test]
    fn exact_test() {
        assert!((sign(6, 0) - 0.03125).abs() < 1e-12);
        assert!((sign(8, 2) - 0.109375).abs() < 1e-12);
        assert_eq!((sign(0, 0), sign(3, 3)), (1.0, 1.0));
    }
    #[test]
    fn rng_moments() {
        let mut r = Rng::new(1);
        let x: Vec<f64> = (0..200_000).map(|_| r.normal()).collect();
        let m = x.iter().sum::<f64>() / x.len() as f64;
        let v = x.iter().map(|y| (y - m).powi(2)).sum::<f64>() / x.len() as f64;
        assert!(m.abs() < 0.01 && (v - 1.0).abs() < 0.02);
    }
    #[test]
    fn python_rounding() {
        assert_eq!((round4(1.0), round4(0.08034), round4(0.5)), ("1.0".to_string(), "0.0803".to_string(), "0.5".to_string()));
    }
}
