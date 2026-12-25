//! inputcheck <set> <seed,…>：重新模擬（同 seed），把方法讀到的每個欄位和模擬器的來源逐欄比；
//!   條數一律從逐條 read 的檔案重數，不看模擬器自己的加總表。
//! inputcheck <set> <seed,…> --broken：先把輸入弄壞（每種欄位各改一處）再做同樣的檢查，應該全部抓到。
use exp::sets::*;
use exp::*;
use std::collections::{BTreeMap, HashMap};
use std::{fs, process::Command};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let broken = a.iter().any(|x| x == "--broken");
    let mut bad: BTreeMap<&str, usize> = BTreeMap::new();
    let mut n: BTreeMap<&str, usize> = BTreeMap::new();
    for seed in a[1].split(',').map(|x| x.parse::<u64>().unwrap()) {
        let s = spec(&a[0], seed);
        let sim = format!("{DATA}/check/{}_s{seed}", a[0]);
        fs::create_dir_all(&sim).unwrap();
        let o = Command::new(format!("{DATA}/bin/diplosim_rs")).args(command(&s, seed, &sim)).output().unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let d = format!("{}/in", dir(&a[0], seed));
        let mut hp = table(&format!("{d}/data_hp.tsv")).unwrap();
        let mut pairs = table(&format!("{d}/pairs.tsv")).unwrap();
        let mut reads = table(&format!("{d}/reads.tsv")).unwrap();
        let mut pos = table(&format!("{d}/pos.tsv")).unwrap();
        let mut tree = table(&format!("{d}/truth_tree.tsv")).unwrap();
        let mut truth = table(&format!("{d}/truth.tsv")).unwrap();
        if broken {
            let bump = |r: &mut Rec, c: &str| *r.get_mut(c).unwrap() = (r[c].parse::<f64>().unwrap() + 1.0).to_string();
            for c in ["alt_hp1", "ref_hp1", "alt_hp2", "ref_hp2", "alt_counts", "ref_counts", "cn_hp1", "tumour_content"] {
                bump(&mut hp[3], c);
            }
            let flip = if hp[5]["snv_hp"] == "HP1" { "HP2" } else { "HP1" };
            hp[5].insert("snv_hp".into(), flip.into());
            bump(&mut pairs[0], "n10");
            let r = reads[0]["snvs"].replacen(":1", ":0", 1);
            let r = if r == reads[0]["snvs"] { r.replacen(":0", ":1", 1) } else { r };
            reads[0].insert("snvs".into(), r);
            bump(&mut pos[2], "pos");
            bump(&mut tree[1], "true_ccf");
            let c = truth[0]["clone"].clone();
            let other = truth.iter().find(|r| r["clone"] != c).unwrap()["clone"].clone();
            truth[0].insert("clone".into(), other);
        }
        // ---- 從逐條 read 重數 ----
        let src = table(&format!("{sim}/diplosim.tsv")).unwrap();
        let hap = |r: &Rec| if r["ALLELE"] == "A" { "HP1" } else { "HP2" };
        let by: HashMap<&str, &Rec> = src.iter().map(|r| (r["VAR_POS"].as_str(), r)).collect();
        let mut cnt: HashMap<(String, String, bool), i64> = HashMap::new();
        let mut pair: HashMap<(String, String), [i64; 4]> = HashMap::new();
        let mut multi: HashMap<String, Vec<String>> = HashMap::new();
        for r in table(&format!("{sim}/diplosim_read_patterns.tsv")).unwrap() {
            let list = |c: &str| -> Vec<(String, bool)> { r[c].split(',').filter_map(|x| x.split_once(':')).map(|(v, a)| (v.to_string(), a == "1")).collect() };
            let own: Vec<(String, bool)> = list("SNVS").into_iter().filter(|x| by.contains_key(x.0.as_str())).collect();
            for (v, a) in &own {
                *cnt.entry((v.clone(), r["HP"].clone(), *a)).or_default() += 1;
            }
            for v in r["OTHER_HP_SNVS"].split(',').map(|x| x.split(':').next().unwrap()).filter(|x| by.contains_key(x)) {
                *cnt.entry((v.to_string(), r["HP"].clone(), false)).or_default() += 1;
            }
            for i in 0..own.len() {
                for j in 0..own.len() {
                    if i != j {
                        pair.entry((own[i].0.clone(), own[j].0.clone())).or_default()[match (own[i].1, own[j].1) { (true, true) => 0, (true, false) => 1, (false, true) => 2, _ => 3 }] += 1;
                    }
                }
            }
            if own.len() > 1 {
                let mut v: Vec<String> = own.iter().map(|(v, a)| format!("m{v}:{}", *a as u8)).collect();
                v.sort();
                multi.insert(r["READ_ID"].clone(), v);
            }
        }
        let mut check = |f: &'static str, ok: bool| {
            *n.entry(f).or_default() += 1;
            *bad.entry(f).or_default() += !ok as usize;
        };
        let int = |x: &str| x.parse::<f64>().unwrap() as i64;
        check("rows", hp.len() == src.len() && truth.len() == src.len() && pos.len() == src.len());
        let props = table(&format!("{sim}/diplosim_cloneprops.tsv")).unwrap();
        let normal: f64 = props.iter().find(|r| r["Is_Normal"] == "Yes").unwrap()["Proportion"].parse().unwrap();
        for (((r, t), p), q) in hp.iter().zip(&truth).zip(&pos).zip(&src) {
            let v = r["mutation_id"][1..].to_string();
            let c = |h: &str, a: bool| cnt.get(&(v.clone(), h.to_string(), a)).copied().unwrap_or(0);
            for (f, h, x) in [("alt_hp1", "HP1", true), ("ref_hp1", "HP1", false), ("alt_hp2", "HP2", true), ("ref_hp2", "HP2", false)] {
                check(f, int(&r[f]) == c(h, x));
            }
            check("alt_counts", int(&r["alt_counts"]) == c("HP1", true) + c("HP2", true));
            check("ref_counts", int(&r["ref_counts"]) == c("HP1", false) + c("HP2", false));
            check("snv_hp", r["snv_hp"] == if c("HP1", true) + c("HP2", true) == 0 { "NA" } else { hap(q) });
            check("cn_hp1", r["cn_hp1"] == "1" && r["cn_hp2"] == "1" && q["CN_A"].parse() == Ok(1.0) && q["CN_B"].parse() == Ok(1.0));
            // purity 帶誤差的組：和真值的差要在 4.5 個標準差內（且在 0.05–1）
            let given = r["tumour_content"].parse::<f64>().unwrap();
            check("tumour_content", (given - (1.0 - normal)).abs() < 4.5 * s.purity_error + 1e-6 && given <= 1.0);
            check("pos", p["pos"] == q["POS"] && p["chr"] == q["CHR"] && p["mutation_id"] == r["mutation_id"]);
            check("truth_clone", t["clone"] == q["CLUSTER"] && t["mutation_id"] == r["mutation_id"]);
        }
        for r in &pairs {
            let k = (r["mutation_i"][1..].to_string(), r["mutation_j"][1..].to_string());
            // 沒有任何 read 同時蓋到的 pair 在來源裡不存在，等於四種都 0 條
            check("pairs", pair.get(&k).copied().unwrap_or_default() == ["n11", "n10", "n01", "n00"].map(|c| int(&r[c])));
        }
        let own: HashMap<&str, &str> = hp.iter().map(|r| (r["mutation_id"].as_str(), r["snv_hp"].as_str())).collect();
        check("reads", reads.len() == multi.values().filter(|v| v.iter().filter(|x| own[x.split(':').next().unwrap()] != "NA").count() > 1).count());
        for r in &reads {
            let mut v: Vec<String> = r["snvs"].split(',').map(String::from).collect();
            v.sort();
            let mut w = multi.get(&r["read_id"]).cloned().unwrap_or_default();
            w.retain(|x| own[x.split(':').next().unwrap()] != "NA");
            check("reads", v == w);
        }
        // 每個 clone 的 CCF 從細胞比例與樹的邊重算
        let up: HashMap<String, String> = table(&format!("{sim}/diplosim_treeedges.tsv")).unwrap().into_iter().map(|e| (e["Child"].clone(), e["Parent"].clone())).collect();
        for r in &tree {
            let share: f64 = props
                .iter()
                .filter(|p| {
                    let mut x = Some(&p["Clone"]);
                    while x.is_some_and(|y| *y != r["clone"]) {
                        x = up.get(x.unwrap());
                    }
                    x.is_some()
                })
                .map(|p| p["Proportion"].parse::<f64>().unwrap())
                .sum();
            check("truth_ccf", (share / (1.0 - normal) - r["true_ccf"].parse::<f64>().unwrap()).abs() < 1e-3);
        }
    }
    for (f, k) in &n {
        println!("FIELD {f} {} {} of {k} differ", if bad[f] == 0 { "ok" } else { "bad" }, bad[f]);
    }
}
