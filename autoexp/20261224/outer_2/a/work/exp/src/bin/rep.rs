//! rep：HG008 同一份 bulk 的 ONT 與 HiFi，依選殖株有沒有確認，看低 VAF SNV 能不能互相重現、是不是 1/f²。標籤只用來分層。
use exp::*;
use std::collections::HashMap;
fn get(p: &str) -> HashMap<String, (f64, f64)> {
    table(&format!("{p}/data_hp.tsv")).unwrap().into_iter().filter(|r| r["cn_hp1"] == "1" && r["cn_hp2"] == "1" && r["snv_hp"] != "NA").map(|r| {
        let g = |c: String| r[&c].parse::<f64>().unwrap();
        let h = r["snv_hp"].to_lowercase();
        (r["mutation_id"].clone(), (g(format!("alt_{h}")), g(format!("alt_{h}")) + g(format!("ref_{h}"))))
    }).collect()
}
fn main() {
    let (o, h) = (get("/bip8_disk/boyu114/hg008_haploclone/input"), get("/bip8_disk/boyu114/hg008_haploclone_pacbio/input"));
    println!("ONT {} HiFi {} SNVs in 1+1", o.len(), h.len());
    let clean: std::collections::HashSet<String> = table("/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224/hg008/ontf/in/data_hp.tsv").unwrap().into_iter().map(|r| r["mutation_id"].clone()).collect();
    let lab: HashMap<String, String> = std::fs::read_to_string("/bip8_disk/boyu114/hg008_haploclone/input/labels.tsv").unwrap().lines().skip(1).map(|l| { let (a, b) = l.split_once('\t').unwrap(); (a.to_string(), b.to_string()) }).collect();
    let edges = [0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.01];
    let hh: Vec<usize> = edges_count(&h);
    println!("HiFi table on-HP VAF counts, bins 0.1: {hh:?}");
    println!("ONT table on-HP VAF counts, bins 0.1: {:?}", edges_count(&o));
    for (name, f) in [("all", 0), ("read-filtered (ontf)", 1)] {
        for un in [true, false] {
            println!("{name}\t{}\nONT on-HP VAF\tn\tin HiFi table\tHiFi mean VAF\texpected 1/f2 (scaled to 0.15-0.2)", if un { "not labelled by clones" } else { "labelled" });
            let rows: Vec<(f64, Option<f64>)> = o.iter().filter(|(m, x)| x.1 >= 10.0 && (f == 0 || clean.contains(*m)) && lab.get(*m).is_none_or(|x| x.starts_with("none")) == un).map(|(m, x)| (x.0 / x.1, h.get(m).filter(|y| y.1 >= 10.0).map(|y| y.0 / y.1))).collect();
            let base = rows.iter().filter(|x| x.0 >= 0.15 && x.0 < 0.2).count() as f64 / (1.0 / 0.15 - 1.0 / 0.2);
            for w in edges.windows(2) {
                let v: Vec<&(f64, Option<f64>)> = rows.iter().filter(|x| x.0 >= w[0] && x.0 < w[1]).collect();
                let y: Vec<f64> = v.iter().filter_map(|x| x.1).collect();
                println!("{:.2}-{:.2}\t{}\t{}\t{:.3}\t{}", w[0], w[1], v.len(), y.len(), y.iter().sum::<f64>() / y.len().max(1) as f64, if w[0] > 0.0 { format!("{:.0}", base * (1.0 / w[0] - 1.0 / w[1])) } else { "-".into() });
            }
        }
    }
}
fn edges_count(m: &HashMap<String, (f64, f64)>) -> Vec<usize> {
    let mut v = vec![0; 11];
    m.values().filter(|x| x.1 >= 10.0).for_each(|x| v[(x.0 / x.1 * 10.0) as usize] += 1);
    v
}
