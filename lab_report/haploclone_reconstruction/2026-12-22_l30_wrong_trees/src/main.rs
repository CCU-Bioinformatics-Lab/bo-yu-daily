//! usage: l30_evidence <.../test/hg8r/L30> <test_chain.tsv> <l30 rows of test_score.txt>
//! Per tree: how much the haplotype lost by the child shows of the parent (true labels from the simulation).
use std::collections::{HashMap, HashSet};

type Row = HashMap<String, String>;
fn table(p: &str) -> Vec<Row> {
    let t = std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let mut l = t.lines();
    let h: Vec<&str> = l.next().unwrap().split('\t').collect();
    l.map(|x| h.iter().map(|c| c.to_string()).zip(x.split('\t').map(String::from)).collect()).collect()
}
fn f(r: &Row, c: &str) -> f64 { r[c].parse().unwrap_or_else(|_| panic!("{c} = {}", r[c])) }

/// Alt fraction of a parent SNV on the haplotype the child (inside the parent) lost.
fn seen(parent: f64, child: f64) -> f64 { (parent - child) / (1.0 - child) }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let ok: HashMap<String, bool> = std::fs::read_to_string(&a[3]).unwrap().lines().map(|l| (l.split_whitespace().next().unwrap().to_string(), l.contains("RIGHT"))).collect();
    println!("seed\tright\tccf_parent\tccf_child\tgap\tn_parent\tn_child\texp_alt_frac\tparent_on_lost\tparent_seen\talt_reads\tdepth_seen\texp_alt_reads_all\tchild_seen_on_lost\tfake_seen_on_lost\ttrunk_seen_on_lost");
    for t in table(&a[2]) {
        let s = &t["seed"];
        let d = format!("{}/s{s}/r0", a[1]);
        let sim = table(&format!("{d}/work/sim/diplosim.tsv"));
        let inp: HashMap<String, Row> = table(&format!("{d}/in/data_hp.tsv")).into_iter().map(|r| (r["mutation_id"].clone(), r)).collect();
        let (h, cn) = if t["hp"] == "A" { ("1", "CN_A") } else { ("2", "CN_B") };
        let (cp, cc) = (f(&t, "ccf_a"), f(&t, "ccf_b"));
        let (mut tot, mut vis, mut alt, mut dep, mut exp, mut kid, mut fake, mut trunk) = (0, 0, 0.0, 0.0, 0.0, 0, 0, 0);
        // Fake SNVs carry CN 1 in diplosim.tsv even on a lost haplotype, so the lost segments come from the real ones.
        let id = |r: &Row| format!("m{}", r["VAR_POS"]);
        let lost: HashSet<&str> = sim.iter().filter(|r| r["CLUSTER"] != "0" && f(r, cn) < 0.999).filter_map(|r| inp.get(&id(r))).map(|x| x["segment_id"].as_str()).collect();
        for r in &sim {
            let x = inp.get(&id(r));
            if !(r["CLUSTER"] != "0" && f(r, cn) < 0.999 || x.map_or(false, |x| lost.contains(x["segment_id"].as_str()))) { continue; }
            let on = x.map_or(false, |x| x["snv_hp"] == format!("HP{h}") && f(x, &format!("alt_hp{h}")) >= 1.0);
            match r["CLUSTER"].as_str() {
                "0" => fake += on as usize,
                "1" => trunk += (on && r["ALLELE"] == t["hp"]) as usize,
                "2" if r["ALLELE"] == t["hp"] => {
                    tot += 1;
                    exp += (f(r, &format!("HP{h}_REF")) + f(r, &format!("HP{h}_ALT"))) * seen(cp, cc);
                    if on {
                        let x = x.unwrap();
                        vis += 1;
                        alt += f(x, &format!("alt_hp{h}"));
                        dep += f(x, &format!("alt_hp{h}")) + f(x, &format!("ref_hp{h}"));
                    }
                }
                "3" => kid += (on && r["ALLELE"] == t["hp"]) as usize,
                _ => {}
            }
        }
        println!("{s}\t{}\t{cp}\t{cc}\t{:.4}\t{}\t{}\t{:.3}\t{tot}\t{vis}\t{alt}\t{dep}\t{exp:.1}\t{kid}\t{fake}\t{trunk}", ok[s] as u8, cp - cc, t["n_a"], t["n_b"], seen(cp, cc));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn parent_fraction() {
        assert!((super::seen(0.50, 0.45) - 0.05 / 0.55).abs() < 1e-12); // 5% of cells keep it, 55% have the haplotype
        assert_eq!(super::seen(0.4, 0.4), 0.0);
    }
}
