//! weigh <set>:<arm>[:<前 N 棵>] …：群數正確率照「真實腫瘤的最小 CCF 差分布」重新加權。
//! 權重來自 TRACERx 單一區域、3–5 群（`realgap`，jobs/diag-realgap-A02.log）。接近主幹的 clone 有三種算法，三種都列。
use exp::sets::*;
use exp::*;

const EDGE: [f64; 5] = [0.0, 0.02, 0.05, 0.10, 1.01];
/// 接近主幹的 clone：全部分開算；CCF ≥ 0.995 併進主幹；CCF ≥ 0.95 併進主幹
const REAL: [[f64; 4]; 3] = [[0.373, 0.257, 0.199, 0.170], [0.279, 0.276, 0.227, 0.218], [0.099, 0.176, 0.299, 0.426]];

/// 各區間的 (對, 總數) → 加權正確率與標準誤。
fn weighted(n: &[(usize, usize)], w: &[f64]) -> (f64, f64) {
    let (mut p, mut v) = (0.0, 0.0);
    for ((ok, all), w) in n.iter().zip(w) {
        let q = *ok as f64 / *all as f64;
        p += w * q;
        v += w * w * q * (1.0 - q) / *all as f64;
    }
    (p, v.sqrt())
}

fn main() {
    println!("set\tarm\ttrees\tK right\toff<=1\tgap<0.02\t0.02-0.05\t0.05-0.10\t>=0.10\tweighted, all apart\tCCF>=0.995 = trunk\tCCF>=0.95 = trunk");
    for a in std::env::args().skip(1) {
        let f: Vec<&str> = a.split(':').collect();
        let mut l = table(&format!("{DATA}/{}/list.tsv", f[0])).unwrap();
        l.truncate(f.get(2).map_or(usize::MAX, |x| x.parse().unwrap()));
        let r: Vec<Option<(usize, bool, bool)>> = parallel(&l, 16, |i| {
            let d = dir(f[0], i["seed"].parse().unwrap());
            let clone = table(&format!("{d}/in/truth.tsv")).ok()?.into_iter().map(|r| (r["mutation_id"].clone(), r["clone"].clone())).collect();
            let seen: Vec<String> = table(&format!("{d}/in/data_hp.tsv")).ok()?.into_iter().filter(|r| r["snv_hp"] != "NA").map(|r| r["mutation_id"].clone()).collect();
            let s = grade(&clone, &parents(&format!("{d}/in/truth_tree.tsv")).ok()?, &seen, &answer(&format!("{d}/{}", f[1])).ok()?);
            let g: f64 = i["min_gap"].parse().unwrap();
            Some((EDGE.windows(2).position(|w| g >= w[0] && g < w[1]).unwrap(), s.k_ok, s.off <= 1))
        });
        let mut n = [(0, 0); 4];
        let mut near = 0;
        for (b, k, o) in r.iter().flatten() {
            n[*b].0 += *k as usize;
            n[*b].1 += 1;
            near += *o as usize;
        }
        let bins: Vec<String> = n.iter().map(|x| format!("{}/{}", x.0, x.1)).collect();
        let w: Vec<String> = REAL.iter().map(|w| weighted(&n, w)).map(|(p, e)| format!("{p:.3} ({e:.3})")).collect();
        println!("{}\t{}\t{}\t{}\t{near}\t{}\t{}", f[0], f[1], n.iter().map(|x| x.1).sum::<usize>(), n.iter().map(|x| x.0).sum::<usize>(), bins.join("\t"), w.join("\t"));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn by_hand() {
        let (p, e) = weighted(&[(1, 2), (3, 3), (4, 4)], &[0.5, 0.25, 0.25]);
        assert!((p - 0.75).abs() < 1e-12 && (e - (0.25f64 * 0.25 / 2.0).sqrt()).abs() < 1e-12);
        REAL.iter().for_each(|w| assert!((w.iter().sum::<f64>() - 1.0).abs() < 0.002));
    }
}
