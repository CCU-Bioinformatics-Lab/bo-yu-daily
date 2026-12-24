//! weigh <set>:<arm>[:<前 N 棵>] …：群數正確率照「真實腫瘤的最小 CCF 差分布」重新加權。
//! 權重來自 TRACERx 單一區域、3–5 群的 819 個區域（scout_2/tracerx_truncal_vs_subclones.txt：< 0.05 佔 27.5%，< 0.10 佔 57.4%）。
use exp::sets::*;
use exp::*;

const EDGE: [f64; 4] = [0.0, 0.05, 0.10, 1.01];
const REAL: [f64; 3] = [0.275, 0.299, 0.426];

/// 各區間的 (對, 總數) → 加權正確率與標準誤。
fn weighted(n: &[(usize, usize); 3], w: &[f64; 3]) -> (f64, f64) {
    let (mut p, mut v) = (0.0, 0.0);
    for ((ok, all), w) in n.iter().zip(w) {
        let q = *ok as f64 / *all as f64;
        p += w * q;
        v += w * w * q * (1.0 - q) / *all as f64;
    }
    (p, v.sqrt())
}

fn main() {
    println!("set\tarm\ttrees\tK right\tgap<0.05\t0.05-0.10\t>=0.10\tweighted K right\tSE\tweighted off by <=1");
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
        let mut n = [[(0, 0); 3]; 2];
        for (b, k, near) in r.iter().flatten() {
            for (t, ok) in [(0, *k), (1, *near)] {
                n[t][*b].0 += ok as usize;
                n[t][*b].1 += 1;
            }
        }
        let all: usize = n[0].iter().map(|x| x.1).sum();
        let ((p, e), (q, _)) = (weighted(&n[0], &REAL), weighted(&n[1], &REAL));
        let c = |i: usize| format!("{}/{}", n[0][i].0, n[0][i].1);
        println!("{}\t{}\t{all}\t{}\t{}\t{}\t{}\t{p:.3}\t{e:.3}\t{q:.3}", f[0], f[1], n[0].iter().map(|x| x.0).sum::<usize>(), c(0), c(1), c(2));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn by_hand() {
        let (p, e) = weighted(&[(1, 2), (3, 3), (4, 4)], &[0.5, 0.25, 0.25]);
        assert!((p - 0.75).abs() < 1e-12 && (e - (0.25f64 * 0.25 / 2.0).sqrt()).abs() < 1e-12);
    }
}
