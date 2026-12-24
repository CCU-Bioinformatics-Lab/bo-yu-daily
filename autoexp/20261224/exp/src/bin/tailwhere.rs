//! tailwhere <set> <arm>：中性尾巴的 SNV 去了哪裡。
//! 沒寫進 clusters.tsv 的 SNV＝方法判成尾巴。多報的樹裡，每個「多出來的群」（該群的主要 clone 已經有更大的群代表）看尾巴 SNV 占幾成。
use exp::sets::*;
use exp::*;
use std::collections::HashMap;

/// 每群的 (主要 clone, SNV 數, 尾巴 SNV 數)；回傳「多出來的群」：主要 clone 和某個更大的群相同。
fn extra(groups: &HashMap<String, Vec<(String, bool)>>) -> Vec<(usize, usize)> {
    let mut v: Vec<(String, usize, usize, &String)> = groups
        .iter()
        .map(|(g, m)| {
            let mut n: HashMap<&String, usize> = HashMap::new();
            m.iter().for_each(|x| *n.entry(&x.0).or_default() += 1);
            let top = n.iter().max_by_key(|x| (*x.1, std::cmp::Reverse(*x.0))).unwrap().0.to_string();
            (top, m.len(), m.iter().filter(|x| x.1).count(), g)
        })
        .collect();
    v.sort_by_key(|x| (std::cmp::Reverse(x.1), x.3.clone()));
    let mut seen: Vec<String> = vec![];
    let mut o = vec![];
    for (c, n, t, _) in v {
        if seen.contains(&c) { o.push((n, t)) } else { seen.push(c) }
    }
    o
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (mut tail, mut called, mut both, mut all) = (0, 0, 0, 0);
    let mut ex = vec![];
    for s in seeds(&a[0]).unwrap() {
        let d = dir(&a[0], s);
        let ans = answer(&format!("{d}/{}", a[1])).unwrap();
        let mut g: HashMap<String, Vec<(String, bool)>> = HashMap::new();
        for r in table(&format!("{d}/in/truth.tsv")).unwrap() {
            let t = r["tail"] == "1";
            let c = ans.cluster.get(&r["mutation_id"]);
            all += 1;
            tail += t as usize;
            called += c.is_none() as usize;
            both += (t && c.is_none()) as usize;
            if let Some(c) = c {
                g.entry(c.clone()).or_default().push((r["clone"].clone(), t));
            }
        }
        ex.extend(extra(&g));
    }
    println!("{} {}: SNVs {all}, tail {tail}, called tail {called}, of these truly tail {both}", a[0], a[1]);
    let most = ex.iter().filter(|x| 2 * x.1 > x.0).count();
    println!("extra clusters {}: SNVs {}, tail SNVs {}; mostly tail {most}, no tail SNV {}", ex.len(), ex.iter().map(|x| x.0).sum::<usize>(), ex.iter().map(|x| x.1).sum::<usize>(), ex.iter().filter(|x| x.1 == 0).count());
}

#[cfg(test)]
mod tests {
    #[test]
    fn second_cluster_of_a_clone_is_extra() {
        let v = |n: usize, c: &str, t: bool| (0..n).map(|_| (c.to_string(), t)).collect::<Vec<_>>();
        let g = [("0", v(10, "A", false)), ("1", v(5, "B", false)), ("2", [v(1, "A", false), v(3, "A", true)].concat())].into_iter().map(|(k, v)| (k.to_string(), v)).collect();
        assert_eq!(super::extra(&g), vec![(4, 3)]);
    }
}
