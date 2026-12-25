//! truths <組> <arm,arm,…> [真值改用哪一組]
//! 同一份答案對三種真值群數各算一次：正式評分（≥5 個或 ≥1 個 SNV 都接受）、只收 ≥5 個 SNV、模擬的全部 clone；並列「每棵都答 4 群」。
//! 第三個參數：真值的 SNV 改用另一組的（例如第一段門檻 3 條的答案，對門檻 1 條的真值）。
use exp::sets::{dir, seeds};
use exp::*;
use std::collections::HashMap;

/// (完全對, 最多差一群)；真值可以有多個可接受的群數
fn near(ans: usize, ok: &[usize]) -> (usize, usize) {
    let d = ok.iter().map(|k| k.abs_diff(ans)).min().unwrap();
    ((d == 0) as usize, (d <= 1) as usize)
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let from = a.get(2).unwrap_or(&a[0]);
    let known = seeds(from).unwrap();
    let mut arms: Vec<&str> = a[1].split(',').collect();
    arms.push("always 4");
    println!("arm\ttrees\tprotocol right\twithin 1\t>=5 SNVs right\twithin 1\tall simulated right\twithin 1\ttruth of {from}");
    for arm in arms {
        let (mut n, mut hit) = (0, [0; 6]);
        for s in seeds(&a[0]).unwrap().into_iter().filter(|s| known.contains(s)) {
            // arm 名稱加「+3」：至少答 3 群
            let (file, least) = arm.strip_suffix("+3").map_or((arm, 0), |x| (x, 3));
            let k = if arm == "always 4" {
                4
            } else {
                match table(&format!("{}/{file}/tree.tsv", dir(&a[0], s))) {
                    Ok(t) => t.len().max(least),
                    Err(_) => continue,
                }
            };
            let mut c: HashMap<String, usize> = HashMap::new();
            for r in table(&format!("{}/in/truth.tsv", dir(from, s))).unwrap() {
                *c.entry(r["clone"].clone()).or_default() += 1;
            }
            let big = c.values().filter(|x| **x >= 5).count();
            let all = table(&format!("{}/in/truth_tree.tsv", dir(from, s))).unwrap().len();
            for (i, ok) in [vec![big, c.len()], vec![big], vec![all]].iter().enumerate() {
                let x = near(k, ok);
                hit[2 * i] += x.0;
                hit[2 * i + 1] += x.1;
            }
            n += 1;
        }
        println!("{arm}\t{n}\t{}", hit.map(|x| x.to_string()).join("\t"));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn near_by_hand() {
        assert_eq!(super::near(4, &[3, 5]), (0, 1));
        assert_eq!(super::near(4, &[4, 5]), (1, 1));
        assert_eq!(super::near(2, &[4, 5]), (0, 0));
    }
}
