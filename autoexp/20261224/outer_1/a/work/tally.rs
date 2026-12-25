// tally <來源集> <seeds.txt> <輸出根目錄> <arm...>：群數對幾棵（只在這裡讀真值）
use std::{env, fs};
fn main() {
    let a: Vec<String> = env::args().collect();
    let l = |p: String| fs::read_to_string(&p).ok().map(|x| x.lines().count() as i64 - 1);
    let seeds: Vec<String> = fs::read_to_string(&a[2]).unwrap().split_whitespace().map(String::from).collect();
    let mut rows = vec![];
    for arm in &a[4..] {
        let v: Vec<Option<i64>> = seeds.iter().map(|s| l(if arm == "d160b1" { format!("{}/{s}/b1/tree.tsv", a[1]) } else { format!("{}/{arm}/{s}/t/tree.tsv", a[3]) }).map(|k| k - l(format!("{}/{s}/in/truth_tree.tsv", a[1])).unwrap())).collect();
        let c = |f: &dyn Fn(i64) -> bool| v.iter().flatten().filter(|x| f(**x)).count();
        println!("{arm}\t完成 {}\t對 {}\t少分 {}\t多分 {}\t差≤1 {}", v.iter().flatten().count(), c(&|x| x == 0), c(&|x| x < 0), c(&|x| x > 0), c(&|x| x.abs() <= 1));
        rows.push(v);
    }
    for i in 1..rows.len() { for j in 0..i {
        let w = rows[i].iter().zip(&rows[j]).filter(|(x, y)| x.is_some() && y.is_some() && **x == Some(0) && **y != Some(0)).count();
        let q = rows[i].iter().zip(&rows[j]).filter(|(x, y)| x.is_some() && y.is_some() && **x != Some(0) && **y == Some(0)).count();
        println!("{} 贏 {}：{w} 棵；輸 {q} 棵", a[4 + i], a[4 + j]);
    } }
}
