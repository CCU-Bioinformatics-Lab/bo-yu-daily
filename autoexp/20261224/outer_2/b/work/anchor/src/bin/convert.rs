//! convert <diplosim 輸出資料夾> <輸出資料夾>
//! convert --same <暫存夾> <樹的資料夾>…：用 <樹>/sim 重新轉檔，逐檔逐位元比對 <樹>/in（舊 Python 版的輸出）
use exp::convert;
use std::fs;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a[0] != "--same" {
        if let Err(e) = convert(&a[0], &a[1]) {
            eprintln!("{e}");
            std::process::exit(1)
        }
        return;
    }
    let (tmp, mut bad, mut n) = (&a[1], 0, 0);
    for d in &a[2..] {
        if let Err(e) = convert(&format!("{d}/sim"), tmp) {
            println!("{d}\tERROR {e}");
            bad += 1;
            continue;
        }
        for f in ["data.tsv", "data_hp.tsv", "truth.tsv", "truth_tree.tsv", "pairs.tsv", "segments.tsv"] {
            n += 1;
            if fs::read(format!("{tmp}/{f}")).unwrap() != fs::read(format!("{d}/in/{f}")).unwrap() {
                println!("{d}\t{f}\tDIFFERENT");
                bad += 1;
            }
        }
    }
    println!("{} folders, {n} files compared, {bad} different", a.len() - 2);
}
