//! usage: nofake <in dir> <out dir>: the same input without the fake SNVs (truth.tsv clone 0) and their read pairs.
use std::collections::HashSet;
use std::fs;

fn keep(text: &str, fake: &HashSet<String>, cols: usize) -> String {
    let mut o = String::new();
    for (i, l) in text.lines().enumerate() {
        if i == 0 || !l.split('\t').take(cols).any(|x| fake.contains(x)) {
            o.push_str(l);
            o.push('\n');
        }
    }
    o
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let read = |f: &str| fs::read_to_string(format!("{}/{f}", a[1])).unwrap_or_else(|e| panic!("{f}: {e}"));
    let truth = read("truth.tsv");
    let fake: HashSet<String> = truth.lines().skip(1).filter_map(|l| { let mut c = l.split('\t'); let m = c.next()?; (c.next()? == "0").then(|| m.to_string()) }).collect();
    assert!(!fake.is_empty(), "no fake SNVs in truth.tsv");
    fs::create_dir_all(&a[2]).unwrap();
    for (f, cols) in [("data_hp.tsv", 1), ("data.tsv", 1), ("truth.tsv", 1), ("pairs.tsv", 2), ("segments.tsv", 0), ("truth_tree.tsv", 0)] {
        fs::write(format!("{}/{f}", a[2]), keep(&read(f), &fake, cols)).unwrap();
    }
}

#[test]
fn drops_rows_and_pairs_of_fake_snvs() {
    let f: HashSet<String> = ["m2".to_string()].into();
    assert_eq!(keep("h\nm1\tx\nm2\tx\nm20\tm2\n", &f, 1), "h\nm1\tx\nm20\tm2\n");
    assert_eq!(keep("h\nm1\tm2\nm1\tm3\n", &f, 2), "h\nm1\tm3\n");
}
