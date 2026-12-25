use scout5::*;
fn main() { let a: Vec<String> = std::env::args().collect(); let o = Rds::read(&a[1]); let d: usize = a[2].parse().unwrap(); if let R::List(l) = &o.v { println!("top n={} names {:?}", l.len(), o.names().iter().take(5).collect::<Vec<_>>()); let i: usize = a[3].parse().unwrap(); l[i].show(0, d, &o.names().get(i).cloned().unwrap_or_default()) } else { o.show(0, d, "top") } }
