// 把 deep 的結果和 40×（dev.pe4/t1）逐棵對起來；先確認兩邊是同一棵樹。
use std::{env,fs};
fn kmap(s:&str)->usize{s.lines().skip(1).filter(|l|l.split('\t').count()>=4).map(|l|{let c:Vec<&str>=l.split('\t').collect();(c[3].parse::<f64>().unwrap(),c[0].parse::<usize>().unwrap())}).fold((-1.0,0),|a,b|if b.0>a.0{b}else{a}).1}
fn main(){let a:Vec<String>=env::args().collect();let log=fs::read_to_string(&a[1]).unwrap();
 let (mut n,mut same,mut r40,mut r240)=(0,0,0,0);let mut u40=[0;5];let mut u240=[0;5];let mut d1=[0;5];
 for l in log.lines().filter(|l|l.starts_with('s')){let c:Vec<&str>=l.split('\t').collect();let k:usize=c[1].parse().unwrap();let k240:usize=c[4].parse().unwrap();
  let ks:Vec<usize>=c[5].trim_matches(|x|x=='['||x==']').split(", ").map(|x|x.parse().unwrap()).collect();
  let p=|b:&str,f:&str|fs::read_to_string(format!("{}/{}/{}",b,c[0],f)).unwrap_or_default();
  let k40=kmap(&p(&a[2],"t1/post.tsv")); n+=1; if p(&a[2],"in/truth_tree.tsv")==p(&a[3],"in/truth_tree.tsv"){same+=1}
  if k40==k{r40+=1} if k240==k{r240+=1}
  for j in 0..5{if k40==k||ks[j]==k{u40[j]+=1} if k240==k||ks[j]==k{u240[j]+=1} if ks[j]==k{d1[j]+=1}}
  if k240!=k{println!("{}\tk40={}\t{}",l,k40,if ks[3]==k{"3000x救回"}else{""})}}
 println!("n {} 同一棵 {} | 40x對 {} 240x100kb對 {} | 只靠深計數 {:?} | 40x聯集 {:?} | 240x聯集 {:?}（深度 40,240,1000,3000,10000）",n,same,r40,r240,d1,u40,u240);}
