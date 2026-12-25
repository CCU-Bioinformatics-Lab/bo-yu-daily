// flank <first-pass set> <deep set> <min alt> : 第二段 read 裡、第一段漏掉的 SNV 能救回幾個 clone
use std::collections::{HashMap,HashSet};
use std::fs;
const D:&str="/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224";
fn tab(f:&str)->Vec<HashMap<String,String>>{let t=fs::read_to_string(f).unwrap();let mut l=t.lines();let h:Vec<&str>=l.next().unwrap().trim_end().split('\t').collect();l.map(|x|h.iter().map(|s|s.to_string()).zip(x.trim_end().split('\t').map(|s|s.to_string())).collect()).collect()}
fn main(){
 let a:Vec<String>=std::env::args().skip(1).collect(); let min:usize=a[2].parse().unwrap();
 let list=fs::read_to_string(format!("{D}/{}/list.tsv",a[0])).unwrap();
 let seeds:Vec<String>=list.lines().skip(1).map(|l|l.split('\t').next().unwrap().to_string()).collect();
 let ch:Vec<Vec<String>>=(0..4).map(|k|seeds.iter().skip(k).step_by(4).cloned().collect()).collect();
 let hs:Vec<_>=ch.into_iter().map(|v|{let a=a.clone();std::thread::spawn(move||{let mut r=vec![];for s in v{
  let p=format!("{D}/{}/s{s}/in",a[1]); if !std::path::Path::new(&p).exists(){continue}
  let found:HashSet<String>=tab(&format!("{D}/{}/s{s}/in/truth.tsv",a[0])).into_iter().map(|r|r["mutation_id"].clone()).collect();
  let all:HashMap<String,(String)>=tab(&format!("{p}/truth.tsv")).into_iter().map(|r|(r["mutation_id"].clone(),r["clone"].clone())).collect();
  let hp:HashMap<String,(usize,usize)>=tab(&format!("{p}/data_hp.tsv")).into_iter().map(|r|{let h=if r["snv_hp"]=="HP1"{"hp1"}else{"hp2"};let n=|c:&str|r[&format!("{c}_{h}")].parse::<f64>().unwrap() as usize;(r["mutation_id"].clone(),(n("alt"),n("alt")+n("ref")))}).collect();
  // 只算同時蓋到至少一個已找到 SNV 的 read（第二段真的會留下的 read）
  let mut alt:HashMap<String,usize>=HashMap::new();
  for l in fs::read_to_string(format!("{p}/reads.tsv")).unwrap().lines().skip(1){let c:Vec<&str>=l.trim_end().split('\t').collect();let v:Vec<(&str,&str)>=c[2].split(',').map(|x|x.split_once(':').unwrap()).collect();
   if v.iter().any(|x|found.contains(x.0)){for x in &v{if x.1=="1"&&!found.contains(x.0){*alt.entry(x.0.to_string()).or_default()+=1}}}}
  let new:HashSet<&String>=alt.iter().filter(|x|*x.1>=min).map(|x|x.0).collect();
  let deep:HashSet<&String>=hp.iter().filter(|x|x.1.0>=min).map(|x|x.0).collect();
  let tree=tab(&format!("{p}/truth_tree.tsv"));
  let mut o=[0usize;4]; let mut cl=vec![];
  for t in &tree{let c=&t["clone"];let f=|g:&dyn Fn(&String)->bool|all.iter().filter(|x|x.1==c&&g(x.0)).count();
   let n=[f(&|m|found.contains(m)),f(&|m|found.contains(m)||new.contains(m)),f(&|m|found.contains(m)||deep.contains(m)),f(&|_|true)];
   for k in 0..4{if n[k]>=5{o[k]+=1}} cl.push((t["true_ccf"].parse::<f64>().unwrap(),n));}
  r.push((tree.len(),o,cl,found.len(),new.len(),all.len()));
 } r})}).collect();
 let r:Vec<_>=hs.into_iter().flat_map(|h|h.join().unwrap()).collect();
 let n=r.len();
 println!("{} trees; per tree SNVs simulated {:.0}, first pass {:.0}, added by second-pass flanks {:.1}",n,r.iter().map(|x|x.5).sum::<usize>() as f64/n as f64,r.iter().map(|x|x.3).sum::<usize>() as f64/n as f64,r.iter().map(|x|x.4).sum::<usize>() as f64/n as f64);
 for (k,s) in ["first pass only","+ flank recall","+ whole genome deep","all simulated"].iter().enumerate(){
  println!("{s}: trees with every clone countable {}; off by exactly 1 {}; >=2 {}",r.iter().filter(|x|x.1[k]==x.0).count(),r.iter().filter(|x|x.1[k]+1==x.0).count(),r.iter().filter(|x|x.1[k]+2<=x.0).count())}
 println!("CCF bin\tclones\tmean SNVs first\t+flank\tdeep\tall\tcountable first\t+flank\tdeep");
 for (lo,hi) in [(0.0,0.005),(0.005,0.01),(0.01,0.02),(0.02,0.05),(0.05,0.1),(0.1,0.3),(0.3,1.01)]{let v:Vec<_>=r.iter().flat_map(|x|x.2.iter()).filter(|x|x.0>=lo&&x.0<hi).collect();let m=v.len().max(1) as f64;let q=|k:usize|v.iter().map(|x|x.1[k]).sum::<usize>() as f64/m;let g=|k:usize|v.iter().filter(|x|x.1[k]>=5).count();
  println!("{lo}-{hi}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}",v.len(),q(0),q(1),q(2),q(3),g(0),g(1),g(2))}
}
