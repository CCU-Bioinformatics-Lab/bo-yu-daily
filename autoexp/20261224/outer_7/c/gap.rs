// gap：被救回的 clone 離最近的 clone 多遠（以群中心標準誤為單位），3 條門檻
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
 let (mut n,mut far,mut mid,mut sib)=(0,0,0,0);let mut nn=vec![];
 let (mut one_ok,mut one)=(0,0);
 for x in &r{let mut ok=true;let mut any=false;for (i,(c,k)) in x.2.iter().enumerate(){if k[0]<5&&k[1]>=5{any=true;n+=1;nn.push(k[1]);
   let g=x.2.iter().enumerate().filter(|y|y.0!=i&&y.1.1[1]>=5).map(|y|{let se=(c/150.0/k[1] as f64+y.1.0/150.0/y.1.1[1] as f64).sqrt();(y.1.0-c).abs()/se}).fold(f64::INFINITY,f64::min);
   if g>=4.0{far+=1}else{ok=false;if g>=2.0{mid+=1}else{sib+=1}}}}
  if any&&x.1[1]==x.0{one+=1;if ok{one_ok+=1}}}
 nn.sort();println!("rescued clones {n}: nearest other countable clone >=4 SE {far}, 2-4 SE {mid}, <2 SE {sib}; SNVs per rescued clone quartiles {} {} {}",nn[nn.len()/4],nn[nn.len()/2],nn[nn.len()*3/4]);
 println!("trees made fully countable {one}, of which every rescued clone is >=4 SE away {one_ok}");
}
