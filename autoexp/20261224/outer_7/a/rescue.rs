// 第一段（40x、>=3 條）漏掉的 clone，用第二段 300x、100 kb read 的旁邊區域重新找 SNV，能補回幾個。真值只用來計分。
use std::collections::*; use std::fs;
fn tab(p:&str)->Vec<HashMap<String,String>>{let t=fs::read_to_string(p).unwrap();let mut l=t.lines();let h:Vec<&str>=l.next().unwrap().split('\t').collect();
 l.map(|x|h.iter().map(|s|s.to_string()).zip(x.split('\t').map(|s|s.to_string())).collect()).collect()}
fn main(){let a:Vec<String>=std::env::args().collect();let b="/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224";let len:f64=100_000.0;
 let (deep,first)=(&a[1],&a[2]);let mut r:u64=88172645463325252;let mut u=||{r^=r<<13;r^=r>>7;r^=r<<17;(r>>11) as f64/(1u64<<53) as f64};
 let need:usize=a[3].parse().unwrap();
 // tree-level: all sim clones >=5 SNVs counted in: first only / near rescue / whole-genome 300x
 let mut t=[0usize;4];let mut lostc=[0usize;4];let mut snv=[0f64;4];let mut n=0;let mut lossccf=vec![];let mut kept=vec![];
 let mut ds:Vec<String>=fs::read_dir(format!("{b}/{first}")).unwrap().map(|x|x.unwrap().file_name().into_string().unwrap()).filter(|x|x.starts_with('s')&&x[1..].parse::<u64>().is_ok()).collect();ds.sort();
 for s in ds{let d=format!("{b}/{deep}/{s}/in");let f=format!("{b}/{first}/{s}/in/data_hp.tsv");if !fs::metadata(&d).is_ok()||!fs::metadata(&f).is_ok(){continue}
  let found:HashSet<String>=tab(&f).into_iter().map(|x|x["mutation_id"].clone()).collect();
  let pos:HashMap<String,(String,f64)>=tab(&format!("{d}/pos.tsv")).into_iter().map(|x|(x["mutation_id"].clone(),(x["chr"].clone(),x["pos"].parse().unwrap()))).collect();
  let mut by:HashMap<String,Vec<f64>>=HashMap::new();for m in &found{if let Some(p)=pos.get(m){by.entry(p.0.clone()).or_default().push(p.1)}}
  let cl:HashMap<String,String>=tab(&format!("{d}/truth.tsv")).into_iter().map(|x|(x["mutation_id"].clone(),x["clone"].clone())).collect();
  let mut c:HashMap<String,[usize;4]>=HashMap::new();
  for x in tab(&format!("{d}/data_hp.tsv")){let m=&x["mutation_id"];let h=match x["snv_hp"].as_str(){"HP1"=>"alt_hp1","HP2"=>"alt_hp2",_=>continue};let alt:usize=x[h].parse::<f64>().unwrap() as usize;
   let e=c.entry(cl[m].clone()).or_default();e[3]+=1;let mut inn=[false;4];inn[3]=true;
   if found.contains(m){e[0]+=1;e[1]+=1;e[2]+=1;inn=[true;4];}else{
    if alt>=need{e[2]+=1;inn[2]=true;}
    let p=&pos[m];let (mut l,mut q)=(len,len);for y in by.get(&p.0).into_iter().flatten(){let d=y-p.1;if d<=0.0{l=l.min(-d)}else{q=q.min(d)}}
    let pr=((2.0*len-l-q)/len).min(1.0);let k=(0..alt).filter(|_|u()<pr).count();if k>=need{e[1]+=1;inn[1]=true;}}
   for i in 0..4{snv[i]+=inn[i] as usize as f64}}
  let tr=tab(&format!("{d}/truth_tree.tsv"));n+=1;
  let mut ok=[true;4];for x in &tr{let k=c.get(&x["clone"]).copied().unwrap_or_default();if k[3]<5{continue}
   for i in 0..4{if k[i]<5{ok[i]=false;lostc[i]+=1}}
   if k[0]<5{let v:f64=x["true_ccf"].parse().unwrap();lossccf.push(v);if k[1]>=5{kept.push(v)}}}
  for i in 0..4{t[i]+=ok[i] as usize}}
 println!("{first} deep {deep} need {need}: trees {n}");
 for (i,z) in ["first pass only","+ near targets in 2nd pass","+ whole genome at 2nd-pass depth","all simulated"].iter().enumerate(){println!("{z}\ttrees with every clone (>=5 simulated SNVs) visible {}\tclones lost {}\tSNVs/tree {:.0}",t[i],lostc[i],snv[i]/n as f64)}
 for (z,v) in [("lost",&mut lossccf),("rescued",&mut kept)]{v.sort_by(f64::total_cmp);if !v.is_empty(){println!("{z} {} CCF quartiles {:.3} {:.3} {:.3}",v.len(),v[v.len()/4],v[v.len()/2],v[3*v.len()/4])}}
}
