use std::collections::HashMap;use std::fs;
const D:&str="/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/COLO829/";
struct S{c:String,p:f64,vaf:f64,dp:f64,cn:f64,hap:usize,clean:bool,lift:String}
fn med(v:&mut Vec<f64>)->f64{v.sort_by(|a,b|a.partial_cmp(b).unwrap());if v.is_empty(){f64::NAN}else{v[v.len()/2]}}
fn main(){
 let mut strand:HashMap<String,(char,String)>=HashMap::new();
 for h in 1..=2{for l in fs::read_to_string(format!("{D}ref_table/COLO829BL.hap{h}.ref.table")).unwrap().lines(){let f:Vec<_>=l.split('\t').collect();
  let f=if f.len()<5{l.split_whitespace().collect()}else{f};
  strand.entry(f[0].to_string()).or_insert((f[3].chars().next().unwrap(),f[4].to_string()));}}
 let mut bins:HashMap<String,(String,Vec<(f64,f64,f64)>)>=HashMap::new(); // contig->chrom,(idx,t,n)
 let mut segs:HashMap<(usize,String),Vec<(f64,f64,f64)>>=HashMap::new();
 let mut cnmb=[[0f64;5];2];
 for h in 1..=2usize{
  for l in fs::read_to_string(format!("{D}copynumber/COLO829.hap{h}.copynumber.txt")).unwrap().lines().skip(1){let f:Vec<_>=l.split('\t').collect();
   bins.entry(f[1].into()).or_insert((f[0].into(),vec![])).1.push((f[2].parse().unwrap(),f[3].parse().unwrap(),f[4].parse().unwrap()));}
  for l in fs::read_to_string(format!("{D}copynumber/COLO829.hap{h}.cbs.split.txt")).unwrap().lines().skip(1){let f:Vec<_>=l.split('\t').collect();
   let cn:f64=f[5].parse().unwrap();let b:f64=f[4].parse().unwrap();cnmb[h-1][(cn.round() as usize).min(4)]+=b*0.05;
   segs.entry((h,format!("chr{}",f[1]))).or_default().push((f[2].parse().unwrap(),f[3].parse().unwrap(),cn));}
 }
 for v in bins.values_mut(){v.1.sort_by(|a,b|a.0.partial_cmp(&b.0).unwrap());}
 println!("Mb by rounded hap CN 0..4+: hap1 {:?} hap2 {:?}",cnmb[0],cnmb[1]);
 let idx=|c:&str,p:f64|->Option<(String,f64)>{let b=bins.get(c)?;let s=strand.get(c).map(|x|x.0).unwrap_or('+');let k=p/50000.;
   Some((b.0.clone(),if s=='-'{b.1.last()?.0+1.-k}else{b.1[0].0+k}))};
 let mut v:Vec<S>=vec![];let mut nomap=0;let mut braf=vec![];
 for l in fs::read_to_string(format!("{D}point_mutation/COLO829.deepsomatic.snv.annotated_checked_gnomad.txt")).unwrap().lines().skip(1){
  let f:Vec<_>=l.split('\t').collect();let p:f64=f[1].parse().unwrap();let h=if f[18]=="haplotype1"{1}else{2};
  let cn=match idx(f[0],p){Some((c,i))=>{if f[5]=="chr7"&&f[6].parse::<f64>().map(|x|(x-140753335.).abs()<5.).unwrap_or(false){braf.push(format!("{} {} idx {:.3} vaf {}",f[18],f[3..5].join(">"),i,f[13]));}
    segs.get(&(h,c)).and_then(|s|s.iter().find(|x|i>=x.0-0.5&&i<=x.1+1.)).map(|x|x.2).unwrap_or(-1.)},None=>{nomap+=1;-1.}};
  v.push(S{c:f[0].into(),p,vaf:f[13].parse().unwrap(),dp:f[14].parse().unwrap(),cn,hap:h,clean:f[28]=="-"&&f[29]=="False"&&f[27]=="False"&&f[32]=="-",lift:f[7].into()});}
 println!("total {} nomap {} clean {} BRAF {:?}",v.len(),nomap,v.iter().filter(|s|s.clean).count(),braf);
 for clean in [false,true]{let w:Vec<&S>=v.iter().filter(|s|!clean||s.clean).collect();
  println!("== clean={clean} n={} not lifted {}",w.len(),w.iter().filter(|s|s.lift!="Match").count());
  for cn in 0..5{let x:Vec<&&S>=w.iter().filter(|s|s.cn>=0.&&(s.cn.round() as usize).min(4)==cn&&(s.cn-s.cn.round()).abs()<0.2||false).collect();
   let mut h=[0;10];for s in &x{h[((s.vaf*10.)as usize).min(9)]+=1;}
   let mut d:Vec<f64>=x.iter().map(|s|s.dp).collect();println!("cn {cn}: n {} median depth {} VAF deciles {:?}",x.len(),med(&mut d),h);}
  // neighbours
  let mut g:HashMap<&str,Vec<&S>>=HashMap::new();for s in &w{g.entry(&s.c).or_default().push(s);}
  for win in [10000.,20000.,33000.,100000.]{let(mut one,mut sum,mut sub,mut subn)=(0,0usize,0,0);let mut pairs=0usize;let mut diff=0usize;
   for x in g.values_mut(){x.sort_by(|a,b|a.p.partial_cmp(&b.p).unwrap());for i in 0..x.len(){let mut n=0;for j in (0..i).rev(){if x[i].p-x[j].p>win{break}if x[i].p-x[j].p>2.{n+=1;}}
     for j in i+1..x.len(){if x[j].p-x[i].p>win{break}if x[j].p-x[i].p>2.{n+=1;pairs+=1;if (x[j].vaf-x[i].vaf).abs()>=0.2{diff+=1;}}}
     if n>0{one+=1;}sum+=n;let m=x[i].vaf<0.85&&x[i].vaf>0.1;if m{sub+=1;if n>0{subn+=1;}}}}
   println!("win {win}: >=1 nbr {}/{} mean nbr {:.2}; pairs {} |dVAF|>=0.2 {}; VAF0.1-0.85 with nbr {}/{}",one,w.len(),sum as f64/w.len() as f64,pairs,diff,subn,sub);}
 }
 // overdispersion: CN1 clonal? use CN2 VAF 0.35-0.65 peak: compare var with binomial; full = CN1 VAF
 for h in 1..=2{let x:Vec<&S>=v.iter().filter(|s|s.clean&&s.hap==h&&(s.cn-2.).abs()<0.2&&s.vaf>0.25&&s.vaf<0.75&&s.dp>=20.).collect();
  let n:f64=x.iter().map(|s|s.dp).sum();let k:f64=x.iter().map(|s|s.dp*s.vaf).sum();let p=k/n;
  let chi:f64=x.iter().map(|s|(s.vaf-p).powi(2)*s.dp/(p*(1.-p))).sum::<f64>()/x.len() as f64;println!("hap{h} CN2 mid SNV n {} pooled VAF {:.3} chi2/n {:.2}",x.len(),p,chi);}
 // depth overdispersion of bins inside segment
 for h in 1..=2usize{let mut r:Vec<f64>=vec![];for (_,(c,b)) in &bins{for w in b.windows(2){if w[1].0-w[0].0>1.5||w[0].2<5e6||w[1].2<5e6{continue}
   if let Some(s)=segs.get(&(h,c.clone())){if s.iter().any(|x|w[0].0>=x.0&&w[1].0<=x.1&&(x.2-2.).abs()<0.2){let a=w[0].1/50000.;let d=w[1].1/50000.;if a>1.&&d>1.{r.push((a/d).ln());}}}}}
   let n=r.len() as f64;let sd=(r.iter().map(|x|x*x).sum::<f64>()/n/2.).sqrt();println!("hap{h} CN2 adjacent 50kb bins n {} depth CV {:.3}",n,sd);}
}
