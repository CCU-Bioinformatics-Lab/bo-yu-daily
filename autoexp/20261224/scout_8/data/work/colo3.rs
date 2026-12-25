use std::collections::HashMap;use std::fs;
const D:&str="/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/COLO829/";
struct S{c:String,p:f64,vaf:f64,dp:f64,cn:f64,hap:usize,clean:bool,g:String,lab:String}
fn main(){
 let mut strand:HashMap<String,char>=HashMap::new();let mut len:HashMap<String,f64>=HashMap::new();
 for h in 1..=2{for l in fs::read_to_string(format!("{D}ref_table/COLO829BL.hap{h}.ref.table")).unwrap().lines(){let f:Vec<_>=l.split('\t').collect();strand.entry(f[0].into()).or_insert(f[3].chars().next().unwrap());}}
 let mut bins:HashMap<String,(String,Vec<f64>)>=HashMap::new();let mut segs:HashMap<(usize,String),Vec<(f64,f64,f64)>>=HashMap::new();
 for h in 1..=2usize{
  for l in fs::read_to_string(format!("{D}copynumber/COLO829.hap{h}.copynumber.txt")).unwrap().lines().skip(1){let f:Vec<_>=l.split('\t').collect();bins.entry(f[1].into()).or_insert((f[0].into(),vec![])).1.push(f[2].parse().unwrap());}
  for l in fs::read_to_string(format!("{D}copynumber/COLO829.hap{h}.cbs.split.txt")).unwrap().lines().skip(1){let f:Vec<_>=l.split('\t').collect();segs.entry((h,format!("chr{}",f[1]))).or_default().push((f[2].parse().unwrap(),f[3].parse().unwrap(),f[5].parse().unwrap()));}}
 for v in bins.values_mut(){v.1.sort_by(|a,b|a.partial_cmp(b).unwrap());}
 let mut v:Vec<S>=vec![];
 for l in fs::read_to_string(format!("{D}point_mutation/COLO829.deepsomatic.snv.annotated_checked_gnomad.txt")).unwrap().lines().skip(1){
  let f:Vec<_>=l.split('\t').collect();let p:f64=f[1].parse().unwrap();let h=if f[0].starts_with("haplotype1"){1}else{2};len.insert(f[0].into(),f[26].parse().unwrap_or(0.));
  let cn=bins.get(f[0]).and_then(|b|{let k=p/50000.;let i=if strand.get(f[0])==Some(&'-'){b.1.last()?+1.-k}else{b.1[0]+k};segs.get(&(h,b.0.clone()))?.iter().find(|x|i>=x.0-0.5&&i<=x.1+1.).map(|x|x.2)}).unwrap_or(-1.);
  
  v.push(S{c:f[0].into(),p,vaf:f[13].parse().unwrap(),dp:f[14].parse().unwrap(),cn,hap:h,clean:f[28]=="-"&&f[29]=="False"&&f[27]=="False"&&f[32]=="-"&&f[7]=="Match",g:format!("{}:{}",f[5],f[6]),lab:f[18].into()});}
 println!("clean {}",v.iter().filter(|s|s.clean).count());
 for lab in ["haplotype1","haplotype2","homozygous"]{println!("{lab}: clean {}",v.iter().filter(|s|s.clean&&s.lab==lab).count());}
 for cn in 1..=2{let x:Vec<&S>=v.iter().filter(|s|s.clean&&s.lab!="homozygous"&&(s.cn-cn as f64).abs()<0.2&&s.dp>=20.).collect();let mut h=[0;10];for s in &x{h[((s.vaf*10.+1e-9)as usize).min(9)]+=1;}println!("nonhomo hapCN {cn} dp>=20 n {} deciles {:?}",x.len(),h);}
 // homozygous: pair up both haps
 let mut m:HashMap<&str,Vec<&S>>=HashMap::new();for s in v.iter().filter(|s|s.lab=="homozygous"&&s.clean){m.entry(&s.g).or_default().push(s);}
 let (mut hi,mut both,mut other,mut ar,mut dr)=(0,0,0,0.,0.);let mut lo=vec![];let mut one=0;
 for x in m.values(){if x.len()!=2||x[0].hap==x[1].hap{one+=1;continue}let(a,b)=if x[0].vaf>x[1].vaf{(x[0],x[1])}else{(x[1],x[0])};
  if b.dp<20.{other+=1;continue}
  if a.vaf>=0.9&&b.vaf<0.2{hi+=1;ar+=b.vaf*b.dp;dr+=b.dp;lo.push(b.vaf);}else if b.vaf>=0.8{both+=1;}else{other+=1;}}
 lo.sort_by(|a,b|a.partial_cmp(b).unwrap());
 println!("homozygous sites both haps: high/low {hi}, both>=0.8 {both}, other/lowdepth {other}, unpaired {one}; low side alt {:.0}/{:.0} median {:?}",ar,dr,lo.get(lo.len()/2));
 // clumping vs uniform, high-VAF only
 for (nm,th) in [("VAF>=0.9",0.9),("all",0.0)]{let mut g:HashMap<&str,Vec<f64>>=HashMap::new();for s in v.iter().filter(|s|s.clean&&s.lab!="homozygous"&&s.vaf>=th&&s.dp>=20.){g.entry(&s.c).or_default().push(s.p);}
  let n:usize=g.values().map(|x|x.len()).sum();
  for win in [10000.,33000.]{let(mut o,mut e,mut one)=(0usize,0f64,0);for (c,x) in g.iter_mut(){x.sort_by(|a,b|a.partial_cmp(b).unwrap());let hh=if c.starts_with("haplotype1"){1}else{2};let l=match bins.get(*c){Some(b)=>50000.*b.1.iter().filter(|i|segs.get(&(hh,b.0.clone())).map(|s|s.iter().any(|y|**i>=y.0-0.5&&**i<=y.1+0.5&&y.2>=0.5)).unwrap_or(false)).count().max(1) as f64,None=>len[*c].max(1.)};e+=(x.len() as f64).powi(2)*win/l;
    for i in 0..x.len(){let mut k=0;for j in (0..i).rev(){if x[i]-x[j]>win{break}if x[i]-x[j]>100.{k+=1;}}let mut kk=k;for j in i+1..x.len(){if x[j]-x[i]>win{break}if x[j]-x[i]>100.{kk+=1;o+=1;}}if kk>0{one+=1;}}}
   println!("{nm} n {n} win {win}: pairs obs {o} uniform exp {:.0} ratio {:.2}; >=1 nbr {:.3}",e,o as f64/e,one as f64/n as f64);}}
 // subclonal on hap CN1, both in pair 0.1-0.85
 let mut x:Vec<&S>=v.iter().filter(|s|s.clean&&s.lab!="homozygous"&&(s.cn-1.).abs()<0.2&&s.dp>=20.).collect();x.sort_by(|a,b|(&a.c,a.p).partial_cmp(&(&b.c,b.p)).unwrap());
 let sub=|s:&S|s.vaf>=0.1&&s.vaf<0.85;let nsub=x.iter().filter(|s|sub(s)).count();let mut c=[0;2];for i in 0..x.len(){if !sub(x[i]){continue}let mut a=[false;2];for j in 0..x.len(){if i!=j&&x[j].c==x[i].c&&(x[j].p-x[i].p).abs()<=33000.&&(x[j].p-x[i].p).abs()>2.{a[0]=true;if sub(x[j]){a[1]=true;}}}for k in 0..2{if a[k]{c[k]+=1;}}}
 println!("hapCN1 n {} subclonal-range {nsub}; with any nbr 33kb {} ; with subclonal nbr {}",x.len(),c[0],c[1]);
}
