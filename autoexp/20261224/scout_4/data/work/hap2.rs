// PRCGAP lines: hap-specific CN bins + SNV hap VAF. args: extracted dir, samples...
use std::collections::HashMap; use std::fs;
fn med(v:&mut Vec<f64>)->f64{ v.retain(|x|x.is_finite()); if v.is_empty(){return f64::NAN} v.sort_by(|a,b|a.total_cmp(b)); v[v.len()/2]}
fn lg(n:usize,f:&Vec<f64>)->f64{f[n]}
fn em(x:&[(usize,usize)],k:usize,lf:&Vec<f64>)->(f64,Vec<(f64,f64)>){ // binomial mixture, quantile start
 let mut vs:Vec<f64>=x.iter().map(|a|a.0 as f64/a.1 as f64).collect(); vs.sort_by(|a,b|a.partial_cmp(b).unwrap());
 let mut best=(f64::NEG_INFINITY,vec![]);
 for st in 0..6{ let mut p:Vec<(f64,f64)>=(0..k).map(|i|{let u=(i as f64+0.5+0.15*(st as f64-2.5)/2.5)/k as f64; let v=if st%2==0{vs[((vs.len()-1) as f64*u) as usize]}else{0.08+0.9*u}; (1./k as f64,v.clamp(0.02,0.985))}).collect(); let mut ll=0.;
  for _ in 0..400{ let mut a=vec![(0f64,0f64,0f64);k]; let mut l=0.; for &(r,n) in x{ let c=lg(n,lf)-lg(r,lf)-lg(n-r,lf); let w:Vec<f64>=p.iter().map(|q|q.0.max(1e-12).ln()+r as f64*q.1.ln()+(n-r) as f64*(1.-q.1).ln()).collect(); let m=w.iter().cloned().fold(f64::NEG_INFINITY,f64::max); let s:f64=w.iter().map(|z|(z-m).exp()).sum(); l+=m+s.ln()+c; for j in 0..k{let g=(w[j]-m).exp()/s; a[j].0+=g; a[j].1+=g*r as f64; a[j].2+=g*n as f64}}
   for j in 0..k{p[j]=(a[j].0/x.len() as f64,(a[j].1/a[j].2.max(1e-9)).clamp(0.005,0.995))} if (l-ll).abs()<1e-5{ll=l;break} ll=l; }
  if ll>best.0{best=(ll,p)} }
 best.1.sort_by(|a,b|b.1.partial_cmp(&a.1).unwrap()); best }
fn main(){ let a:Vec<String>=std::env::args().collect(); let b=&a[1]; let mut lf=vec![0f64;100000]; for i in 1..lf.len(){lf[i]=lf[i-1]+(i as f64).ln()}
 for s in &a[2..]{ let mut ct:HashMap<String,(String,f64,f64,bool,f64,usize)>=HashMap::new(); // contig->chrom,qs,qe,plus,refstart,hap
  for h in 0..2{ for f in fs::read_dir(format!("{b}/{s}/ref_table")).unwrap(){let p=f.unwrap().path(); if !p.to_string_lossy().contains(&format!("hap{}.ref",h+1)){continue} for l in fs::read_to_string(p).unwrap().lines(){let f:Vec<&str>=l.split('\t').collect(); if f.len()<7{continue} ct.insert(f[0].into(),(f[4].trim_start_matches("chr").into(),f[1].parse().unwrap(),f[2].parse().unwrap(),f[3]=="+",f[5].parse().unwrap(),h));}}}
  let mut seg:Vec<(usize,String,f64,f64,f64,f64)>=vec![]; let mut tot=0f64; let mut noise=vec![]; let mut ses=vec![];
  for h in 0..2{ let mut bins:HashMap<String,Vec<(f64,f64)>>=HashMap::new(); for l in fs::read_to_string(format!("{b}/{s}/copynumber/{s}.hap{}.copynumber.txt",h+1)).unwrap().lines().skip(1){let f:Vec<&str>=l.split('\t').collect(); let (t,n):(f64,f64)=(f[3].parse().unwrap_or(0.),f[4].parse().unwrap_or(0.)); if n>3e5{bins.entry(f[0].trim_start_matches("chr").into()).or_default().push((f[2].parse().unwrap(),t/n));}}
   for l in fs::read_to_string(format!("{b}/{s}/copynumber/{s}.hap{}.cbs.split.txt",h+1)).unwrap().lines().skip(1){let f:Vec<&str>=l.split('\t').collect(); let (x,y,c):(f64,f64,f64)=(f[2].parse().unwrap(),f[3].parse().unwrap(),f[5].parse().unwrap_or(f64::NAN)); if c.is_nan(){continue}
    let mut r:Vec<f64>=bins.get(f[1]).map(|v|v.iter().filter(|z|z.0>=x-0.01&&z.0<=y+0.01).map(|z|z.1).collect()).unwrap_or_default(); let n=r.len(); let mut se=f64::NAN; if n>=20&&c>0.3{let m=med(&mut r); let mut d:Vec<f64>=r.iter().map(|z|(z/m-1.).abs()).collect(); let sd=1.4826*med(&mut d); noise.push(sd); se=c*sd*1.2533/(n as f64).sqrt(); if n>=40{ses.push(se)}}
    seg.push((h,f[1].into(),x,y,c,se)); if c>0.3{tot+=y-x+1.}}}
  let sum=|f:&dyn Fn(f64)->bool|seg.iter().filter(|z|z.4>0.3&&f(z.4)).map(|z|z.3-z.2+1.).sum::<f64>()/tot;
  let mut base:Vec<f64>=vec![]; for z in &seg{ if (z.4-1.).abs()<0.3{for _ in 0..((z.3-z.2) as usize/20){base.push(z.4)}}} let one=med(&mut base);
  println!("## {s} segs {} hapGb(CN>0.3) {:.2} CN1-level(weighted median) {one:.3} within15%of1: {:.3}; nonint>0.2 {:.3}; bin rel.SD {:.3}; seg SE(>=2Mb) median {:.4}",seg.len(),tot*5e4/1e9,sum(&|c|(c-1.).abs()<0.15),sum(&|c|(c-c.round()).abs()>0.2),med(&mut noise),med(&mut ses));
  let mut big:Vec<_>=seg.iter().filter(|z|z.3-z.2>=60.&&z.4>0.15&&(z.4-z.4.round()).abs()>0.2).collect(); big.sort_by(|a,b|(b.3-b.2).partial_cmp(&(a.3-a.2)).unwrap());
  println!("  nonint segs >=3Mb: {} ; top: {}",big.len(),big.iter().take(10).map(|z|format!("h{}chr{}:{:.0}Mb CN{:.2}±{:.3}",z.0+1,z.1,(z.3-z.2)*0.05,z.4/one,z.5)).collect::<Vec<_>>().join("; "));
  // SNVs
  let mut x1=vec![]; let mut per:HashMap<usize,Vec<f64>>=HashMap::new(); let (mut nc,mut nm)=(0,0); let mut pos:Vec<(String,f64,f64)>=vec![]; let mut dep=vec![]; let mut segv:HashMap<usize,Vec<f64>>=HashMap::new(); let mut hist=[0usize;10]; let mut kb:HashMap<usize,[usize;4]>=HashMap::new(); let mut sh:HashMap<usize,[usize;10]>=HashMap::new();
  for l in fs::read_to_string(format!("{b}/{s}/point_mutation/{s}.deepsomatic.snv.annotated_checked_gnomad.txt")).unwrap().lines().skip(1){let f:Vec<&str>=l.split('\t').collect(); let km:f64=f[19].parse().unwrap_or(0.); if f[32]!="-"||f[27]!="False"||f[28]!="-"||f[29]!="False"||f[31]!="True"||km<0.9{continue} nc+=1;
   let Some(c)=ct.get(f[0]) else{continue}; let p:f64=f[1].parse().unwrap(); let i=(if c.3{c.4+p-c.1}else{c.4+c.2-p})/5e4; let Some(si)=seg.iter().position(|z|z.0==c.5&&z.1==c.0&&i>=z.2-0.5&&i<=z.3+0.5) else{continue}; nm+=1; let g=&seg[si];
   let v:f64=f[13].parse().unwrap(); let d:f64=f[14].parse().unwrap(); pos.push((f[0].into(),p,v)); let cn=(g.4/one).round() as usize; if (g.4/one-cn as f64).abs()<0.15{per.entry(cn).or_default().push(v)}
   if (g.4-1.).abs()<0.2&&g.3-g.2>=20.&&d>=10.{let b=if km<0.95{0}else if km<0.98{1}else if km<0.99{2}else{3}; let e=kb.entry(b).or_insert([0usize;4]); e[0]+=1; if v>=0.95{e[1]+=1} if v>=0.75&&v<0.95{e[2]+=1} if v<0.75{e[3]+=1}}
   if (g.4-g.4.round()).abs()>0.2&&g.3-g.2>=200.&&d>=10.{sh.entry(si).or_insert([0usize;10])[((v*10.) as usize).min(9)]+=1}
   if (g.4-1.).abs()<0.2&&g.3-g.2>=20.&&d>=10.{x1.push(((v*d).round() as usize,d as usize)); dep.push(d); segv.entry(si).or_default().push(v); hist[((v*10.) as usize).min(9)]+=1}}
  pos.sort_by(|a,b|a.partial_cmp(b).unwrap()); let near=|k:f64|(1..pos.len()).filter(|&i|pos[i].0==pos[i-1].0&&pos[i].1-pos[i-1].1<=k).count();
  println!("  clean SNV {nc} mapped {nm}; adjacent same-hap pairs <=10kb {} <=20kb {}",near(1e4),near(2e4));
  let mut ks:Vec<_>=per.keys().cloned().collect(); ks.sort(); for k in ks{ if k<1||k>5{continue} let v=&per[&k]; println!("  hapCN {k}: n {} VAF>=0.9 {:.3} within 0.1 of 1/{k}: {:.3}  <0.6/{k}: {:.3}",v.len(),v.iter().filter(|z|**z>=0.9).count() as f64/v.len() as f64,v.iter().filter(|z|(**z-1./k as f64).abs()<0.1).count() as f64/v.len() as f64,v.iter().filter(|z|**z<0.6/k as f64).count() as f64/v.len() as f64); }
  for k in 0..4{if let Some(e)=kb.get(&k){println!("  kmer bin {k}: n {} v>=.95 {:.3} .75-.95 {:.3} <.75 {:.3}",e[0],e[1] as f64/e[0] as f64,e[2] as f64/e[0] as f64,e[3] as f64/e[0] as f64)}} for (k,h) in &sh{let z=&seg[*k]; println!("  NONINT h{}chr{}:{:.0}Mb rawCN {:.2} VAFhist {:?}",z.0+1,z.1,(z.3-z.2)*0.05,z.4,h)}
  let md=med(&mut dep); println!("  hapCN1 SNV {} hap depth median {md} VAF hist(0-1 by .1) {:?}",x1.len(),hist);
  if x1.len()>200{ let mut prev=f64::INFINITY; for k in 1..=7{let (ll,p)=em(&x1,k,&lf); let bic=-2.*ll+(2*k-1) as f64*(x1.len() as f64).ln(); println!("   K{k} BIC {:.0} dBIC {:.0} [{}]",bic,bic-prev,p.iter().map(|z|format!("{:.2}:{:.0}%",z.1,100.*z.0)).collect::<Vec<_>>().join(" ")); prev=bic;}}
  let mut sv:Vec<(usize,usize,f64,f64)>=segv.iter().filter(|z|z.1.len()>=40).map(|(k,v)|(*k,v.len(),v.iter().filter(|z|**z>=0.9).count() as f64/v.len() as f64,med(&mut v.clone()))).collect(); sv.sort_by(|a,b|a.2.partial_cmp(&b.2).unwrap()); 
  println!("  CN1 segs>=40SNV {}: clonal frac min {:?} max {:?}",sv.len(),sv.first().map(|z|(format!("h{}chr{}:{:.0}Mb",seg[z.0].0+1,seg[z.0].1,(seg[z.0].3-seg[z.0].2)*0.05),z.1,(z.2*1000.).round()/1000.)),sv.last().map(|z|(format!("h{}chr{}:{:.0}Mb",seg[z.0].0+1,seg[z.0].1,(seg[z.0].3-seg[z.0].2)*0.05),z.1,(z.2*1000.).round()/1000.)));
 }}
