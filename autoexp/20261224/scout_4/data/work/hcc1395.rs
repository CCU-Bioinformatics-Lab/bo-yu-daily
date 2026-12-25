use std::fs; use std::collections::HashMap;
fn med(v:&Vec<f64>)->f64{let mut v=v.clone(); if v.is_empty(){return f64::NAN} v.sort_by(|a,b|a.total_cmp(b)); v[v.len()/2]}
struct R{c:String,p:u32,a:[f64;3],r:[f64;3],t:i32,m:i32}
fn vmr(v:&Vec<f64>)->(f64,f64){let n=v.len() as f64; let m=v.iter().sum::<f64>()/n; (m,v.iter().map(|x|(x-m).powi(2)).sum::<f64>()/(n-1.)/m)}
fn main(){ let l="/bip8_disk/boyu114/main_work/lab_report/"; let s=fs::read_to_string(format!("{l}hp_snv_ratio/2026-10-25_hcc1395_hp_split/tables/per_snv_hp.tsv")).unwrap();
 let rs:Vec<R>=s.lines().skip(1).map(|x|{let f:Vec<&str>=x.split('\t').collect(); let g=|i:usize|f[i].parse::<f64>().unwrap(); R{c:f[0].into(),p:f[1].parse().unwrap(),a:[g(2),g(3),g(4)],r:[g(5),g(6),g(7)],t:f[9].parse().unwrap_or(-1),m:f[10].parse().unwrap_or(-1)}}).collect();
 let d=|x:&R|x.a.iter().sum::<f64>()+x.r.iter().sum::<f64>();
 let o:Vec<&R>=rs.iter().filter(|x|x.t==2&&x.m==1).collect(); let dv:Vec<f64>=o.iter().map(|x|d(x)).collect(); let (m,v)=vmr(&dv); println!("1+1 n {} mean depth {m:.1} VMR {v:.2}",o.len());
 let lim=2.5*med(&dv); let tr:Vec<f64>=dv.iter().cloned().filter(|x|*x<=lim).collect(); println!("  sites depth>2.5x median: {} ; VMR without them {:.2}",dv.len()-tr.len(),vmr(&tr).1);
 // segments: consecutive in full list with same CN
 let mut segs:Vec<Vec<&R>>=vec![]; let mut last:Option<(String,i32,i32)>=None; for x in &rs{ if x.t<0{continue} let k=(x.c.clone(),x.t,x.m); if x.t==2&&x.m==1{ if last.as_ref()==Some(&k){segs.last_mut().unwrap().push(x)}else{segs.push(vec![x])}} last=Some(k);}
 let (mut sw,mut n)=(0.,0.); let gm=tr.iter().sum::<f64>()/tr.len() as f64; let mut sb=0.; println!("  1+1 runs {}",segs.len());
 let mut big=vec![]; for g in &segs{ let v:Vec<f64>=g.iter().map(|x|d(x)).filter(|x|*x<=lim).collect(); if v.is_empty(){continue} let mm=v.iter().sum::<f64>()/v.len() as f64; sw+=v.iter().map(|x|(x-mm).powi(2)).sum::<f64>(); sb+=v.len() as f64*(mm-gm).powi(2); n+=v.len() as f64; if g.len()>=15{big.push(g)}}
 println!("  variance split (trimmed): within-run/mean {:.2}, between-run/mean {:.2}",sw/n/gm,sb/n/gm);
 for g in &big{ let mut a=0.; let mut b=0.; let mut own=vec![]; let mut hv=vec![]; for x in g.iter(){let h=[x.a[0]+x.r[0],x.a[1]+x.r[1]]; a+=h[0].min(h[1]); b+=h[0].max(h[1]); if x.a[0]+x.a[1]>=3.{let i=if x.a[0]>x.a[1]{0}else{1}; own.push(h[i]/(h[0]+h[1])); hv.push(x.a[i]/h[i])}} println!("   {}:{:.1}-{:.1}Mb n {} depth med {} minorHP {:.3} ownHP share med {:.2} (share<0.42: {}) HPVAF>=.9 {:.2}",g[0].c,g[0].p as f64/1e6,g.last().unwrap().p as f64/1e6,g.len(),med(&g.iter().map(|x|d(x)).collect()),a/(a+b),med(&own),own.iter().filter(|z|**z<0.42).count(),hv.iter().filter(|z|**z>=0.9).count() as f64/hv.len().max(1) as f64)}
 // purity: clonal vs subclonal on mixtures
 let mut ix:HashMap<(String,u32),usize>=HashMap::new(); for (i,x) in rs.iter().enumerate(){ix.insert((x.c.clone(),x.p),i);}
 for t in ["t10_n40","t20_n30","t30_n20","t40_n10"]{ let s=fs::read_to_string(format!("{l}hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_clairs_detection_curve/{t}/tables/real_per_snv.tsv")).unwrap(); let mut acc:HashMap<(i32,usize),[f64;5]>=HashMap::new();
  for x in s.lines().skip(1){let f:Vec<&str>=x.split('\t').collect(); let Some(&i)=ix.get(&(f[0].into(),f[1].parse().unwrap())) else{continue}; let r=&rs[i]; if r.t<1{continue} let g=|i:usize|f[i].parse::<f64>().unwrap(); let al=g(3)+g(5)+g(7); let dp=al+g(2)+g(4)+g(6); let (a0,d0)=(r.a.iter().sum::<f64>(),d(r)); if d0<10.||dp<5.{continue} let v=a0/d0; let b=if v<0.15{0}else if v<0.3{1}else if v<0.6{2}else{3}; for k in [b,9]{let e=acc.entry((r.t,k)).or_insert([0.;5]); e[0]+=al; e[1]+=dp; e[2]+=a0; e[3]+=d0; e[4]+=1.;}}
  let pu=|e:&[f64;5],k:f64|{let r=(e[0]/e[1])/(e[2]/e[3]); 2.*r/(k*(1.-r)+2.*r)}; let p2=pu(&acc[&(2,9)],2.);
  print!("{t} purity CN2 {p2:.3}; CN2 by t50 VAF <.15 {:.3} .15-.3 {:.3} .3-.6 {:.3} >=.6 {:.3}; effective CN:",pu(&acc[&(2,0)],2.),pu(&acc[&(2,1)],2.),pu(&acc[&(2,2)],2.),pu(&acc[&(2,3)],2.));
  for k in [1,3,4,5,6,7]{let e=&acc[&(k,9)]; let r=(e[0]/e[1])/(e[2]/e[3]); print!(" {k}->{:.2}",2.*r*(1.-p2)/(p2*(1.-r)))} println!(); }
}
