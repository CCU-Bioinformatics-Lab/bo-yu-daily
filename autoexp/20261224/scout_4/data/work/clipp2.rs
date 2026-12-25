// stdin: `unzip -c` stream of CliPP zips. args: consensus sample annotation table
use std::collections::HashMap; use std::io::{self,BufRead,Read};
#[derive(Default)] struct S{proj:String,cl:Vec<(u32,f64,f64)>,mu:Vec<(u8,u32,u32)>,nf:u32}
fn q(v:&mut Vec<f64>,p:f64)->f64{ if v.is_empty(){return f64::NAN} v.sort_by(|a,b|a.partial_cmp(b).unwrap()); v[((v.len()-1) as f64*p).round() as usize]}
fn main(){
 let ann=std::env::args().nth(1).unwrap(); let mut t=String::new(); std::fs::File::open(ann).unwrap().read_to_string(&mut t).unwrap();
 let mut it=t.lines(); let h:Vec<&str>=it.next().unwrap().split('\t').collect(); let c=|n:&str|h.iter().position(|x|*x==n).unwrap();
 let (ci,cp,cn,cr,cs)=(c("tumour_aliquot_id"),c("purity"),c("nrpcc"),c("is_preferred"),c("num_subclones"));
 let mut an:HashMap<String,(f64,f64,bool,i32)>=HashMap::new();
 for l in it{let f:Vec<&str>=l.split('\t').collect(); an.insert(f[ci].into(),(f[cp].parse().unwrap_or(f64::NAN),f[cn].parse().unwrap_or(f64::NAN),f[cr]=="TRUE",f[cs].parse().unwrap_or(-1)));}
 let mut m:HashMap<String,S>=HashMap::new(); let mut cur=String::new(); let mut mode=0;
 for l in io::stdin().lock().lines().map_while(Result::ok){
  if l.starts_with("  inflating:")||l.starts_with(" extracting:"){let p=l.split_whitespace().last().unwrap(); let f:Vec<&str>=p.split('/').collect(); if f.len()<3||p.contains("MACOSX"){mode=0;continue}
   cur=f[1].to_string(); let e=m.entry(cur.clone()).or_default(); e.proj=f[0].into(); if f[2].starts_with("subclonal"){e.nf+=1} mode=if f[2].starts_with("subclonal"){1}else if f[2].starts_with("mutation"){2}else{0}; continue}
  if mode==0||l.is_empty()||l.starts_with("c"){continue}
  let f:Vec<&str>=l.split('\t').collect(); if f.len()<3{continue}
  let e=m.get_mut(&cur).unwrap();
  if mode==1{ if let (Ok(a),Ok(b),Ok(c))=(f[0].parse::<f64>(),f[1].parse::<f64>(),f[2].parse::<f64>()){e.cl.push((a as u32,b,c))}}
  else { let ch=match f[0]{"X"=>23,"Y"=>24,x=>x.parse().unwrap_or(0)}; if let (Ok(p),Ok(k))=(f[1].parse::<f64>(),f[2].parse::<f64>()){ e.mu.push((ch,p as u32,k as u32)) } }
 }
 println!("samples {} with_annotation {}",m.len(),m.keys().filter(|k|an.contains_key(*k)).count());
 // per sample
 let mut khist=[0usize;12]; let mut gaps:Vec<(f64,f64,usize,f64)>=vec![]; let mut pref=0;
 let mut out=String::from("sample\tproj\tnrpcc\tpurity\tK\tgap\tccf_hi\tccf_lo\tn_hi\tn_lo\tcramerV\tcross_1_10kb\texp_1_10kb\tcross_1_20kb\twithin_1_10kb\texp_within\tclonal\n");
 let mut names:Vec<&String>=m.keys().collect(); names.sort();
 for k in names{ let s=&m[k]; let Some(a)=an.get(k) else{continue}; if !a.2||s.cl.is_empty()||s.nf!=1{continue} pref+=1;
  khist[s.cl.len().min(11)]+=1; let mut cl=s.cl.clone(); cl.sort_by(|x,y|y.2.partial_cmp(&x.2).unwrap());
  let mut mu=s.mu.clone(); mu.sort();
  for w in 0..cl.len().saturating_sub(1){ let (x,y)=(cl[w],cl[w+1]); let g=(x.2-y.2)/a.0;
   let mut ch=[[0f64;25];2]; for r in &mu{ if r.2==x.0{ch[0][r.0 as usize]+=1.}else if r.2==y.0{ch[1][r.0 as usize]+=1.}}
   let (n0,n1):(f64,f64)=(ch[0].iter().sum(),ch[1].iter().sum()); let mut x2=0.; for c in 1..25{let t=ch[0][c]+ch[1][c]; if t>0.{for z in 0..2{let e=t*[n0,n1][z]/(n0+n1); if e>0.{x2+=(ch[z][c]-e).powi(2)/e}}}}
   let v=((x2-22.).max(0.)/(n0+n1)).sqrt();
   let (mut c10,mut c20,mut w10)=(0,0,0); for i in 0..mu.len(){ if mu[i].2!=x.0&&mu[i].2!=y.0{continue} for j in i+1..mu.len(){ if mu[j].0!=mu[i].0{break} let d=mu[j].1-mu[i].1; if d>20000{break} if d<1000||(mu[j].2!=x.0&&mu[j].2!=y.0){continue} if mu[i].2!=mu[j].2{c20+=1; if d<=10000{c10+=1}}else if d<=10000{w10+=1}}}
   let e=n0*n1*2.*9000./2.8e9; let ew=(n0*n0+n1*n1)*9000./2.8e9;
   out+=&format!("{}\t{}\t{:.2}\t{:.2}\t{}\t{:.4}\t{:.3}\t{:.3}\t{}\t{}\t{:.3}\t{}\t{:.1}\t{}\t{}\t{:.1}\t{}\n",k,s.proj,a.1,a.0,cl.len(),g,x.2/a.0,y.2/a.0,n0,n1,v,c10,e,c20,w10,ew,(w==0) as u8);
   gaps.push((g,a.1,w,v)); } }
 println!("preferred {pref} K hist {:?}",khist);
 std::fs::write("clipp_gaps2.tsv",out).unwrap();
 for (lo,hi) in [(0.,5.),(5.,10.),(10.,20.),(20.,40.),(40.,1e9)]{ let mut v:Vec<f64>=gaps.iter().filter(|g|g.1>=lo&&g.1<hi).map(|g|g.0).collect(); let n=v.len(); if n==0{continue} let c=v.iter().filter(|x|**x<0.1).count(); let mn=q(&mut v,0.); let p1=q(&mut v,0.01);
  println!("nrpcc {lo}-{hi} pairs {n} gap min {mn:.3} p1 {p1:.3} p5 {:.3} median {:.3} <0.10: {c} ({:.1}%)",q(&mut v,0.05),q(&mut v,0.5),100.*c as f64/n as f64);}
 for (nm,lo,hi) in [("<0.15",0.,0.15),("0.15-0.25",0.15,0.25),("0.25-0.4",0.25,0.4),(">=0.4",0.4,9.)]{ let mut v:Vec<f64>=gaps.iter().filter(|g|g.0>=lo&&g.0<hi&&g.2>0).map(|g|g.3).collect(); println!("subclonal-pair gap {nm} n {} chrom CramerV median {:.3} p90 {:.3}",v.len(),q(&mut v,0.5),q(&mut v,0.9)); }
}
