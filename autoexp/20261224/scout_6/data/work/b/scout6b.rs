use std::fs;
fn med(v:&[f64])->f64{let mut a=v.to_vec();a.sort_by(|x,y|x.partial_cmp(y).unwrap());let n=a.len();if n==0{return f64::NAN}if n%2==1{a[n/2]}else{(a[n/2-1]+a[n/2])/2.0}}
fn rank(v:&[f64])->Vec<f64>{let n=v.len();(0..n).map(|i|{let l=v.iter().filter(|x|**x<v[i]).count() as f64;let e=v.iter().filter(|x|**x==v[i]).count() as f64;l+(e+1.0)/2.0}).collect()}
fn pear(a:&[f64],b:&[f64])->f64{let n=a.len() as f64;let ma=a.iter().sum::<f64>()/n;let mb=b.iter().sum::<f64>()/n;let c:f64=a.iter().zip(b).map(|(x,y)|(x-ma)*(y-mb)).sum();let va:f64=a.iter().map(|x|(x-ma).powi(2)).sum();let vb:f64=b.iter().map(|x|(x-mb).powi(2)).sum();c/(va*vb).sqrt()}
fn rho(a:&[f64],b:&[f64])->f64{pear(&rank(a),&rank(b))}
fn main(){
 // S04 Table 2
 let w=[3.,3.,4.,4.,3.,4.,5.,4.,3.,2.];let s=[3.,4.,1.,1.,1.,2.,3.,4.,0.,0.];
 println!("S04 WES median10={} median8={} | sc median10={} median8={}",med(&w),med(&w[..8]),med(&s),med(&s[..8]));
 println!("S04 per sample WES-sc (8): {:?}",(0..8).map(|i|w[i]-s[i]).collect::<Vec<_>>());
 // Miles: sample subject dx n_cells n_mut K K_p n_truncal truncal
 let t=fs::read_to_string("lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/per_sample.tsv").unwrap();
 let r:Vec<Vec<f64>>=t.lines().skip(1).map(|l|{let f:Vec<&str>=l.split('\t').collect();vec![f[3],f[4],f[5],f[6],f[7],f[8]].iter().map(|x|x.parse().unwrap()).collect()}).collect();
 let bad:Vec<&Vec<f64>>=r.iter().filter(|x|x[3]>x[1]).collect();let ok:Vec<&Vec<f64>>=r.iter().filter(|x|x[3]<=x[1]).collect();
 println!("Miles n={} K>n_mut={} K_p>n_mut={}",r.len(),r.iter().filter(|x|x[2]>x[1]).count(),bad.len());
 println!("excess K_p-n_mut among violators: median={} max={}",med(&bad.iter().map(|x|x[3]-x[1]).collect::<Vec<_>>()),bad.iter().map(|x|x[3]-x[1]).fold(0.,f64::max));
 for (n,g) in [("all",r.iter().collect::<Vec<_>>()),("K_p<=n_mut",ok),("K_p>n_mut",bad)]{
  let c=|i:usize|g.iter().map(|x|x[i]).collect::<Vec<f64>>();
  println!("{} n={} med cells={} med n_mut={} med K_p={} med truncal={:.3} rho(K_p,truncal)={:.2} rho(K,truncal)={:.2} rho(K_p,cells)={:.2} rho(K_p,n_mut)={:.2}",n,g.len(),med(&c(0)),med(&c(1)),med(&c(3)),med(&c(5)),rho(&c(3),&c(5)),rho(&c(2),&c(5)),rho(&c(3),&c(0)),rho(&c(3),&c(1)));}
 for m in 2..=11{let g:Vec<&Vec<f64>>=r.iter().filter(|x|x[1]==m as f64).collect();if g.len()>0{println!("n_mut={} n={} K_p>n_mut={}",m,g.len(),g.iter().filter(|x|x[3]>x[1]).count());}}
 // replication: S fraction 0.31 vs 0.13; early bins replicated in 75% of S cells, late in 25%
 for f in [0.2,0.5]{ let v=|q:f64|{let a=f*(1.0+q*0.31);let b=(1.0-f)*(1.0+q*0.13);0.5*a/(a+b)};let(e,l)=(v(0.75),v(0.25));let d=e-l;let p=(e+l)/2.0;
  for dp in [40.0,160.0]{println!("repl f={} depth={} VAF early={:.4} late={:.4} diff={:.4} SNVs total for z=2: {:.0}",f,dp,e,l,d,2.0*2.0*4.0*p*(1.0-p)/dp/(d*d));}}
}
