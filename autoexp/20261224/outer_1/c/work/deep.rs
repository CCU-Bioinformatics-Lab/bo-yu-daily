// 小測：已看過的 dev 樹，只用「每個 SNV 在自己 HP 上的突變 read 數」，深度拉高後群數分得對嗎。
// 真值只用來抽 read 與評分；群數由二項混合 + BIC 決定。
use std::{env,fs,collections::BTreeMap,thread};
struct R(u64);
impl R{fn u(&mut self)->f64{self.0^=self.0<<13;self.0^=self.0>>7;self.0^=self.0<<17;(self.0>>11) as f64/(1u64<<53) as f64}}
fn em(h:&[(f64,f64)],n:f64,k:usize,r:&mut R,starts:usize)->f64{ // h=(alt,次數)
    let mut best=f64::NEG_INFINITY; let tot:f64=h.iter().map(|x|x.1).sum();
    for s in 0..starts{
        let mut p:Vec<f64>=vec![]; let mut w=vec![1.0/k as f64;k];
        for j in 0..k{ // 分位數起點或亂數起點（k-means++ 風格）
            if s==0{let mut c=0.0;let t=tot*(j as f64+0.5)/k as f64;let mut v=h[0].0;for x in h{c+=x.1;if c>=t{v=x.0;break}}p.push(v/n)}
            else{let d:Vec<f64>=h.iter().map(|x|x.1*p.iter().map(|q|(x.0/n-q).powi(2)).fold(if p.is_empty(){1.0}else{f64::MAX},f64::min)).collect();
                let z:f64=d.iter().sum();let mut t=r.u()*z;let mut v=h[0].0;for (x,y) in h.iter().zip(&d){t-=y;if t<=0.0{v=x.0;break}}p.push(v/n)}
        }
        for q in p.iter_mut(){*q=q.clamp(1e-5,1.0-1e-5)}
        let mut old=f64::NEG_INFINITY;
        for _ in 0..3000{
            let mut ll=0.0;let mut a=vec![0.0;k];let mut b=vec![0.0;k];
            for x in h{let l:Vec<f64>=(0..k).map(|j|w[j].max(1e-300).ln()+x.0*p[j].ln()+(n-x.0)*(1.0-p[j]).ln()).collect();
                let m=l.iter().cloned().fold(f64::NEG_INFINITY,f64::max);let z:f64=l.iter().map(|v|(v-m).exp()).sum();ll+=x.1*(m+z.ln());
                for j in 0..k{let g=(l[j]-m).exp()/z*x.1;a[j]+=g;b[j]+=g*x.0}}
            for j in 0..k{w[j]=a[j]/tot;if a[j]>0.0{p[j]=(b[j]/a[j]/n).clamp(1e-5,1.0-1e-5)}}
            if ll-old<1e-4{old=ll;break} old=ll;
        }
        if old>best{best=old}
    } best}
fn main(){
    let d=env::args().nth(1).unwrap(); let mut v:Vec<_>=fs::read_dir(&d).unwrap().map(|e|e.unwrap().path()).filter(|p|p.join("t1/post.tsv").exists()).collect(); v.sort();
    let deps=[40usize,240,1000,3000,10000];
    let hs:Vec<_>=(0..4).map(|t|{let v=v.clone();thread::spawn(move||{let mut out=vec![];
        for (i,p) in v.iter().enumerate().filter(|x|x.0%4==t){
            let rd=|f:&str|fs::read_to_string(p.join(f)).unwrap();
            let mut ccf:BTreeMap<String,f64>=BTreeMap::new(); for l in rd("in/truth_tree.tsv").lines().skip(1){let c:Vec<&str>=l.split('\t').collect();ccf.insert(c[0].into(),c[2].parse().unwrap());}
            let mut m:BTreeMap<String,usize>=BTreeMap::new(); for l in rd("in/truth.tsv").lines().skip(1){*m.entry(l.split('\t').nth(1).unwrap().into()).or_default()+=1}
            let rho:f64=rd("in/data_hp.tsv").lines().nth(1).unwrap().split('\t').nth(7).unwrap().parse().unwrap();
            let kt=ccf.len(); let mut c:Vec<f64>=ccf.values().cloned().collect(); c.sort_by(|a,b|a.partial_cmp(b).unwrap());
            let gap=c.windows(2).map(|x|x[1]-x[0]).fold(1.0,f64::min); let mn=ccf.keys().map(|k|*m.get(k).unwrap_or(&0)).min().unwrap();
            let kb=rd("t1/post.tsv").lines().skip(1).filter(|l|l.split('\t').count()>=4).map(|l|{let c:Vec<&str>=l.split('\t').collect();(c[3].parse::<f64>().unwrap(),c[0].parse::<usize>().unwrap())}).fold((-1.0,0),|a,b|if b.0>a.0{b}else{a}).1;
            let mut r=R(88172645463325252^((i as u64+1)*0x9E3779B97F4A7C15)); let mut ks=vec![];
            for dp in deps{let n=dp/2;let mut h:BTreeMap<usize,f64>=BTreeMap::new();
                for (k,&s) in &m{let f=ccf[k]*rho;for _ in 0..s{let a=(0..n).filter(|_|r.u()<f).count();*h.entry(a).or_default()+=1.0}}
                let hh:Vec<(f64,f64)>=h.iter().map(|x|(*x.0 as f64,*x.1)).collect();let tot:f64=hh.iter().map(|x|x.1).sum();
                let mut b=(f64::MAX,0);for k in 1..=7{let q=-2.0*em(&hh,n as f64,k,&mut r,8)+(2*k-1) as f64*tot.ln();if q<b.0{b=(q,k)}} ks.push(b.1)}
            out.push((p.file_name().unwrap().to_string_lossy().to_string(),kt,gap,mn,kb,ks));
        } out})}).collect();
    let mut o:Vec<_>=hs.into_iter().flat_map(|h|h.join().unwrap()).collect(); o.sort_by(|a,b|a.0.cmp(&b.0));
    println!("tree\tk_true\tmin_gap\tmin_snv\tk_now240_100kb\tk_deep{:?}",deps);
    for x in &o{println!("{}\t{}\t{:.4}\t{}\t{}\t{:?}",x.0,x.1,x.2,x.3,x.4,x.5)}
    let n=o.len(); println!("#n {} now_right {} now_within1 {}",n,o.iter().filter(|x|x.4==x.1).count(),o.iter().filter(|x|x.4.abs_diff(x.1)<=1).count());
    for (j,d) in deps.iter().enumerate(){println!("#depth {} right {} within1 {} over {} | now錯的裡面救回 {}",d,o.iter().filter(|x|x.5[j]==x.1).count(),o.iter().filter(|x|x.5[j].abs_diff(x.1)<=1).count(),o.iter().filter(|x|x.5[j]>x.1).count(),o.iter().filter(|x|x.4!=x.1&&x.5[j]==x.1).count())}
}
