use std::convert::TryInto;use std::fs;
#[derive(Debug,Clone)]enum V{Nil,Sym(String),Str(Vec<String>),Num(Vec<f64>),List(Vec<V>,Vec<String>),Pair(Vec<(String,V)>),Other}
struct R{b:Vec<u8>,i:usize,refs:Vec<V>}
impl R{fn int(&mut self)->i32{let x=i32::from_be_bytes(self.b[self.i..self.i+4].try_into().unwrap());self.i+=4;x}
fn dbl(&mut self)->f64{let x=f64::from_be_bytes(self.b[self.i..self.i+8].try_into().unwrap());self.i+=8;x}
fn names(a:&V)->Vec<String>{if let V::Pair(p)=a{for (k,v) in p{if k=="names"{if let V::Str(s)=v{return s.clone()}}}}vec![]}
fn item(&mut self)->V{let f=self.int();let t=f&255;let at=f&512!=0;let tag=f&1024!=0;
 match t{254|242|253|251|241=>V::Nil,1=>{let s=self.item();let n=if let V::Str(x)=s{x[0].clone()}else{"".into()};let v=V::Sym(n);self.refs.push(v.clone());v}
 255=>{let mut k=f>>8;if k==0{k=self.int();}self.refs[(k-1) as usize].clone()}
 2|6=>{let mut out=vec![];let mut at=at;let mut tag=tag;loop{if at{self.item();}let k=if tag{if let V::Sym(s)=self.item(){s}else{"".into()}}else{"".into()};let v=self.item();out.push((k,v));
   let f=self.int();let t=f&255;if t==254{break}if t!=2{panic!("pair tail {t}")}at=f&512!=0;tag=f&1024!=0;}V::Pair(out)}
 9=>{let n=self.int();if n<0{return V::Str(vec!["NA".into()])}let s=String::from_utf8_lossy(&self.b[self.i..self.i+n as usize]).to_string();self.i+=n as usize;V::Str(vec![s])}
 10|13=>{let n=self.int();let v=(0..n).map(|_|self.int() as f64).collect();if at{self.item();}V::Num(v)}
 14=>{let n=self.int();let v=(0..n).map(|_|self.dbl()).collect();if at{self.item();}V::Num(v)}
 16=>{let n=self.int();let v=(0..n).map(|_|if let V::Str(s)=self.item(){s[0].clone()}else{"".into()}).collect();if at{self.item();}V::Str(v)}
 19=>{let n=self.int();let v=(0..n).map(|_|self.item()).collect();let nm=if at{let a=self.item();Self::names(&a)}else{vec![]};V::List(v,nm)}
 238=>{let _i=self.item();let s=self.item();let _a=self.item();if let V::Pair(p)=&s{ // compact seq
   if let Some((_,V::Num(x)))=p.get(0){return V::Num((0..x[0] as usize).map(|k|x[1]+k as f64*x[2]).collect())}} if let V::Num(x)=&s{if x.len()==3{return V::Num((0..x[0] as usize).map(|k|x[1]+k as f64*x[2]).collect())}} V::Other}
 _=>panic!("type {t} at {}",self.i)}}}
fn show(v:&V,d:usize,nm:&str){let p=" ".repeat(d*2);match v{V::List(x,n)=>{println!("{p}{nm} list {} names {:?}",x.len(),&n[..n.len().min(12)]);for i in 0..x.len().min(if d==0{20}else{2}){show(&x[i],d+1,n.get(i).map(|s|s.as_str()).unwrap_or(""));}}
 V::Num(x)=>println!("{p}{nm} num {} {:?}",x.len(),&x[..x.len().min(12)]),V::Str(x)=>println!("{p}{nm} str {} {:?}",x.len(),&x[..x.len().min(6)]),V::Pair(x)=>for (k,v) in x{show(v,d,k)},o=>println!("{p}{nm} {:?}",o)}}
fn main(){let b=fs::read("tree.bin").unwrap();let mut r=R{b,i:5+2+12,refs:vec![]};let n=r.int();r.i+=n as usize;let v=r.item();if let V::Pair(p)=&v{if let V::List(x,_)=&p[0].1{if let V::List(t,_)=&x[6]{let c=|i:usize|if let V::Num(z)=&t[i]{z.clone()}else{panic!()};let(pt,nd,mu,pa)=(c(0),c(2),c(3),c(4));println!("first {:?} {:?} {:?} {:?}",&pt[..14],&nd[..14],&mu[..14],&pa[..14]);let mut lin=0;let mut br=0;let mut h=[0;25];let mut q=0;while q<pt.len(){let s=q;while q<pt.len()&&pt[q]==pt[s]{q+=1;}let mut k=std::collections::HashMap::new();let mut m=0;for i in s..q{if mu[i]>0.&&nd[i]!=pa[i]{m+=1;*k.entry(pa[i] as i64).or_insert(0)+=1;}}h[m.min(24)]+=1;if k.values().any(|z|*z>1){br+=1}else{lin+=1}}println!("nodes hist {:?} linear {} branching {}",h,lin,br);}}}}
