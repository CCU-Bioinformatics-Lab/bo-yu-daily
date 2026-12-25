use std::collections::BTreeMap;use std::fs;
fn main(){
 let ss=fs::read_to_string("ss.xml").unwrap();let st:Vec<String>=ss.split("<si>").skip(1).map(|x|x.split("<t").skip(1).map(|y|{let y=&y[y.find('>').unwrap()+1..];y.split("</t>").next().unwrap().to_string()}).collect::<String>()).collect();
 let sh=fs::read_to_string("sheet1.xml").unwrap();let mut rows:Vec<BTreeMap<char,String>>=vec![];
 for r in sh.split("<row ").skip(1){let mut m=BTreeMap::new();for c in r.split("<c r=\"").skip(1){let col=c.chars().next().unwrap();if !c.chars().nth(1).unwrap().is_ascii_digit(){continue}
   if let Some(a)=c.find("<v>"){let v=&c[a+3..c.find("</v>").unwrap()];let head=&c[..a];m.insert(col,if head.contains("t=\"s\""){st[v.parse::<usize>().unwrap()].clone()}else{v.to_string()});}}rows.push(m);}
 println!("header {:?}",rows[0]);
 let num=|m:&BTreeMap<char,String>,c:char|m.get(&c).and_then(|x|x.parse::<f64>().ok());
 let mut by:BTreeMap<String,Vec<(f64,f64,Option<f64>,f64)>>=BTreeMap::new();let mut n=0;let mut fil=0;
 for r in &rows[1..]{if let (Some(s),Some(m),Some(v))=(r.get(&'A'),num(r,'J'),num(r,'K')){if r.get(&'E').map(|x|x.trim().len()!=1||x=="-").unwrap_or(true)||r.get(&'F').map(|x|x.trim().len()!=1||x=="-").unwrap_or(true)||r.get(&'C').map(|x|x=="X").unwrap_or(false)||num(r,'R').map(|x|x<=0.0).unwrap_or(false){continue}n+=1;let cells=num(r,'L').unwrap_or(0.)+num(r,'M').unwrap_or(0.)+num(r,'N').unwrap_or(0.);let hom=num(r,'N').unwrap_or(0.)/(num(r,'M').unwrap_or(0.)+num(r,'N').unwrap_or(0.)).max(1.);if m<0.01{fil+=1;}by.entry(s.clone()).or_default().push((m,v,num(r,'R'),hom));let _=cells;}}
 println!("rows {n}, samples {}, cell fraction<1% {fil}",by.len());
 // close pairs
 let(mut p,mut c10,mut c05)=(0,0,0);let mut samp=0;let mut sc=0;let(mut ag,mut agn,mut flip)=(0,0,0);let mut dd=vec![];let mut homs=0;let mut het=0;
 for v in by.values(){let w:Vec<_>=v.iter().filter(|x|x.0>=0.05).collect();if w.len()<2{continue}samp+=1;let mut any=false;
  for i in 0..w.len(){for j in i+1..w.len(){p+=1;let d=(w[i].0-w[j].0).abs();if d<0.1{c10+=1;any=true;}if d<0.05{c05+=1;}
    if let(Some(a),Some(b))=(w[i].2,w[j].2){if d>=0.1{agn+=1;if (a-b)*(w[i].0-w[j].0)<0.{flip+=1;}else{ag+=1;}}}}}
  if any{sc+=1;}}
 for v in by.values(){for x in v{if x.0>=0.05{if x.3>=0.2{homs+=1;}else{het+=1;if let Some(b)=x.2{dd.push((2.*b-x.0).abs());}}}}}
 dd.sort_by(|a,b|a.partial_cmp(b).unwrap());
 println!("samples >=2 muts at >=5% cells: {samp}, with a pair <0.10: {sc}; pairs {p}, <0.10 {c10}, <0.05 {c05}");
 println!("pairs >=0.10 apart with both bulk VAF: {agn}, same order {ag}, reversed {flip}");
 println!("muts >=5%: hom share>=20% {homs}, else {het}; |2*bulkVAF-cellfrac| n {} median {:.3} p90 {:.3} >0.10: {}",dd.len(),dd[dd.len()/2],dd[dd.len()*9/10],dd.iter().filter(|x|**x>0.1).count());
}
