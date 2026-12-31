// Bounded finite-channel numerical bounds and SECDED (8,4).
#[path="information_tail.rs"] mod information_tail;
type R<T>=Result<T,&'static str>;
fn bound(v:i64,lo:i64,hi:i64)->R<i64>{if (lo..=hi).contains(&v){Ok(v)}else{Err("bounded integer domain")}}
fn weights(v:&[i64],n:Option<usize>)->R<()> {if v.is_empty()||v.len()>8||n.map_or(false,|z|z!=v.len()){return Err("weight shape")}for &x in v{bound(x,0,1000)?;}Ok(())}
fn ksum(xs:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0.,0.);for x in xs{let y=x-c;let t=s+y;c=(t-s)-y;s=t;}s}
struct Channel<'a>{rows:&'a[Vec<i64>],n:usize,d:i64}
fn channel(w:&[Vec<i64>])->R<Channel<'_>>{if w.is_empty()||w.len()>8{return Err("channel shape")}let n=w[0].len();weights(&w[0],None)?;let d=w[0].iter().sum::<i64>();bound(d,1,1000)?;for r in w{weights(r,Some(n))?;if r.iter().sum::<i64>()!=d{return Err("common channel row total")}}Ok(Channel{rows:w,n,d})}
#[derive(Debug,Clone)]
pub struct ChannelInformation{pub prior_ticks:Vec<i64>,pub prior_total:i64,pub channel_total:i64,pub joint_ticks:Vec<Vec<i64>>,pub joint_total:i64,pub output_ticks:Vec<i64>,pub input_entropy:f64,pub output_entropy:f64,pub conditional_entropy:f64,pub mutual_information:f64,pub row_divergences:Vec<Option<f64>>,pub lower_bound:f64,pub upper_bound:Option<f64>,pub dual_gap:Option<f64>,pub roundoff_crossing:bool}
fn evaluate(p:&[i64],c:&Channel<'_>)->R<ChannelInformation>{
 weights(p,Some(c.rows.len()))?;let pt=p.iter().sum::<i64>();bound(pt,1,1000)?;
 let joint:Vec<Vec<i64>>=p.iter().zip(c.rows).map(|(&v,r)|r.iter().map(|&z|v*z).collect()).collect();
 let out:Vec<i64>=(0..c.n).map(|j|joint.iter().map(|r|r[j]).sum()).collect();
 let infos=c.rows.iter().map(|r|information_tail::finite_information_metrics(r,&out)).collect::<R<Vec<_>>>()?;
 let h=ksum(p.iter().zip(&infos).map(|(&w,r)|w as f64*r.entropy/pt as f64));
 let ds:Vec<_>=infos.iter().map(|v|v.kl_divergence).collect();
 let mut terms=vec![];for (&w,d) in p.iter().zip(&ds){if w>0{terms.push(w as f64*d.ok_or("positive prior support missing")?/pt as f64);}}
 let mi=ksum(terms);let raw=if ds.iter().any(|d|d.is_none()){None}else{Some(ds.iter().map(|d|d.unwrap()).fold(0.,f64::max))};let cross=raw.map_or(false,|v|v<mi);let u=raw.map(|v|mi.max(v));
 Ok(ChannelInformation{prior_ticks:p.to_vec(),prior_total:pt,channel_total:c.d,joint_ticks:joint,joint_total:pt*c.d,output_ticks:out.clone(),input_entropy:information_tail::finite_information_metrics(p,p)?.entropy,output_entropy:information_tail::finite_information_metrics(&out,&out)?.entropy,conditional_entropy:h,mutual_information:mi,row_divergences:ds,lower_bound:mi,upper_bound:u,dual_gap:u.map(|x|x-mi),roundoff_crossing:cross})
}
pub fn finite_channel_information(prior:&[i64],channel_weights:&[Vec<i64>])->R<ChannelInformation>{evaluate(prior,&channel(channel_weights)?)}
#[derive(Debug,Clone)]
pub struct CapacityGrid{pub grid:i64,pub examined:i64,pub lower_bound:f64,pub upper_bound:f64,pub dual_gap:f64,pub lower_prior_ticks:[i64;2],pub upper_prior_ticks:[i64;2],pub roundoff_crossing:bool}
pub fn binary_channel_capacity_grid(channel_weights:&[Vec<i64>],grid:i64)->R<CapacityGrid>{
 let c=channel(channel_weights)?;if c.rows.len()!=2{return Err("binary input required")}bound(grid,2,1000)?;let(mut lower,mut upper)=(-1.,f64::INFINITY);let(mut lp,mut up)=([0,0],[0,0]);let mut cross=false;
 for k in 0..=grid{let p=[grid-k,k];let r=evaluate(&p,&c)?;if r.lower_bound>lower{lower=r.lower_bound;lp=p}if let Some(u)=r.upper_bound{if u<upper{upper=u;up=p}}cross|=r.roundoff_crossing}
 cross|=upper<lower;upper=upper.max(lower);Ok(CapacityGrid{grid,examined:grid+1,lower_bound:lower,upper_bound:upper,dual_gap:upper-lower,lower_prior_ticks:lp,upper_prior_ticks:up,roundoff_crossing:cross})
}
fn syndrome(w:u8)->u8{let mut s=0;for i in 1..=7{if w&(1<<(i-1))!=0{s^=i}}s}
pub fn secded_encode(data:u8)->R<u8>{if data>15{return Err("four-bit data required")}let mut w=0;for (i,&p) in [3,5,6,7].iter().enumerate(){w|=((data>>i)&1)<<(p-1)}let s=syndrome(w);for &p in &[1,2,4]{if s&p!=0{w|=1<<(p-1)}}Ok(w|((w.count_ones() as u8%2)<<7))}
#[derive(Debug,Copy,Clone,PartialEq,Eq)]
pub enum DecodeStatus{Clean,CorrectedSingle,DetectedDouble}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Decode{pub status:DecodeStatus,pub syndrome:u8,pub overall_parity:u8,pub corrected:Option<u8>,pub corrected_position:Option<u8>,pub data:Option<u8>}
pub fn secded_decode(word:u8)->Decode{let s=syndrome(word);let p=word.count_ones()as u8%2;if s!=0&&p==0{return Decode{status:DecodeStatus::DetectedDouble,syndrome:s,overall_parity:p,corrected:None,corrected_position:None,data:None}}
 let pos=if p==1{Some(if s==0{8}else{s})}else{None};let w=pos.map_or(word,|j|word^(1<<(j-1)));let mut data=0;for (i,&j) in [3,5,6,7].iter().enumerate(){data|=((w>>(j-1))&1)<<i}
 Decode{status:if p==1{DecodeStatus::CorrectedSingle}else{DecodeStatus::Clean},syndrome:s,overall_parity:p,corrected:Some(w),corrected_position:pos,data:Some(data)}
}

#[cfg(test)]
mod channel_tests{
 use super::*;
 fn iv(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn ov(s:&str)->Vec<Option<f64>>{s.split(',').map(|x|if x=="null"{None}else{Some(x.parse().unwrap())}).collect()}
 fn mat(s:&str)->Vec<Vec<i64>>{s.split(';').map(iv).collect()}
 fn near(x:Option<f64>,y:Option<f64>){match(x,y){(None,None)=>(),(Some(a),Some(b))=>assert!((a-b).abs()<=2e-11*b.abs().max(1e-20),"{} vs {}",a,b),_=>panic!("missing value mismatch")}}
 fn cmp(a:&[Option<f64>],b:&[Option<f64>]){assert_eq!(a.len(),b.len());for (&x,&y) in a.iter().zip(b){near(x,y)}}
 #[test]
 fn fixtures(){
 let files=[include_str!("../tests/fixtures/finite-channel-1.tsv"),include_str!("../tests/fixtures/finite-channel-2.tsv"),include_str!("../tests/fixtures/finite-channel-3.tsv"),include_str!("../tests/fixtures/finite-channel-4.tsv")];let mut count=0;
 for row in files.iter().flat_map(|s|s.lines()).filter(|l|!l.starts_with('#')){let z:Vec<_>=row.split('\t').collect();let a=&z[1..];count+=1;match z[0]{
 "I"=>{let r=finite_channel_information(&iv(a[0]),&mat(a[1])).unwrap();assert_eq!(r.joint_ticks,mat(a[2]));assert_eq!(r.output_ticks,iv(a[3]));assert_eq!(r.joint_total,a[4].parse::<i64>().unwrap());cmp(&[Some(r.input_entropy),Some(r.output_entropy),Some(r.conditional_entropy),Some(r.mutual_information)],&ov(a[5]));cmp(&r.row_divergences,&ov(a[6]));near(r.upper_bound,ov(a[7])[0]);assert_eq!(r.lower_bound,r.mutual_information);}
 "C"=>{let w=mat(a[0]);let n=a[1].parse::<i64>().unwrap();let r=binary_channel_capacity_grid(&w,n).unwrap();let q=ov(a[2]);cmp(&[Some(r.lower_bound),Some(r.upper_bound)],&q[..2]);let c=q[2].unwrap();assert!(r.lower_bound<=c+1e-14&&r.upper_bound>=c-1e-14);assert_eq!(r.examined,n+1);assert_eq!(r.lower_prior_ticks.iter().sum::<i64>(),n);assert_eq!(r.upper_prior_ticks.iter().sum::<i64>(),n);near(Some(finite_channel_information(&r.lower_prior_ticks,&w).unwrap().lower_bound),Some(r.lower_bound));near(finite_channel_information(&r.upper_prior_ticks,&w).unwrap().upper_bound,Some(r.upper_bound));assert_eq!(r.dual_gap,r.upper_bound-r.lower_bound);}
 "E"=>assert_eq!(secded_encode(a[0].parse().unwrap()).unwrap(),a[1].parse::<u8>().unwrap()),
 "D"=>{let r=secded_decode(a[0].parse().unwrap());let b=ov(a[1]);let status=match r.status{DecodeStatus::Clean=>0.,DecodeStatus::CorrectedSingle=>1.,DecodeStatus::DetectedDouble=>2.};assert_eq!([Some(status),Some(r.syndrome as f64),Some(r.overall_parity as f64),r.corrected.map(f64::from),r.corrected_position.map(f64::from),r.data.map(f64::from)],b.as_slice());}
 _=>panic!("unknown fixture")
 }}assert_eq!(count,460);
 }
 #[test]
 fn exhaustive_guards(){
 let mut count=0;for d in 0..16{let w=secded_encode(d).unwrap();assert_eq!(secded_decode(w).data,Some(d));count+=1;for i in 0..8{let r=secded_decode(w^(1<<i));assert_eq!((r.status,r.corrected,r.corrected_position,r.data),(DecodeStatus::CorrectedSingle,Some(w),Some(i+1),Some(d)));count+=1;for j in i+1..8{let r=secded_decode(w^(1<<i)^(1<<j));assert_eq!((r.status,r.corrected,r.data),(DecodeStatus::DetectedDouble,None,None));count+=1;}}}assert_eq!(count,592);
 let r=finite_channel_information(&[1,0],&[vec![1,0],vec![0,1]]).unwrap();assert_eq!(r.mutual_information,0.);assert_eq!(r.upper_bound,None);assert_eq!(r.row_divergences,vec![Some(0.),None]);assert!(finite_channel_information(&[999,1],&[vec![500,500],vec![501,499]]).unwrap().mutual_information>0.);assert_eq!(finite_channel_information(&[1,999],&[vec![1,999],vec![1,999]]).unwrap().mutual_information,0.);
 assert_ne!(secded_decode(secded_encode(0).unwrap()^7).data,Some(0));
 assert!(finite_channel_information(&[1],&[vec![0]]).is_err());assert!(finite_channel_information(&[1,1],&[vec![1,0],vec![1,1]]).is_err());assert!(finite_channel_information(&[1000,1],&[vec![1],vec![1]]).is_err());assert!(finite_channel_information(&[1],&[vec![i64::MIN]]).is_err());assert!(finite_channel_information(&[1],&[vec![1001]]).is_err());assert!(binary_channel_capacity_grid(&[vec![1]],100).is_err());assert!(binary_channel_capacity_grid(&[vec![1],vec![1]],1).is_err());assert!(secded_encode(16).is_err());
 }
}
