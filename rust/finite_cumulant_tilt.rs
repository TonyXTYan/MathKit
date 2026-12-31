//! Bounded exact-weight finite-support cumulants and exponential tilt.
use std::collections::BTreeMap;
type Res<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;const MIN_THETA:f64=1e-140;
#[derive(Debug,Clone)]pub struct Cumulant{
 pub support:Vec<i64>,pub weights:Vec<i64>,pub base_mean:f64,pub base_mean_rational:[i64;2],pub theta:f64,pub theta_limit:f64,pub centered_cgf:f64,pub cgf:f64,pub cgf_relative_resolved:bool,pub mean:f64,pub mean_shift:f64,pub mean_relative_resolved:bool,pub variance:f64,pub rate:f64,pub probabilities:Vec<f64>,pub log_probabilities:Vec<f64>,pub anchor:i64,pub anchor_offset:f64}
#[derive(Debug,Clone)]pub struct Dual{
 pub status:&'static str,pub target:f64,pub theta:Option<f64>,pub rate:Option<f64>,pub mean_residual:Option<f64>,pub mean_tolerance:f64,pub bracket:Option<[f64;2]>,pub direction:Option<i8>,pub iterations:Option<usize>,pub state:Option<Cumulant>}
fn real(x:f64,a:f64,b:f64)->Res<f64>{if !x.is_finite()||x<a||x>b{Err("bounded finite real")}else{Ok(x)}}
fn sum<I:IntoIterator<Item=f64>>(xs:I)->f64{let mut s:f64=0.;let mut c=0.;for v in xs{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t}s+c}
fn gcd(mut a:i64,mut b:i64)->i64{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t}a}
struct Prepared{xs:Vec<i64>,ws:Vec<i64>,total:i64,num:i64,mean:f64,span:f64,limit:f64,rational:[i64;2],z:Vec<f64>}
fn prepare(values:&[i64],weights:&[i64])->Res<Prepared>{
 if values.len()!=weights.len()||!(1..=64).contains(&values.len()){return Err("1..64 support entries")}
 let mut m=BTreeMap::new();for (&x,&w) in values.iter().zip(weights){if !(-1000..=1000).contains(&x)||!(0..=1_000_000).contains(&w){return Err("bounded integer")}if w!=0{*m.entry(x).or_insert(0i64)+=w;}}
 if m.is_empty(){return Err("positive total weight")}
 let(xs,ws):(Vec<i64>,Vec<i64>)=m.into_iter().unzip();let total=ws.iter().sum::<i64>();let num=xs.iter().zip(ws.iter()).map(|(&x,&w)|x*w).sum::<i64>();let mean=num as f64/total as f64;let g=gcd(num,total);let span=(*xs.last().unwrap()-xs[0]) as f64;let limit=if span!=0.{64f64.min(500./span)}else{64.};
 let z=xs.iter().map(|&x|(x*total-num) as f64/total as f64).collect();
 Ok(Prepared{xs,ws,total,num,mean,span,limit,rational:[num/g,total/g],z})
}
fn exp_residual(u:f64)->f64{if u.abs()>0.5f64{return u.exp_m1()-u}let mut t=u*u/2.;let mut s=t;for k in 3..=28{t*=u/k as f64;s+=t;}s}
fn kl_factor(u:f64)->f64{if u.abs()>0.5f64{return u.exp()*u-u.exp_m1()}let mut t=u*u/2.;let mut s=t;for k in 3..=28{t*=u/k as f64;s+=(k-1) as f64*t;}s}
fn exact_mean_equal(p:&Prepared,x:f64)->bool{let dy=x*(1u64<<26) as f64;dy.fract()==0.&&(dy as i128)*(p.total as i128)==(p.num as i128)*(1i128<<26)}
fn exact_mean_offset(p:&Prepared,x:f64)->f64{
 let split=134217729.;let b=p.total as f64;let prod=x*b;let ca=split*x;let cb=split*b;let ah=ca-(ca-x);let al=x-ah;let bh=cb-(cb-b);let bl=b-bh;
 let err=((ah*bh-prod)+ah*bl+al*bh)+al*bl;((prod-p.num as f64)+err)/b
}
fn evaluate(p:&Prepared,theta:f64)->Res<Cumulant>{
 let theta=real(theta,-p.limit,p.limit)?;if theta!=0.&&theta.abs()<MIN_THETA{return Err("nonzero tilt under-resolution")}
 let anchor=if theta>=0.{*p.xs.last().unwrap()}else{p.xs[0]};let anchor_base=(anchor*p.total-p.num) as f64/p.total as f64;
 let d:Vec<f64>=p.xs.iter().map(|&x|(x-anchor) as f64).collect();let t:Vec<f64>=p.z.iter().map(|&x|theta*x).collect();let m=theta*anchor_base;let total=p.total as f64;
 let normalized:Vec<f64>=p.ws.iter().zip(&d).map(|(&w,&x)|w as f64*(theta*x).exp()).collect();let den=sum(normalized.iter().copied());let probabilities=normalized.iter().map(|&x|x/den).collect::<Vec<_>>();
 let anchor_offset=sum(normalized.iter().zip(&d).map(|(&v,&x)|v*x))/den;
 let variance=sum(normalized.iter().zip(&d).map(|(&v,&x)|v*(x-anchor_offset).powi(2)))/den;
 let (centered_cgf,mean_shift,logs)=if m<=32.{
  let delta=sum(p.ws.iter().zip(&t).map(|(&w,&u)|w as f64*exp_residual(u)))/total;let c=delta.ln_1p();
  let shift=sum(p.ws.iter().zip(&p.z).zip(&t).map(|((&w,&z),&u)|w as f64*z*u.exp_m1()))/total/(1.+delta);
  (c,shift,t.iter().map(|&x|x-c).collect::<Vec<_>>())
 }else{let lognorm=(den/total).ln();(m+lognorm,anchor_base+anchor_offset,d.iter().map(|&x|theta*x-lognorm).collect::<Vec<_>>())};
 let cgf=theta*p.mean+centered_cgf;let mean=if theta!=0.&&anchor_offset.abs()<0.25*p.span{anchor as f64+anchor_offset}else{p.mean+mean_shift};
 let rate=sum(p.ws.iter().zip(&logs).map(|(&w,&u)|w as f64*kl_factor(u)))/total;
 let log_probabilities=p.ws.iter().zip(&logs).enumerate().map(|(i,(&w,&u))|if probabilities[i]>=0.5{-(sum(normalized.iter().enumerate().filter_map(|(j,&v)|if i!=j{Some(v)}else{None}))/normalized[i]).ln_1p()}else{(w as f64/total).ln()+u}).collect::<Vec<_>>();
 if [centered_cgf,cgf,mean_shift,mean,variance,rate].iter().chain(probabilities.iter()).chain(log_probabilities.iter()).any(|x|!x.is_finite())||centered_cgf<0.||variance<0.||rate<0.{return Err("numerical tilt unresolved")}
 Ok(Cumulant{support:p.xs.clone(),weights:p.ws.clone(),base_mean:p.mean,base_mean_rational:p.rational,theta,theta_limit:p.limit,centered_cgf,cgf,cgf_relative_resolved:cgf.abs()>1024.*EPS*((theta*p.mean).abs()+centered_cgf),mean,mean_shift,mean_relative_resolved:mean.abs()>1024.*EPS*(p.mean.abs()+mean_shift.abs()),variance,rate,probabilities,log_probabilities,anchor,anchor_offset})
}
pub fn finite_cumulant(values:&[i64],weights:&[i64],theta:f64)->Res<Cumulant>{evaluate(&prepare(values,weights)?,theta)}
pub fn finite_tilt_for_mean(values:&[i64],weights:&[i64],target:f64)->Res<Dual>{
 let p=prepare(values,weights)?;let target=real(target,-1000.,1000.)?;let lx=p.xs[0] as f64;let hx=*p.xs.last().unwrap() as f64;let tol=128.*EPS*p.span.max(1.);let shift=exact_mean_offset(&p,target);
 let empty=|status|Dual{status,target,theta:None,rate:None,mean_residual:None,mean_tolerance:tol,bracket:None,direction:None,iterations:None,state:None};
 if target<lx||target>hx{return Ok(empty("outside-support"))}
 if exact_mean_equal(&p,target){let mut d=empty("base-mean");d.theta=Some(0.);d.rate=Some(0.);d.mean_residual=Some(0.);d.bracket=Some([0.,0.]);d.state=Some(evaluate(&p,0.)?);return Ok(d)}
 if target==lx||target==hx{let mut d=empty("endpoint");let w=if target==lx{p.ws[0]}else{*p.ws.last().unwrap()};d.rate=Some(((p.total-w) as f64/w as f64).ln_1p());d.direction=Some(if target==lx{-1}else{1});d.mean_residual=Some(0.);return Ok(d)}
 if shift.abs()<=tol||(target-lx).min(hx-target)<=tol{return Ok(empty("unresolved-target"))}
 let near=shift.abs()>0.25*p.span;let diff=|s:&Cumulant|if near{s.anchor_offset-(target-s.anchor as f64)}else{s.mean_shift-shift};
 let(mut lo,mut hi)=if shift>0.{(0.,p.limit)}else{(-p.limit,0.)};let dl=diff(&evaluate(&p,lo)?);let du=diff(&evaluate(&p,hi)?);
 if dl>tol||du< -tol{return Ok(empty("tilt-limit"))}if dl.abs()<=tol||du.abs()<=tol{return Ok(empty("unresolved-target"))}
 let mut best=None;let mut error=f64::INFINITY;let mut iterations=0;
 for k in 0..160{iterations=k+1;let mid=lo+(hi-lo)/2.;if mid==lo||mid==hi{break}let state=evaluate(&p,mid)?;let residual=diff(&state);if residual.abs()<error{best=Some(state);error=residual.abs();}
 if residual==0.{lo=mid;hi=mid;break}if residual<0.{lo=mid}else{hi=mid}if hi-lo<=8.*EPS*lo.abs().max(hi.abs()){break}}
 match best{Some(s) if error<=tol=>{let mut d=empty("resolved");d.theta=Some(s.theta);d.rate=Some(s.rate);d.mean_residual=Some(error);d.bracket=Some([lo.min(s.theta),hi.max(s.theta)]);d.iterations=Some(iterations);d.state=Some(s);Ok(d)},_=>Ok(empty("unresolved-target"))}
}
#[cfg(test)]mod tests{
 use super::*;
 fn vals(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn rel(x:f64,y:f64,line:&str){if y==0.{assert_eq!(x,0.,"{}",line)}else{assert!((x-y).abs()<=2e-10*y.abs(),"{} {} vs {}",line,x,y)}}
 #[test]fn independent_fixtures(){for line in include_str!("../tests/fixtures/finite-cumulant-tilt.tsv").lines(){
 let f:Vec<_>=line.split('|').collect();let xs=ints(f[1]);let ws=ints(f[2]);let theta:f64=f[3].parse().unwrap();
 if f[0]=="m"{let v=finite_cumulant(&xs,&ws,theta).unwrap();let r=vals(f[5]);assert_eq!(v.base_mean_rational.to_vec(),ints(f[4]));
 for &(x,y) in &[(v.centered_cgf,r[0]),(v.mean_shift,r[3]),(v.variance,r[4]),(v.rate,r[5]),(v.anchor_offset,r[6])]{rel(x,y,line)}
 assert!((v.cgf-r[1]).abs()<=2e-12*((theta*v.base_mean).abs()+r[0]+f64::from_bits(1)),"{}",line);assert!((v.mean-r[2]).abs()<=2e-12*r[2].abs().max(1.),"{}",line);
 for (a,b) in [(v.probabilities,vals(f[6])),(v.log_probabilities,vals(f[7]))].iter(){for (&x,&y) in a.iter().zip(b){rel(x,y,line)}}
 }else{let v=finite_tilt_for_mean(&xs,&ws,theta).unwrap();assert_eq!(v.status,"resolved","{}",line);let t=v.theta.unwrap();rel(t,f[4].parse().unwrap(),line);rel(v.rate.unwrap(),f[5].parse().unwrap(),line);assert!(v.mean_residual.unwrap()<=v.mean_tolerance);let b=v.bracket.unwrap();assert!(b[0]<=t&&t<=b[1]);}
 }}
 #[test]fn guards(){let v=finite_cumulant(&[0,10],&[1,1],50.).unwrap();assert_eq!(v.probabilities[1],1.);rel(v.log_probabilities[1],-(-500f64).exp(),"dominant log tail");
 assert!(finite_cumulant(&[-1,0,1],&[1,2,1],1e-140).unwrap().rate>0.);assert_eq!(finite_tilt_for_mean(&[0,1],&[1,1],0.5).unwrap().status,"base-mean");assert_eq!(finite_tilt_for_mean(&[0,1],&[1,2],2./3.).unwrap().status,"unresolved-target");assert_eq!(finite_tilt_for_mean(&[0,1],&[1,2],1.).unwrap().status,"endpoint");assert_eq!(finite_tilt_for_mean(&[0,1],&[1,2],f64::from_bits(1f64.to_bits()-1)).unwrap().status,"unresolved-target");assert_eq!(finite_tilt_for_mean(&[0,1],&[1,2],2.).unwrap().status,"outside-support");assert_eq!(finite_tilt_for_mean(&[5,5],&[1,1],5.).unwrap().status,"base-mean");assert_eq!(finite_tilt_for_mean(&[-1000,999,1000],&[1,1,1],999.9).unwrap().status,"tilt-limit");
 assert!(finite_cumulant(&[],&[],0.).is_err());assert!(finite_cumulant(&[1],&[0],0.).is_err());assert!(finite_cumulant(&[0,1],&[1,1],1e-141).is_err());assert!(finite_cumulant(&[0,1000],&[1,1],1.).is_err());assert!(finite_cumulant(&[i64::MIN],&[1],0.).is_err());assert!(finite_cumulant(&[1],&[i64::MAX],0.).is_err());}
}
