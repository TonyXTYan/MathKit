type R<T>=Result<T,&'static str>;
const S:i64=1024;
fn integer(x:i64,l:i64,u:i64)->R<i64>{if x<l||x>u{Err("invalid integer tick or size")}else{Ok(x)}}
fn vec(v:&[i64],m:usize,l:i64,u:i64)->R<()>{if v.is_empty()||v.len()>m||v.iter().any(|&x|x<l||x>u){Err("invalid vector")}else{Ok(())}}
fn coarse(v:&[i64],b:i64)->R<Vec<i64>>{let b=integer(b,1,v.len() as i64)? as usize;if v.len()%b!=0{return Err("block must divide path length")}Ok(v.chunks(b).map(|x|x.iter().sum()).collect())}
#[derive(Debug,PartialEq)]pub struct IncrementTrace{pub increments:Vec<i64>,pub path:Vec<i64>,pub quadratic_variation:i64,pub left_integral:i64,pub right_integral:i64,pub twice_midpoint_integral:i64}
fn trace(v:&[i64])->IncrementTrace{let(mut w,mut q,mut l,mut r)=(0,0,0,0);let mut path=vec![0];for &d in v{l+=w*d;q+=d*d;w+=d;r+=w*d;path.push(w)}IncrementTrace{increments:v.to_vec(),path,quadratic_variation:q,left_integral:l,right_integral:r,twice_midpoint_integral:l+r}}
#[derive(Debug,PartialEq)]pub struct IncrementCertificate{pub fine:IncrementTrace,pub coarse:IncrementTrace}
pub fn dyadic_increment_certificate(d:&[i64],b:i64)->R<IncrementCertificate>{vec(d,4096,-8192,8192)?;Ok(IncrementCertificate{fine:trace(d),coarse:trace(&coarse(d,b)?)})}
fn factor(m:i64,s:i64,t:i64,d:i64,milstein:bool)->f64{let(m,s,t,d,b)=(m as i128,s as i128,t as i128,d as i128,S as i128);let b2=b*b;let a=b2+m*t+s*d;
    if milstein{(2*b2*a+s*s*(d*d-t*b)) as f64/(2*b2*b2) as f64}else{a as f64/b2 as f64}}
fn state(x:f64,f:f64)->R<f64>{if x==0.||f==0.{return Ok(0.)}let y=x*f;if !y.is_finite()||y.abs()<f64::MIN_POSITIVE{Err("nonzero step leaves normal finite range")}else{Ok(y)}}
#[derive(Debug,PartialEq)]pub struct GbmTrace{pub euler:Vec<f64>,pub milstein:Vec<f64>}
fn integrate(x:f64,m:i64,s:i64,t:i64,v:&[i64])->R<GbmTrace>{let mut euler=vec![x];let mut milstein=vec![x];for &d in v{
    euler.push(state(*euler.last().unwrap(),factor(m,s,t,d,false))?);milstein.push(state(*milstein.last().unwrap(),factor(m,s,t,d,true))?);}
    Ok(GbmTrace{euler,milstein})}
#[derive(Debug,PartialEq)]pub struct PairedGbm{pub fine:GbmTrace,pub coarse:GbmTrace,pub exact_final:f64,pub time:f64,pub terminal_brownian:f64,pub log_growth:f64}
pub fn paired_gbm_dyadic(x0:i64,m:i64,s:i64,dt:i64,d:&[i64],b:i64)->R<PairedGbm>{
    integer(x0,0,1_000_000)?;integer(m,-2048,2048)?;integer(s,0,2048)?;integer(dt,1,1024)?;vec(d,512,-8192,8192)?;let c=coarse(d,b)?;let t=dt*d.len() as i64;
    if t>65536{return Err("time horizon exceeds 64")}
    let x=x0 as f64/S as f64;let w=d.iter().sum::<i64>();let g=(2*S*(m*t+s*w)-s*s*t) as f64/(2*S*S*S) as f64;
    let exact=if x==0.{0.}else if g.abs()<=700.{x*g.exp()}else{(x.ln()+g).exp()};
    if x!=0.&&(!exact.is_finite()||exact<f64::MIN_POSITIVE){return Err("exact nonzero path leaves normal finite range")}
    Ok(PairedGbm{fine:integrate(x,m,s,dt,d)?,coarse:integrate(x,m,s,dt*b,&c)?,exact_final:exact,time:t as f64/S as f64,terminal_brownian:w as f64/S as f64,log_growth:g})
}
type Fraction=[i64;2];
fn fraction(p:i64,q:i64)->Fraction{let(mut a,mut b)=(p.abs(),q);while b!=0{(a,b)=(b,a%b)}[p/a,q/a]}
#[derive(Debug,PartialEq)]pub struct Importance{pub ordinary:Fraction,pub self_normalized:Option<Fraction>,pub effective_size:Option<Fraction>,pub mean_weight:Fraction,pub sample_variance:Option<f64>,pub standard_error:Option<f64>}
pub fn dyadic_importance_estimate(y:&[i64],w:&[i64])->R<Importance>{
    vec(y,128,-8192,8192)?;vec(w,128,0,8192)?;if y.len()!=w.len(){return Err("sample length mismatch")}
    let n=y.len() as i64;let(mut z,mut weight,mut w2,mut q)=(0_i64,0_i64,0_i64,0_i128);
    for(&a,&b)in y.iter().zip(w){let v=a*b;z+=v;weight+=b;w2+=b*b;q+=(v as i128)*(v as i128)}
    let var=if n==1{None}else{Some((n as i128*q-(z as i128)*(z as i128)) as f64/(n as f64*(n-1) as f64*(S as f64).powi(4)))};
    Ok(Importance{ordinary:fraction(z,n*S*S),self_normalized:if weight==0{None}else{Some(fraction(z,S*weight))},effective_size:if weight==0{None}else{Some(fraction(weight*weight,w2))},mean_weight:fraction(weight,n*S),sample_variance:var,standard_error:var.map(|x|(x/n as f64).sqrt())})
}
#[cfg(test)]
mod tests{
use super::*;
fn seq(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
fn fl(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
fn close(a:f64,b:f64){assert!((a-b).abs()<=f64::from_bits(1).max(b.abs()*5e-12),"{} vs {}",a,b)}
fn optional(a:Option<f64>,b:&str){if b=="-"{assert_eq!(a,None)}else{close(a.unwrap(),b.parse().unwrap())}}
fn frac(s:&str)->Fraction{let a=seq(s);[a[0],a[1]]}
fn opt_frac(s:&str)->Option<Fraction>{if s=="-"{None}else{Some(frac(s))}}
fn check_trace(g:&IncrementTrace,p:Vec<i64>,v:Vec<i64>){assert_eq!(g.path,p);assert_eq!([g.quadratic_variation,g.left_integral,g.right_integral,g.twice_midpoint_integral].to_vec(),v);assert_eq!(2*g.left_integral+g.quadratic_variation,p.last().unwrap().pow(2));assert_eq!(g.right_integral-g.left_integral,g.quadratic_variation)}
#[test]fn increments(){
 let data=include_str!("../tests/fixtures/dyadic-increments.tsv");assert_eq!(data.lines().count(),72);
 for l in data.lines(){let a:Vec<_>=l.split('\t').collect();let g=dyadic_increment_certificate(&seq(a[0]),a[1].parse().unwrap()).unwrap();check_trace(&g.fine,seq(a[2]),seq(a[4]));check_trace(&g.coarse,seq(a[3]),seq(a[5]));assert_eq!(g.fine.path.last(),g.coarse.path.last());}
 let g=dyadic_increment_certificate(&vec![8192;4096],4096).unwrap();assert_eq!(g.coarse.quadratic_variation,33554432_i64.pow(2));assert_eq!(g.fine.twice_midpoint_integral,g.coarse.twice_midpoint_integral);
}
#[test]fn gbm(){
 let data=include_str!("../tests/fixtures/paired-gbm.tsv");assert_eq!(data.lines().count(),70);
 for l in data.lines(){let a:Vec<_>=l.split('\t').collect();let p=seq(a[0]);let g=paired_gbm_dyadic(p[0],p[1],p[2],p[3],&seq(a[1]),p[4]).unwrap();let z=fl(a[6]);
 for(v,w)in [(&g.fine.euler,fl(a[2])),(&g.fine.milstein,fl(a[3])),(&g.coarse.euler,fl(a[4])),(&g.coarse.milstein,fl(a[5]))]{assert_eq!(v.len(),w.len());for(&x,y)in v.iter().zip(w){close(x,y);}}
 close(g.exact_final,z[0]);assert_eq!(vec![g.time,g.terminal_brownian,g.log_growth],z[1..]);}
}
#[test]fn importance(){
 let data=include_str!("../tests/fixtures/dyadic-importance.tsv");assert_eq!(data.lines().count(),77);
 for l in data.lines(){let a:Vec<_>=l.split('\t').collect();let g=dyadic_importance_estimate(&seq(a[0]),&seq(a[1])).unwrap();assert_eq!(g.ordinary,frac(a[2]));assert_eq!(g.self_normalized,opt_frac(a[3]));assert_eq!(g.effective_size,opt_frac(a[4]));assert_eq!(g.mean_weight,frac(a[5]));optional(g.sample_variance,a[6]);optional(g.standard_error,a[7]);}
}
#[test]fn guards(){
 for d in [vec![],vec![8193],vec![-8193],vec![0;4097]]{assert!(dyadic_increment_certificate(&d,1).is_err());}
 for b in [0,3,5]{assert!(dyadic_increment_certificate(&[0,1,2,3],b).is_err());}
 for [x,m,s,t] in [[-1,0,0,1],[1000001,0,0,1],[1,2049,0,1],[1,0,-1,1],[1,0,2049,1],[1,0,0,0],[1,0,0,1025]]{assert!(paired_gbm_dyadic(x,m,s,t,&[0],1).is_err());}
 for (m,s,t,d,b) in [(0,0,1024,vec![0;65],1),(0,2048,1,vec![8192;512],1),(0,2048,1,vec![-8192;512],1),(0,2048,1,[vec![8192;256],vec![-8192;256]].concat(),256),(-2047,0,512,vec![0;128],1)]{assert!(paired_gbm_dyadic(1024,m,s,t,&d,b).is_err());}
 for (y,w) in [(vec![],vec![]),(vec![0],vec![0,1]),(vec![8193],vec![1]),(vec![0],vec![-1]),(vec![0],vec![8193]),(vec![0;129],vec![1;129])]{assert!(dyadic_importance_estimate(&y,&w).is_err());}
 assert!(dyadic_importance_estimate(&[8192,8192,8191],&[8192;3]).unwrap().sample_variance.unwrap()>0.);
 assert_eq!(paired_gbm_dyadic(1024,0,1024,1024,&[-1024,1024],2).unwrap().fine.euler[1],0.);
}
}
