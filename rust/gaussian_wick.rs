// Exact bounded formal Wick and Gaussian chain certificates; standalone Rust 2015 and 2021.
use std::collections::HashMap;
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
fn labels(x:&[i64],n:usize,cap:usize)->Result<Vec<usize>,&'static str>{
 if x.len()>cap{return Err("shape")}x.iter().map(|&i|integer(i,0,n as i64-1).map(|v|v as usize)).collect()
}
fn pairing_count(n:usize)->i64{if n%2!=0{0}else{(1..n).step_by(2).map(|i|i as i64).product()}}
fn rest(a:&[usize],j:usize)->Vec<usize>{let mut b=a[1..j].to_vec();b.extend_from_slice(&a[j+1..]);b}
fn pair(cov:&[Vec<i64>],a:&[usize],memo:&mut HashMap<Vec<usize>,(i64,i64)>)->(i64,i64){
 if a.is_empty(){return (1,1)}if a.len()%2!=0{return (0,0)}if let Some(&r)=memo.get(a){return r}
 let(mut w,mut c)=(0,0);for j in 1..a.len(){let(v,k)=pair(cov,&rest(a,j),memo);w+=cov[a[0]][a[j]]*v;c+=k;}
 memo.insert(a.to_vec(),(w,c));(w,c)
}
#[derive(Debug)]
pub struct WickCertificate{pub moment_numerator:i64,pub pairing_count:i64,pub branches:Vec<[i64;5]>}
fn wick(cov:&[Vec<i64>],a:&[usize])->Result<WickCertificate,&'static str>{
 let mut memo=HashMap::new();let(moment,count)=pair(cov,a,&mut memo);let mut branches=Vec::new();
 if !a.is_empty()&&a.len()%2==0{for j in 1..a.len(){let(v,c)=pair(cov,&rest(a,j),&mut memo);let w=cov[a[0]][a[j]];branches.push([j as i64,w,v,c,w*v]);}}
 if count!=pairing_count(a.len())||(!branches.is_empty()&&branches.iter().map(|b|b[4]).sum::<i64>()!=moment){return Err("pairing certificate")}
 Ok(WickCertificate{moment_numerator:moment,pairing_count:count,branches})
}
pub fn formal_wick_certificate(cov:&[Vec<i64>],l:&[i64])->Result<WickCertificate,&'static str>{
 let n=cov.len();if n==0||n>8||cov.iter().any(|r|r.len()!=n){return Err("shape")}
 for i in 0..n{for j in 0..n{integer(cov[i][j],-8,8)?;if cov[i][j]!=cov[j][i]{return Err("symmetric matrix required")}}}
 wick(cov,&labels(l,n,10)?)
}
#[derive(Debug)]
pub struct ChainCertificate{pub continuants:Vec<i64>,pub determinant:i64,pub precision:Vec<Vec<i64>>,pub inverse_numerators:Vec<Vec<i64>>,pub twice_action:i64,pub normalization_squared:[i64;2],pub wick:WickCertificate,pub moment_denominator:i64}
pub fn gaussian_chain_certificate(m:i64,q:&[i64],l:&[i64])->Result<ChainCertificate,&'static str>{
 integer(m,0,4)?;let n=q.len();if n==0||n>8{return Err("shape")}for &x in q{integer(x,-8,8)?;}
 let l=labels(l,n,4)?;let a=2+m;let mut theta=vec![1,a];for j in 2..=n{theta.push(a*theta[j-1]-theta[j-2]);if theta[j]<=theta[j-1]{return Err("positive continuant")}}
 let det=theta[n];let precision:Vec<Vec<i64>>=(0..n).map(|i|(0..n).map(|j|if i==j{a}else if i+1==j||j+1==i{-1}else{0}).collect()).collect();
 let inv:Vec<Vec<i64>>=(0..n).map(|i|(0..n).map(|j|theta[i.min(j)]*theta[n-1-i.max(j)]).collect()).collect();
 for i in 0..n{for j in 0..n{let got=a*inv[i][j]-if i>0{inv[i-1][j]}else{0}-if i+1<n{inv[i+1][j]}else{0};if got!=if i==j{det}else{0}{return Err("inverse certificate")}}}
 let mut action=q[0]*q[0]+q[n-1]*q[n-1]+m*q.iter().map(|x|x*x).sum::<i64>();
 for j in 1..n{action+=(q[j]-q[j-1])*(q[j]-q[j-1]);}
 let mut quadratic=0;for i in 0..n{for j in 0..n{quadratic+=q[i]*precision[i][j]*q[j];}}
 if action!=quadratic||action<0{return Err("action certificate")}
 let w=wick(&inv,&l)?;let d=if l.len()%2!=0{1}else{det.pow((l.len()/2) as u32)};
 Ok(ChainCertificate{continuants:theta,determinant:det,precision,inverse_numerators:inv,twice_action:action,normalization_squared:[1,det],wick:w,moment_denominator:d})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{if s=="-"{vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
 fn rows(s:&str,n:usize)->Vec<Vec<i64>>{ints(s).chunks(n).map(|x|x.to_vec()).collect()}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/gaussian-wick.txt").lines();assert_eq!(lines.clone().count(),195);
  for line in lines{let a:Vec<_>=line.split('|').collect();match a[0]{
   "W"=>{let r=formal_wick_certificate(&rows(a[2],a[1].parse().unwrap()),&ints(a[3])).unwrap();assert_eq!(vec![r.moment_numerator,r.pairing_count],ints(a[4]));assert_eq!(r.branches.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[5]));},
   "G"=>{let q=ints(a[2]);let r=gaussian_chain_certificate(a[1].parse().unwrap(),&q,&ints(a[3])).unwrap();assert_eq!(r.continuants,ints(a[4]));assert_eq!(r.precision,rows(a[5],q.len()));assert_eq!(r.inverse_numerators,rows(a[6],q.len()));assert_eq!(vec![r.determinant,r.twice_action,r.normalization_squared[0],r.normalization_squared[1],r.wick.moment_numerator,r.wick.pairing_count,r.moment_denominator],ints(a[7]));assert_eq!(r.wick.branches.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[8]));},
   _=>panic!("unknown fixture")
  }}
 }
 #[test]fn guards(){
  assert!(formal_wick_certificate(&[],&[]).is_err());assert!(formal_wick_certificate(&[vec![1,0]],&[]).is_err());assert!(formal_wick_certificate(&[vec![1,2],vec![1,1]],&[]).is_err());assert!(formal_wick_certificate(&[vec![i64::MIN]],&[]).is_err());assert!(formal_wick_certificate(&[vec![1]],&[i64::MAX]).is_err());assert!(formal_wick_certificate(&[vec![1]],&[0;11]).is_err());
  for m in [-1,5,i64::MIN]{assert!(gaussian_chain_certificate(m,&[1],&[]).is_err());}
  assert!(gaussian_chain_certificate(0,&[],&[]).is_err());assert!(gaussian_chain_certificate(0,&[0;9],&[]).is_err());assert!(gaussian_chain_certificate(0,&[i64::MAX],&[]).is_err());assert!(gaussian_chain_certificate(0,&[1],&[1]).is_err());assert!(gaussian_chain_certificate(0,&[1],&[0;5]).is_err());
  let r=formal_wick_certificate(&[vec![-8]],&[0;10]).unwrap();assert_eq!((r.pairing_count,r.moment_numerator),(945,-945*8_i64.pow(5)));
  let g=gaussian_chain_certificate(0,&[1],&[0,0]).unwrap();assert_eq!((g.twice_action,g.wick.moment_numerator,g.moment_denominator),(2,1,2));
 }
}
