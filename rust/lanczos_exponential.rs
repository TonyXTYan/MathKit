// Exact bounded Taylor polynomial and fully reorthogonalized symmetric Krylov.
#[path="random_matrices.rs"] mod random_matrices;
use self::random_matrices::{Matrix,symmetric_eigen};
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{let r=a%b;a=b;b=r;}a}
fn rat(a:i128,b:i128)->String{let g=gcd(a,b);let(a,b)=(a/g,b/g);if b==1{a.to_string()}else{format!("{}/{}",a,b)}}
fn fact(n:usize)->i128{(1..=n).fold(1,|a,b|a*b as i128)}
#[derive(Debug)]pub struct Taylor{pub matrix:Vec<Vec<String>>,pub argument_norm_infinity:String,pub tail_bound:String,pub degree:usize}
pub fn matrix_exp_taylor(a:&[Vec<i64>],p:i64,q:i64,m:usize)->Result<Taylor,&'static str>{
 let n=a.len();if n<1||n>4||a.iter().any(|r|r.len()!=n||r.iter().any(|&x|x< -16||x>16))||p< -16||p>16||![1,2,4,8,16].contains(&q)||m>12{return Err("bounded exact argument")}
 let q=q as i128;let b:Vec<Vec<i128>>=a.iter().map(|r|r.iter().map(|&x|p as i128*x as i128).collect()).collect();let norm=b.iter().map(|r|r.iter().map(|x|x.abs()).sum::<i128>()).max().unwrap();
 if 2*norm>q{return Err("argument infinity norm exceeds 1/2")}
 let d=q.pow(m as u32)*fact(m);let mut power:Vec<Vec<i128>>=(0..n).map(|i|(0..n).map(|j|if i==j{1}else{0}).collect()).collect();let mut poly:Vec<Vec<i128>>=power.iter().map(|r|r.iter().map(|x|d*x).collect()).collect();let mut den=1;
 for j in 1..=m{
  power=(0..n).map(|i|(0..n).map(|l|(0..n).map(|k|power[i][k]*b[k][l]).sum()).collect()).collect();den*=q*j as i128;let c=d/den;
  for i in 0..n{for k in 0..n{poly[i][k]+=c*power[i][k]}}
 }
 let tn=norm.pow((m+1) as u32)*(m+2) as i128;let td=q.pow(m as u32)*fact(m+1)*(q*(m+2) as i128-norm);
 Ok(Taylor{matrix:poly.iter().map(|r|r.iter().map(|&x|rat(x,d)).collect()).collect(),argument_norm_infinity:rat(norm,q),tail_bound:rat(tn,td),degree:m})
}
const EPS:f64=f64::EPSILON;
const TINY_PRODUCT:f64=1.499696813895631e-241; // exact 2^-800
fn valid(x:f64)->bool{x.is_finite()&&x.abs()<=1e100&&(x==0.||x.abs()>=1e-200)}
fn grow(e:Vec<f64>,x:f64)->Vec<f64>{
 let mut q=x;let mut out=Vec::new();
 for a in e{let s=q+a;let b=s-q;let y=(q-(s-b))+(a-b);if y!=0.{out.push(y)}q=s;}
 if q!=0.{out.push(q)}out
}
fn product(a:f64,b:f64)->Result<(f64,f64),&'static str>{
 if a==0.||b==0.{return Ok((0.,0.))}
 let p=a*b;if !p.is_finite()||p.abs()<TINY_PRODUCT{return Err("unresolved tiny Krylov product")}
 let ca=134217729.*a;let ah=ca-(ca-a);let al=a-ah;let cb=134217729.*b;let bh=cb-(cb-b);let bl=b-bh;
 Ok((p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)))
}
fn dot_extra(a:&[f64],b:&[f64],ea:f64,eb:f64)->Result<f64,&'static str>{
 let mut e=Vec::new();
 for (x,y) in a.iter().copied().zip(b.iter().copied()).chain(std::iter::once((ea,eb))){
  let(p,r)=product(x,y)?;if p!=0.{e=grow(e,p)}if r!=0.{e=grow(e,r)}
 }
 let s=e.iter().sum::<f64>();if !s.is_finite()||(!e.is_empty()&&s==0.){Err("unresolved Krylov expansion")}else{Ok(s)}
}
fn dot(a:&[f64],b:&[f64])->Result<f64,&'static str>{dot_extra(a,b,0.,0.)}
fn norm(a:&[f64])->f64{a.iter().fold(0f64,|s,&x|s.hypot(x))}
fn maxabs(a:&[f64])->f64{a.iter().fold(0f64,|s,&x|s.max(x.abs()))}
fn pow2(x:f64)->f64{if x==0.{1.}else{f64::from_bits(x.to_bits()&0x7ff0000000000000)}}
fn matvec(a:&Matrix,v:&[f64])->Result<Vec<f64>,&'static str>{a.iter().map(|r|dot(r,v)).collect()}
fn orth(q:&Matrix)->Result<f64,&'static str>{
 let mut v=Vec::new();for(i,r)in q.iter().enumerate(){for(j,s)in q.iter().enumerate(){v.push(dot(r,s)?-if i==j{1.}else{0.});}}Ok(norm(&v))
}
fn transpose(q:&Matrix)->Matrix{(0..q[0].len()).map(|i|q.iter().map(|r|r[i]).collect()).collect()}
#[derive(Debug)]pub struct Lanczos{pub scale:f64,pub basis_dimension:usize,pub basis:Matrix,pub projected:Matrix,pub betas:Vec<f64>,pub terminal_beta:f64,pub breakdown_threshold:f64,pub stop_reason:&'static str,pub basis_orthogonality:f64,pub projected_asymmetry:f64,pub tridiagonal_defect:f64,pub values:Vec<f64>,pub values_scaled:Vec<f64>,pub ritz_vectors:Matrix,pub ritz_orthogonality:f64,pub ritz_vector_norms:Vec<f64>,pub residual_norms_scaled:Vec<f64>,pub spectral_neighborhood_scaled:Vec<f64>}
pub fn symmetric_lanczos(a:&Matrix,start:&[f64],k:usize)->Result<Lanczos,&'static str>{
 let n=a.len();if n<1||n>32||k<1||k>8.min(n)||a.iter().any(|r|r.len()!=n||r.iter().any(|&x|!valid(x)))||start.len()!=n||start.iter().any(|&x|!valid(x)){return Err("bounded Lanczos dimensions")}
 if (0..n).any(|i|(0..n).any(|j|a[i][j]!=a[j][i])){return Err("stored symmetric matrix required")}
 let scale=pow2(a.iter().fold(0f64,|s,r|s.max(maxabs(r))));let s0=maxabs(start);if s0==0.{return Err("nonzero start required")}let sc=pow2(s0);
 let s:Matrix=a.iter().map(|r|r.iter().map(|x|x/scale).collect()).collect();let v:Vec<_>=start.iter().map(|x|x/sc).collect();
 if (0..n).any(|i|(0..n).any(|j|a[i][j]!=0.&&s[i][j].abs()<1e-100))||start.iter().zip(&v).any(|(&x,&y)|x!=0.&&y.abs()<1e-100){return Err("unresolved scale")}
 let vn=norm(&v);let mut q:Matrix=vec![v.iter().map(|x|x/vn).collect()];let mut aq=Vec::new();let mut betas=Vec::new();let mut beta=0.;let mut threshold=0.;let mut stop="iteration-limit";
 for j in 0..k{
  let aqi=matvec(&s,&q[j])?;let mut w=aqi.clone();
  for _ in 0..2{for qi in &q{let c=dot(qi,&w)?;for(i,x)in w.iter_mut().enumerate(){*x=dot_extra(&[*x],&[1.],-c,qi[i])?;}}}
  beta=norm(&w);threshold=64.*n as f64*EPS*norm(&aqi).max(1.);aq.push(aqi);
  if !beta.is_finite(){return Err("nonfinite Krylov residual")}
  if beta==0.{stop="computed-zero-residual";break}if beta<=threshold{stop="near-breakdown";break}if j+1==k{break}
  betas.push(beta);q.push(w.iter().map(|x|x/beta).collect());
 }
 let m=q.len();let mut h=vec![vec![0.;m];m];let mut asym=0f64;let mut defect=0f64;
 for i in 0..m{for j in i..m{let x=dot(&q[i],&aq[j])?;let y=dot(&q[j],&aq[i])?;asym=asym.max((x-y).abs());h[i][j]=x;h[j][i]=x;if j>i+1{defect=defect.max(x.abs());}}}
 let oo=orth(&q)?;let tol=128.*n as f64*m as f64*EPS;if !oo.is_finite()||oo>tol||asym>tol{return Err("unresolved Krylov basis")}
 let e=symmetric_eigen(&h)?;let ritz=e.values;let basis=transpose(&q);let y=transpose(&e.vectors);
 let qy:Matrix=y.iter().map(|r|basis.iter().map(|v|dot(v,r)).collect::<Result<Vec<_>,_>>()).collect::<Result<_,_>>()?;
 let ro=orth(&qy)?;if !ro.is_finite()||ro>tol{return Err("unresolved Ritz vectors")}
 let mut residual=Vec::new();for (j,v) in qy.iter().enumerate(){let z=s.iter().enumerate().map(|(i,r)|dot_extra(r,v,-ritz[j],v[i])).collect::<Result<Vec<_>,_>>()?;residual.push(norm(&z));}
 let rn:Vec<_>=qy.iter().map(|v|norm(v)).collect();let values:Vec<_>=ritz.iter().map(|x|x*scale).collect();let near:Vec<_>=residual.iter().zip(&rn).map(|(x,y)|x/y).collect();
 if values.iter().zip(&ritz).any(|(&x,&r)|!x.is_finite()||(r!=0.&&x.abs()<f64::MIN_POSITIVE))||near.iter().any(|x|!x.is_finite()){return Err("unresolved physical Ritz value")}
 Ok(Lanczos{scale,basis_dimension:m,basis,projected:h,betas,terminal_beta:beta,breakdown_threshold:threshold,stop_reason:stop,basis_orthogonality:oo,projected_asymmetry:asym,tridiagonal_defect:defect,values,values_scaled:ritz,ritz_vectors:transpose(&qy),ritz_orthogonality:ro,ritz_vector_norms:rn,residual_norms_scaled:residual,spectral_neighborhood_scaled:near})
}
#[cfg(test)]
mod tests {
 use super::*;
 fn nums(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn mat(v:Vec<f64>,n:usize)->Matrix{v.chunks(n).map(|r|r.to_vec()).collect()}
 fn near(x:f64,y:f64){assert!((x-y).abs()<=1e-11*x.abs().max(y.abs()).max(1.),"{} vs {}",x,y)}
 #[test]fn fixtures(){
  for l in include_str!("../tests/fixtures/lanczos-exponential.tsv").lines(){
   let v:Vec<_>=l.split('|').collect();let n:usize=v[1].parse().unwrap();
   if v[0]=="E"{
    let a:Vec<i64>=v[5].split(',').map(|s|s.parse().unwrap()).collect();let a:Vec<Vec<_>>=a.chunks(n).map(|r|r.to_vec()).collect();
    let r=matrix_exp_taylor(&a,v[2].parse().unwrap(),v[3].parse().unwrap(),v[4].parse().unwrap()).unwrap();
    assert_eq!(r.argument_norm_infinity,v[6]);assert_eq!(r.tail_bound,v[7]);assert_eq!(r.matrix.iter().flat_map(|r|r.iter().cloned()).collect::<Vec<_>>().join(","),v[8]);continue
   }
   let a=mat(nums(v[3]),n);let g=symmetric_lanczos(&a,&nums(v[4]),v[2].parse().unwrap()).unwrap();let e=nums(v[6]);let m=g.basis_dimension;let s:Matrix=a.iter().map(|r|r.iter().map(|x|x/g.scale).collect()).collect();
   assert_eq!(g.scale,v[5].parse::<f64>().unwrap());assert!(m<=v[2].parse().unwrap());assert!(g.basis_orthogonality<1e-11&&g.ritz_orthogonality<1e-11&&g.projected_asymmetry<1e-11);
   for j in 0..m{
    let q:Vec<_>=g.ritz_vectors.iter().map(|r|r[j]).collect();let theta=g.values_scaled[j];
    let res=norm(&s.iter().enumerate().map(|(i,r)|r.iter().zip(&q).map(|(x,y)|x*y).sum::<f64>()-theta*q[i]).collect::<Vec<_>>());near(res,g.residual_norms_scaled[j]);
    assert!(e.iter().map(|x|(theta-x).abs()).fold(f64::INFINITY,f64::min)<=g.spectral_neighborhood_scaled[j]+1e-11);
    for i in 0..m{let qi:Vec<_>=g.basis.iter().map(|r|r[i]).collect();let qj:Vec<_>=g.basis.iter().map(|r|r[j]).collect();
     near(g.projected[i][j],qi.iter().zip(&s).map(|(x,r)|x*r.iter().zip(&qj).map(|(a,b)|a*b).sum::<f64>()).sum());
    }
   }
   if m==n{for (&x,&y) in g.values_scaled.iter().zip(&e){near(x,y)}}
  }
 }
 #[test]fn guards(){
  let b=1.+2.*f64::EPSILON;let r=symmetric_lanczos(&vec![vec![1.,b],vec![b,b*b]],&[b,-1.],2).unwrap();
  assert_eq!(r.stop_reason,"near-breakdown");assert!((r.residual_norms_scaled[0]/2.693852775507012e-17-1.).abs()<1e-12);
  assert_eq!(symmetric_lanczos(&vec![vec![1.,1e-100],vec![1e-100,1.]],&[1.,0.],2).unwrap().residual_norms_scaled[0],1e-100);
  assert_eq!(symmetric_lanczos(&vec![vec![1.,1e-100],vec![1e-100,1.]],&[1.,1e-100],2).unwrap_err(),"unresolved tiny Krylov product");
  assert_eq!(symmetric_lanczos(&vec![vec![2.,0.],vec![0.,3.]],&[1.,0.],2).unwrap().stop_reason,"computed-zero-residual");
  assert!(matrix_exp_taylor(&[vec![1]],1,1,3).is_err());assert!(matrix_exp_taylor(&[vec![1]],1,3,3).is_err());assert!(matrix_exp_taylor(&[vec![1]],0,2,13).is_err());assert!(matrix_exp_taylor(&[vec![i64::MIN]],0,2,1).is_err());
  assert!(symmetric_lanczos(&vec![vec![1.,2.],vec![3.,1.]],&[1.,0.],2).is_err());assert!(symmetric_lanczos(&vec![vec![1.]],&[0.],1).is_err());
 }
}
