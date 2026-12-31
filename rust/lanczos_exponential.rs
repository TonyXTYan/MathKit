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
