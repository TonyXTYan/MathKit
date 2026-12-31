//! Bounded Gaussian-integer complex Schmidt certificates.
type Z=[f64;2];type I=[i64;2];type R<T>=Result<T,&'static str>;
fn add(a:Z,b:Z)->Z{[a[0]+b[0],a[1]+b[1]]}fn sub(a:Z,b:Z)->Z{[a[0]-b[0],a[1]-b[1]]}
fn mul(a:Z,b:Z)->Z{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}fn conj(a:Z)->Z{[a[0],-a[1]]}fn scale(a:Z,s:f64)->Z{[a[0]*s,a[1]*s]}
fn abs2(a:Z)->f64{a[0]*a[0]+a[1]*a[1]}fn norm2(a:&[Z])->f64{a.iter().map(|&x|abs2(x)).sum()}
fn sum(a:impl Iterator<Item=Z>)->Z{a.fold([0.,0.],add)}
fn unit(v:[Z;2])->[Z;2]{let d=1./norm2(&v).sqrt();[scale(v[0],d),scale(v[1],d)]}
fn gauge(v:[Z;2],k:usize)->[Z;2]{let z=v[k];let d=abs2(z).sqrt();let mut u=[scale(mul(v[0],conj(z)),1./d),scale(mul(v[1],conj(z)),1./d)];u[k]=[d,0.];u}
fn gram(a:&[Vec<Z>])->Vec<Vec<I>>{a.iter().map(|r|a.iter().map(|s|{let z=sum(r.iter().zip(s).map(|(&x,&y)|mul(x,conj(y))));[z[0] as i64,z[1] as i64]}).collect()).collect()}
fn gcd(mut a:i64,mut b:i64)->i64{while b!=0{let t=a%b;a=b;b=t}a}
#[derive(Debug)]pub struct Schmidt{
 pub gram_a:Vec<Vec<I>>,pub gram_b:Vec<Vec<I>>,pub norm_squared:i64,pub determinant_numerator:i64,pub minor_square_sum:i64,pub discriminant:i64,pub rank:usize,pub repeated_spectrum:bool,pub purity:String,pub probabilities:[f64;2],pub coefficients:[f64;2],pub left:[[Z;2];2],pub right:[Option<Vec<Z>>;2],pub rank_one:Vec<Vec<Z>>,pub reconstructed:Vec<Vec<Z>>,pub rank_one_residual_squared:f64,pub tail_norm_squared:f64,pub full_residual_squared:f64,pub left_orthogonality_squared:f64,pub right_orthogonality_squared:f64,pub norm_error:f64,pub entropy_nats:f64,pub certificate_valid:bool
}
pub fn complex_schmidt(input:&[Vec<I>])->R<Schmidt>{
 if input.len()!=2||!(1..=8).contains(&input[0].len())||input.iter().any(|r|r.len()!=input[0].len()||r.iter().any(|z|z.iter().any(|x|!(-16..=16).contains(x)))){return Err("Gaussian integer 2xN state")}
 let n=input[0].len();let a0:Vec<Vec<Z>>=input.iter().map(|r|r.iter().map(|z|[z[0] as f64,z[1] as f64]).collect()).collect();
 let g=gram(&a0);let b=gram(&(0..n).map(|j|vec![a0[0][j],a0[1][j]]).collect::<Vec<_>>());
 let a=g[0][0][0];let d=g[1][1][0];let z=[g[0][1][0] as f64,g[0][1][1] as f64];let t=a+d;if t==0{return Err("zero state")}
 let det=a*d-abs2(z) as i64;let disc=(a-d)*(a-d)+4*abs2(z) as i64;let mut minor=0;
 for j in 0..n{for k in j+1..n{minor+=abs2(sub(mul(a0[0][j],a0[1][k]),mul(a0[0][k],a0[1][j]))) as i64}}
 if det<0||minor!=det||(0..n).map(|i|b[i][i][0]).sum::<i64>()!=t{return Err("exact Gram certificate")}
 let rank=if det==0{1}else{2};let repeat=disc==0;let delta=(disc as f64).sqrt();let big=(t as f64+delta)/2.;let small=det as f64/big;
 let prob=[big/t as f64,small/t as f64];let coeff=[prob[0].sqrt(),prob[1].sqrt()];
 let u=if repeat{[[1.,0.],[0.,0.]]}else if a>=d{unit([[delta+(a-d) as f64,0.],scale(conj(z),2.)])}else{unit([scale(z,2.),[delta+(d-a) as f64,0.]])};
 let u0=gauge(u,if a>=d{0}else{1});let u1=gauge([scale(conj(u0[1]),-1.),conj(u0[0])],if repeat{1}else if a<=d{0}else{1});
 let left=[u0,u1];let rv=|k:usize|->Option<Vec<Z>>{if k>=rank{None}else{let u=left[k];let s=1./(if k==0{big}else{small}).sqrt();Some((0..n).map(|j|scale(add(mul(conj(u[0]),a0[0][j]),mul(conj(u[1]),a0[1][j])),s)).collect())}};
 let right=[rv(0),rv(1)];let normal:Vec<Vec<Z>>=a0.iter().map(|r|r.iter().map(|&x|scale(x,1./(t as f64).sqrt())).collect()).collect();
 let term=|k:usize|->Vec<Vec<Z>>{left[k].iter().map(|&x|match &right[k]{None=>vec![[0.,0.];n],Some(v)=>v.iter().map(|&y|scale(mul(x,y),coeff[k])).collect()}).collect()};
 let rank_one=term(0);let second=term(1);let reconstructed=rank_one.iter().zip(&second).map(|(r,s)|r.iter().zip(s).map(|(&x,&y)|add(x,y)).collect()).collect::<Vec<Vec<Z>>>();
 let err=|x:&[Vec<Z>],y:&[Vec<Z>]|x.iter().zip(y).map(|(r,s)|r.iter().zip(s).map(|(&a,&b)|abs2(sub(a,b))).sum::<f64>()).sum::<f64>();
 let full=err(&normal,&reconstructed);let re=err(&normal,&rank_one);let lo=abs2(sum(left[0].iter().zip(&left[1]).map(|(&x,&y)|mul(conj(x),y))));
 let ro=if rank==2{abs2(sum(right[0].as_ref().unwrap().iter().zip(right[1].as_ref().unwrap()).map(|(&x,&y)|mul(conj(x),y))))}else{0.};
 let mut ne=0f64;for v in &left{ne=ne.max((norm2(v)-1.).abs())}for v in right.iter().flatten(){ne=ne.max((norm2(v)-1.).abs())}
 if full>1e-24||(re-prob[1]).abs()>1e-12||lo>1e-24||ro>1e-24||ne>1e-12{return Err("numerical Schmidt certificate unresolved")}
 let p=t*t-2*det;let q=t*t;let h=gcd(p,q);let purity=if q/h==1{(p/h).to_string()}else{format!("{}/{}",p/h,q/h)};
 let entropy=-prob.iter().filter(|&&x|x>0.).map(|&x|x*x.ln()).sum::<f64>();
 Ok(Schmidt{gram_a:g,gram_b:b,norm_squared:t,determinant_numerator:det,minor_square_sum:minor,discriminant:disc,rank,repeated_spectrum:repeat,purity,probabilities:prob,coefficients:coeff,left,right,rank_one,reconstructed,rank_one_residual_squared:re,tail_norm_squared:prob[1],full_residual_squared:full,left_orthogonality_squared:lo,right_orthogonality_squared:ro,norm_error:ne,entropy_nats:entropy,certificate_valid:true})
}
#[cfg(test)]mod tests{use super::*;#[test]fn bell(){let x=complex_schmidt(&[vec![[1,0],[0,0]],vec![[0,0],[0,1]]]).unwrap();assert_eq!(x.purity,"1/2");assert!(x.repeated_spectrum);assert_eq!(x.probabilities,[0.5,0.5]);assert!(x.full_residual_squared<1e-24);}}
