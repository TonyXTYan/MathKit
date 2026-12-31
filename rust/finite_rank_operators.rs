//! Exact finite-rank integral operators in shifted Legendre L2[0,1] coordinates.
const D:i128=45045;const D2:i128=D*D;const D3:i128=D2*D;
pub type Rational=(i128,i128);
#[derive(Debug,Clone)]
pub struct OperatorResult{
 pub dimension:usize,pub retained:usize,pub weights:Vec<Rational>,pub input_norm_squared:Rational,pub test_norm_squared:Rational,
 pub action:Vec<Rational>,pub adjoint_action:Vec<Rational>,pub retained_action:Vec<Rational>,pub residual_action:Vec<Rational>,
 pub pairing:Rational,pub adjoint_pairing:Rational,pub self_adjoint:bool,pub self_adjoint_mismatch:Option<(usize,usize)>,pub retained_self_adjoint:bool,
 pub hilbert_schmidt_squared:Rational,pub retained_hilbert_schmidt_squared:Rational,pub residual_hilbert_schmidt_squared:Rational,
 pub action_norm_squared:Rational,pub residual_action_norm_squared:Rational,pub action_bound_squared:Rational,pub residual_bound_squared:Rational,
 pub action_bound_slack:Rational,pub residual_bound_slack:Rational,pub row_cauchy_slacks:Vec<Rational>,pub residual_row_cauchy_slacks:Vec<Rational>,
 pub truncation_residual_hilbert_schmidt_squared:Vec<Rational>,pub certificate_valid:bool
}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{let t=a%b;a=b;b=t}a}
fn q(a:i128,b:i128)->Rational{let g=gcd(a,b);(a/g,b/g)}
fn vec(v:&[i64],n:usize)->Result<Vec<i128>,&'static str>{
 if v.len()!=n||v.iter().any(|x|!(-1000..=1000).contains(x)){return Err("bounded matching vector")}
 Ok(v.iter().map(|x|*x as i128).collect())
}
fn apply(C:&[Vec<i128>],f:&[i128],w:&[i128])->Vec<i128>{C.iter().map(|r|r.iter().zip(f).zip(w).map(|((c,x),y)|c*x*y).sum()).collect()}
fn norm(v:&[i128],w:&[i128])->i128{v.iter().zip(w).map(|(x,y)|x*x*y).sum()}
fn inner(a:&[i128],b:&[i128],w:&[i128])->i128{a.iter().zip(b).zip(w).map(|((x,y),z)|x*y*z).sum()}
fn hs(C:&[Vec<i128>],w:&[i128])->i128{C.iter().enumerate().map(|(i,r)|r.iter().enumerate().map(|(j,c)|w[i]*w[j]*c*c).sum::<i128>()).sum()}
fn mismatch(C:&[Vec<i128>])->Option<(usize,usize)>{for i in 0..C.len(){for j in i+1..C.len(){if C[i][j]!=C[j][i]{return Some((i,j))}}}None}
fn truncate(C:&[Vec<i128>],m:usize)->Vec<Vec<i128>>{C.iter().enumerate().map(|(i,r)|r.iter().enumerate().map(|(j,c)|if i<m&&j<m{*c}else{0}).collect()).collect()}
fn subtract(A:&[Vec<i128>],B:&[Vec<i128>])->Vec<Vec<i128>>{A.iter().zip(B).map(|(a,b)|a.iter().zip(b).map(|(x,y)|x-y).collect()).collect()}
fn row_checks(C:&[Vec<i128>],f:&[i128],w:&[i128],a:&[i128],nf:i128)->Result<Vec<i128>,&'static str>{
 let mut rows=Vec::new();
 for(i,r)in C.iter().enumerate(){let mut cross=0;for j in 0..r.len(){for k in j+1..r.len(){let z=r[j]*f[k]-r[k]*f[j];cross+=w[j]*w[k]*z*z}}
 let slack=norm(r,w)*nf-a[i]*a[i];if slack<0||slack!=cross{return Err("Cauchy certificate failure")}rows.push(cross)}
 Ok(rows)
}
pub fn finite_rank_operator(c:&[Vec<i64>],f:&[i64],g:&[i64],retained:usize)->Result<OperatorResult,&'static str>{
 let n=c.len();if !(1..=8).contains(&n)||retained>n{return Err("bounded shape or retention")}
 let a=c.iter().map(|r|vec(r,n)).collect::<Result<Vec<_>,_>>()?;let f=vec(f,n)?;let g=vec(g,n)?;
 let w:Vec<_>=(0..n).map(|i|D/(2*i+1) as i128).collect();let b:Vec<Vec<_>>=(0..n).map(|i|a.iter().map(|r|r[i]).collect()).collect();
 let t=truncate(&a,retained);let r=subtract(&a,&t);
 let(af,ag,tf,rf)=(apply(&a,&f,&w),apply(&b,&g,&w),apply(&t,&f,&w),apply(&r,&f,&w));let(nf,ng)=(norm(&f,&w),norm(&g,&w));
 let(lhs,rhs)=(inner(&g,&af,&w),inner(&ag,&f,&w));let(ha,ht,hr)=(hs(&a,&w),hs(&t,&w),hs(&r,&w));let(na,nr)=(norm(&af,&w),norm(&rf,&w));
 let rows=row_checks(&a,&f,&w,&af,nf)?;let rrows=row_checks(&r,&f,&w,&rf,nf)?;let(sa,sr)=(ha*nf-na,hr*nf-nr);
 let truncation:Vec<_>=(0..=n).map(|m|hs(&subtract(&a,&truncate(&a,m)),&w)).collect();
 if lhs!=rhs||ha!=ht+hr||af.iter().zip(&tf).zip(&rf).any(|((v,x),y)|*v!=x+y)||sa!=inner(&rows,&vec![1;n],&w)||sr!=inner(&rrows,&vec![1;n],&w)||truncation.windows(2).any(|x|x[1]>x[0])||truncation[n]!=0{return Err("operator certificate failure")}
 let diff=mismatch(&a);let tdiff=mismatch(&t);
 let qs=|v:Vec<i128>,d:i128|v.into_iter().map(|x|q(x,d)).collect();
 Ok(OperatorResult{dimension:n,retained,weights:qs(w,D),input_norm_squared:q(nf,D),test_norm_squared:q(ng,D),action:qs(af,D),adjoint_action:qs(ag,D),retained_action:qs(tf,D),residual_action:qs(rf,D),
 pairing:q(lhs,D2),adjoint_pairing:q(rhs,D2),self_adjoint:diff.is_none(),self_adjoint_mismatch:diff,retained_self_adjoint:tdiff.is_none(),hilbert_schmidt_squared:q(ha,D2),
 retained_hilbert_schmidt_squared:q(ht,D2),residual_hilbert_schmidt_squared:q(hr,D2),action_norm_squared:q(na,D3),residual_action_norm_squared:q(nr,D3),
 action_bound_squared:q(ha*nf,D3),residual_bound_squared:q(hr*nf,D3),action_bound_slack:q(sa,D3),residual_bound_slack:q(sr,D3),row_cauchy_slacks:qs(rows,D2),
 residual_row_cauchy_slacks:qs(rrows,D2),truncation_residual_hilbert_schmidt_squared:qs(truncation,D2),certificate_valid:true})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn rat(s:&str)->Rational{let mut i=s.split('/');(i.next().unwrap().parse().unwrap(),i.next().unwrap().parse().unwrap())}
 fn rats(s:&str)->Vec<Rational>{s.split(',').map(rat).collect()}
 #[test]fn exact_fixtures(){
 for file in [include_str!("../tests/finite-rank-operators-1.txt"),include_str!("../tests/finite-rank-operators-2.txt"),include_str!("../tests/finite-rank-operators-3.txt")].iter(){for line in file.lines(){
  let fs:Vec<_>=line.split('|').collect();let n=fs[0].parse::<usize>().unwrap();let m=fs[1].parse().unwrap();let a=ints(fs[2]);let c:Vec<_>=a.chunks(n).map(|r|r.to_vec()).collect();let r=finite_rank_operator(&c,&ints(fs[3]),&ints(fs[4]),m).unwrap();let e=&fs[5..];
  for(j,v)in [(0,r.weights),(3,r.action),(4,r.adjoint_action),(5,r.retained_action),(6,r.residual_action),(20,r.row_cauchy_slacks),(21,r.residual_row_cauchy_slacks),(22,r.truncation_residual_hilbert_schmidt_squared)].iter(){assert_eq!(*v,rats(e[*j]))}
  for(j,v)in [(1,r.input_norm_squared),(2,r.test_norm_squared),(7,r.pairing),(8,r.adjoint_pairing),(11,r.hilbert_schmidt_squared),(12,r.retained_hilbert_schmidt_squared),(13,r.residual_hilbert_schmidt_squared),(14,r.action_norm_squared),(15,r.residual_action_norm_squared),(16,r.action_bound_squared),(17,r.residual_bound_squared),(18,r.action_bound_slack),(19,r.residual_bound_slack)].iter(){assert_eq!(*v,rat(e[*j]))}
  let d=if e[9]=="-"{None}else{let v=ints(e[9]);Some((v[0] as usize,v[1] as usize))};assert_eq!(r.self_adjoint_mismatch,d);assert_eq!(r.self_adjoint,d.is_none());assert_eq!(r.retained_self_adjoint,e[10]=="-");assert_eq!(r.dimension,n);assert_eq!(r.retained,m);assert!(r.certificate_valid);
 }}}
 #[test]fn guarded_extreme(){assert!(finite_rank_operator(&[],&[],&[],0).is_err());assert!(finite_rank_operator(&[vec![1,2]],&[1],&[1],0).is_err());assert!(finite_rank_operator(&[vec![i64::MIN]],&[1],&[1],0).is_err());assert!(finite_rank_operator(&[vec![1]],&[1,2],&[1],0).is_err());assert!(finite_rank_operator(&[vec![1]],&[1],&[1],2).is_err());let r=finite_rank_operator(&vec![vec![1000;8];8],&[1000;8],&[1000;8],8).unwrap();assert_eq!(r.action_bound_slack,(0,1));assert_eq!(r.residual_bound_squared,(0,1));}
}
