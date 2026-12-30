//! Exact bounded bivariate F_p and irreducible quadratic quotient reference.
type I=i64;
type Err=String;
const CAP:usize=12;const N:usize=91;const MAX_BASIS:usize=8;
const PRIMES:[I;11]=[2,3,5,7,11,13,17,19,23,29,31];
type Poly=[I;N];
pub type Terms=Vec<[I;3]>;
fn prime(p:I)->Result<I,Err>{if PRIMES.contains(&p){Ok(p)}else{Err("supported prime".into())}}
fn modulo(x:I,p:I)->I{x.rem_euclid(p)}
fn idx(x:usize,y:usize)->Result<usize,Err>{let d=x+y;if d>CAP{Err("resource cap: total degree".into())}else{Ok(d*(d+1)/2+x)}}
fn mono(i:usize)->(usize,usize){for d in 0..=CAP{let start=d*(d+1)/2;if i<start+d+1{let x=i-start;return(x,d-x)}}unreachable!()}
fn inv(a:I,p:I)->Result<I,Err>{let x=modulo(a,p);for i in 1..p{if modulo(x*i,p)==1{return Ok(i)}}Err("noninvertible coefficient".into())}
fn parse(a:&[[I;3]],p:I)->Result<Poly,Err>{
 if a.len()>32{return Err("shape".into())}let mut r=[0;N];
 for &[x,y,c] in a{if x<0||y<0||x>6||y>6||x+y>6||c<1-p||c>p-1{return Err("bounded input term".into())}
 let j=idx(x as usize,y as usize)?;r[j]=modulo(r[j]+c,p);}
 Ok(r)
}
fn terms(a:&Poly)->Terms{(0..N).rev().filter_map(|i|if a[i]!=0{let(x,y)=mono(i);Some([x as I,y as I,a[i]])}else{None}).collect()}
fn lead(a:&Poly)->Option<usize>{(0..N).rev().find(|&i|a[i]!=0)}
fn add_shift(a:&mut Poly,b:&Poly,x:usize,y:usize,c:I,p:I)->Result<(),Err>{
 for(i,&z)in b.iter().enumerate(){if z!=0{let(u,v)=mono(i);let j=idx(x+u,y+v)?;a[j]=modulo(a[j]+c*z,p);}}Ok(())
}
fn scale(a:&Poly,c:I,p:I)->Poly{std::array::from_fn(|i|modulo(a[i]*c,p))}
struct Division{q:Vec<Poly>,r:Poly,steps:usize}
fn divide(f:&Poly,basis:&[Poly],p:I)->Result<Division,Err>{
 if basis.iter().any(|g|lead(g).is_none()){return Err("zero divisor polynomial".into())}
 let mut h=*f;let mut r=[0;N];let mut q=vec![[0;N];basis.len()];let mut steps=0;
 while let Some(k)=lead(&h){
  let(x,y)=mono(k);let c=h[k];let mut used=false;
  for(j,g)in basis.iter().enumerate(){let l=lead(g).unwrap();let(u,v)=mono(l);
   if u<=x&&v<=y{let s=modulo(c*inv(g[l],p)?,p);let i=idx(x-u,y-v)?;q[j][i]=modulo(q[j][i]+s,p);add_shift(&mut h,g,x-u,y-v,-s,p)?;used=true;break;}
  }
  if !used{r[k]=c;h[k]=0;}steps+=1;
  if lead(&h).map_or(false,|j|j>=k)||steps>N{return Err("leading decrease certificate".into())}
 }
 let mut check=r;for(j,qj)in q.iter().enumerate(){for(i,&c)in qj.iter().enumerate(){if c!=0{let(x,y)=mono(i);add_shift(&mut check,&basis[j],x,y,c,p)?;}}}
 if check!=*f||terms(&r).iter().any(|&[x,y,_]|basis.iter().any(|g|{let(u,v)=mono(lead(g).unwrap());u<=x as usize&&v<=y as usize})){return Err("division certificate".into())}
 Ok(Division{q,r,steps})
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct DivisionResult{pub quotients:Vec<Terms>,pub remainder:Terms,pub steps:usize}
fn div_result(d:&Division)->DivisionResult{DivisionResult{quotients:d.q.iter().map(terms).collect(),remainder:terms(&d.r),steps:d.steps}}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct PolynomialDivision{pub normalized_dividend:Terms,pub normalized_divisors:Vec<Terms>,pub division:DivisionResult}
pub fn polynomial_division(characteristic:I,dividend:&[[I;3]],divisors:&[Terms])->Result<PolynomialDivision,Err>{
 let p=prime(characteristic)?;if !(1..=6).contains(&divisors.len()){return Err("shape".into())}
 let f=parse(dividend,p)?;let g:Vec<_>=divisors.iter().map(|a|parse(a,p)).collect::<Result<_,_>>()?;let d=divide(&f,&g,p)?;
 Ok(PolynomialDivision{normalized_dividend:terms(&f),normalized_divisors:g.iter().map(terms).collect(),division:div_result(&d)})
}
fn s_poly(a:&Poly,b:&Poly,p:I)->Result<Poly,Err>{
 let la=lead(a).unwrap();let lb=lead(b).unwrap();let(x,y)=mono(la);let(u,v)=mono(lb);let xx=x.max(u);let yy=y.max(v);idx(xx,yy)?;
 let mut s=[0;N];add_shift(&mut s,a,xx-x,yy-y,inv(a[la],p)?,p)?;add_shift(&mut s,b,xx-u,yy-v,-inv(b[lb],p)?,p)?;Ok(s)
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct PairCertificate{pub pair:[usize;2],pub s_polynomial:Terms,pub division:DivisionResult}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Construction{pub certificate:PairCertificate,pub scale_factor:I,pub added_index:usize}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct BuchbergerCertificate{pub normalized_generators:Vec<Terms>,pub initial_scales:Vec<I>,pub basis:Vec<Terms>,pub construction:Vec<Construction>,pub pairs:Vec<PairCertificate>,pub normalized_target:Terms,pub target_division:DivisionResult,pub member:bool}
pub fn buchberger_certificate(characteristic:I,generators:&[Terms],target:&[[I;3]])->Result<BuchbergerCertificate,Err>{
 let p=prime(characteristic)?;if !(1..=4).contains(&generators.len()){return Err("shape".into())}
 let f=parse(target,p)?;let initial:Vec<_>=generators.iter().map(|a|parse(a,p)).collect::<Result<_,_>>()?;
 if initial.iter().any(|a|lead(a).is_none()){return Err("zero generator polynomial".into())}
 let initial_scales:Vec<_>=initial.iter().map(|a|inv(a[lead(a).unwrap()],p)).collect::<Result<_,_>>()?;
 let mut basis:Vec<_>=initial.iter().zip(&initial_scales).map(|(a,&c)|scale(a,c,p)).collect();
 let mut queue=Vec::new();let mut construction=Vec::new();for j in 0..basis.len(){for i in 0..j{queue.push((i,j));}}
 let mut next=0;while next<queue.len(){let(i,j)=queue[next];next+=1;let s=s_poly(&basis[i],&basis[j],p)?;let d=divide(&s,&basis,p)?;
  if let Some(l)=lead(&d.r){if basis.len()>=MAX_BASIS{return Err("resource cap: basis size".into())}
   let factor=inv(d.r[l],p)?;let added_index=basis.len();
   construction.push(Construction{certificate:PairCertificate{pair:[i,j],s_polynomial:terms(&s),division:div_result(&d)},scale_factor:factor,added_index});
   basis.push(scale(&d.r,factor,p));for a in 0..added_index{queue.push((a,added_index));}
  }
 }
 let mut pairs=Vec::new();for j in 0..basis.len(){for i in 0..j{let s=s_poly(&basis[i],&basis[j],p)?;let d=divide(&s,&basis,p)?;
  if lead(&d.r).is_some(){return Err("Buchberger certificate".into())}
  pairs.push(PairCertificate{pair:[i,j],s_polynomial:terms(&s),division:div_result(&d)});}}
 let d=divide(&f,&basis,p)?;Ok(BuchbergerCertificate{normalized_generators:initial.iter().map(terms).collect(),initial_scales,basis:basis.iter().map(terms).collect(),construction,pairs,normalized_target:terms(&f),target_division:div_result(&d),member:lead(&d.r).is_none()})
}
type Elem=[I;2];
fn read(a:&[I],p:I)->Result<Elem,Err>{if a.len()!=2||a.iter().any(|&x|x<1-p||x>p-1){Err("bounded field element".into())}else{Ok([modulo(a[0],p),modulo(a[1],p)])}}
fn mul(a:Elem,b:Elem,v:I,u:I,p:I)->Elem{[modulo(a[0]*b[0]-v*a[1]*b[1],p),modulo(a[0]*b[1]+a[1]*b[0]-u*a[1]*b[1],p)]}
fn conjugate(a:Elem,u:I,p:I)->Elem{[modulo(a[0]-u*a[1],p),modulo(-a[1],p)]}
fn norm(a:Elem,v:I,u:I,p:I)->I{modulo(a[0]*a[0]-u*a[0]*a[1]+v*a[1]*a[1],p)}
fn trace(a:Elem,u:I,p:I)->I{modulo(2*a[0]-u*a[1],p)}
fn power(mut a:Elem,mut k:I,v:I,u:I,p:I)->Elem{let mut r=[1,0];while k!=0{if k%2!=0{r=mul(r,a,v,u,p)}a=mul(a,a,v,u,p);k/=2;}r}
fn inverse(a:Elem,v:I,u:I,p:I)->Result<Option<Elem>,Err>{if a==[0,0]{return Ok(None)}let z=inv(norm(a,v,u,p),p)?;let r=conjugate(a,u,p).map(|w|modulo(z*w,p));if mul(a,r,v,u,p)!=[1,0]{return Err("field inverse certificate".into())}Ok(Some(r))}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct QuadraticExtension{pub modulus:[I;3],pub left:Elem,pub right:Elem,pub sum:Elem,pub product:Elem,pub left_conjugate:Elem,pub right_conjugate:Elem,pub left_frobenius:Elem,pub right_frobenius:Elem,pub traces:[I;2],pub norms:[I;3],pub left_inverse:Option<Elem>,pub right_inverse:Option<Elem>}
pub fn quadratic_extension(characteristic:I,modulus:&[I],left:&[I],right:&[I])->Result<QuadraticExtension,Err>{
 let p=prime(characteristic)?;let[v,u]=read(modulus,p)?;let a=read(left,p)?;let b=read(right,p)?;
 if (0..p).any(|x|modulo(x*x+u*x+v,p)==0){return Err("reducible quadratic".into())}
 let product=mul(a,b,v,u,p);let ca=conjugate(a,u,p);let cb=conjugate(b,u,p);let fa=power(a,p,v,u,p);let fb=power(b,p,v,u,p);
 let na=norm(a,v,u,p);let nb=norm(b,v,u,p);let np=norm(product,v,u,p);
 if ca!=fa||cb!=fb||np!=modulo(na*nb,p)||mul(a,ca,v,u,p)!=[na,0]||mul(b,cb,v,u,p)!=[nb,0]{return Err("quadratic field certificate".into())}
 Ok(QuadraticExtension{modulus:[v,u,1],left:a,right:b,sum:[modulo(a[0]+b[0],p),modulo(a[1]+b[1],p)],product,left_conjugate:ca,right_conjugate:cb,left_frobenius:fa,right_frobenius:fb,traces:[trace(a,u,p),trace(b,u,p)],norms:[na,nb,np],left_inverse:inverse(a,v,u,p)?,right_inverse:inverse(b,v,u,p)?})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn csv<T:ToString>(a:&[T])->String{a.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
 fn poly(a:&Terms)->String{if a.is_empty(){"-".into()}else{a.iter().map(|t|csv(t)).collect::<Vec<_>>().join(";")}}
 fn polys(a:&[Terms])->String{a.iter().map(poly).collect::<Vec<_>>().join("~")}
 fn ints(s:&str)->Vec<I>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn inp(s:&str)->Terms{if s=="-"{vec![]}else{s.split(';').map(|x|{let a=ints(x);[a[0],a[1],a[2]]}).collect()}}
 fn inps(s:&str)->Vec<Terms>{s.split('~').map(inp).collect()}
 fn pair(c:&PairCertificate)->String{[csv(&c.pair),poly(&c.s_polynomial),polys(&c.division.quotients),poly(&c.division.remainder),c.division.steps.to_string()].join(":")}
 fn construction(c:&[Construction])->String{if c.is_empty(){"!".into()}else{c.iter().map(|x|[pair(&x.certificate),x.scale_factor.to_string(),x.added_index.to_string()].join(":")).collect::<Vec<_>>().join("/")}}
 fn pairs(c:&[PairCertificate])->String{if c.is_empty(){"!".into()}else{c.iter().map(pair).collect::<Vec<_>>().join("/")}}
 fn opt(a:Option<Elem>)->String{a.map(|x|csv(&x)).unwrap_or("null".into())}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/finite-polynomial.txt").lines(){let f:Vec<_>=line.split('|').collect();let p=f[1].parse().unwrap();let(actual,expected)=match f[0]{
 "D"=>{let r=polynomial_division(p,&inp(f[2]),&inps(f[3])).unwrap();(vec![poly(&r.normalized_dividend),polys(&r.normalized_divisors),polys(&r.division.quotients),poly(&r.division.remainder),r.division.steps.to_string()],&f[4..])},
 "B"=>{let r=buchberger_certificate(p,&inps(f[2]),&inp(f[3])).unwrap();(vec![polys(&r.normalized_generators),csv(&r.initial_scales),polys(&r.basis),construction(&r.construction),pairs(&r.pairs),poly(&r.normalized_target),polys(&r.target_division.quotients),poly(&r.target_division.remainder),r.target_division.steps.to_string(),if r.member{"1".into()}else{"0".into()}],&f[4..])},
 "Q"=>{let r=quadratic_extension(p,&ints(f[2]),&ints(f[3]),&ints(f[4])).unwrap();(vec![csv(&r.modulus),csv(&r.left),csv(&r.right),csv(&r.sum),csv(&r.product),csv(&r.left_conjugate),csv(&r.right_conjugate),csv(&r.left_frobenius),csv(&r.right_frobenius),csv(&r.traces),csv(&r.norms),opt(r.left_inverse),opt(r.right_inverse)],&f[5..])},_=>panic!("fixture")};
 assert_eq!(actual,expected,"fixture {}",count);count+=1;}assert_eq!(count,120)}
 #[test]fn guards(){
 assert!(polynomial_division(4,&[],&[vec![[0,0,1]]]).is_err());assert!(polynomial_division(3,&[],&[vec![]]).is_err());
 assert!(polynomial_division(3,&[[I::MIN,0,1]],&[vec![[0,0,1]]]).is_err());assert!(polynomial_division(3,&[[6,1,1]],&[vec![[0,0,1]]]).is_err());
 let degree_cap=vec![vec![[3,1,1],[1,1,4],[4,1,2],[1,4,1],[4,0,2],[3,2,1]],vec![[1,4,2],[2,2,1],[1,0,2],[1,5,4],[2,4,3],[0,3,2]],vec![[6,0,4],[4,2,2],[1,5,2],[0,5,1],[0,2,1],[0,4,2]]];
 let basis_cap=vec![vec![[2,1,3],[0,1,2],[0,0,2],[2,2,2]],vec![[2,2,5],[0,1,1],[2,1,5],[4,0,4]],vec![[0,0,2],[4,0,5],[0,1,5],[0,3,1]]];
 assert_eq!(buchberger_certificate(5,&degree_cap,&[]).unwrap_err(),"resource cap: total degree");
 assert_eq!(buchberger_certificate(7,&basis_cap,&[]).unwrap_err(),"resource cap: basis size");
 assert!(buchberger_certificate(3,&[vec![]],&[]).is_err());assert!(quadratic_extension(2,&[0,1],&[0,0],&[0,1]).is_err());assert!(quadratic_extension(3,&[1,0],&[I::MAX,0],&[0,0]).is_err());
 }
}
