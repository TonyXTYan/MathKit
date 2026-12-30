// Exact bounded integer reference series certificates; Rust 2015 and 2021.
const D:i64=256*8*8*8*8*8;
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
#[derive(Debug)]
pub struct AvoidedCrossing{pub coefficient_denominator:i64,pub coefficients:Vec<i64>,pub denominator:i64,pub terms:Vec<i64>,pub sum:i64,pub next:i64,pub lower:i64,pub upper:i64,pub residual_numerator:i64,pub residual_denominator:i64,pub positive_level_lower:i64,pub positive_level_upper:i64}
pub fn avoided_crossing_certificate(gap:i64,i:i64,order:i64)->Result<AvoidedCrossing,&'static str>{
 integer(gap,1,16)?;integer(i,0,8)?;integer(order,0,4)?;
 let(mut c,mut sum,mut next)=(256,0,0);let mut coefficients=vec![256];let mut terms=Vec::new();
 for j in 0..=order+1{
  if j!=0{let n=c*(3-2*j);let d=2*j;if n%d!=0{return Err("coefficient certificate")}c=n/d;coefficients.push(c);}
  let term=c*i.pow(j as u32)*8_i64.pow((5-j) as u32);
  if j<=order{terms.push(term);sum+=term;}else{next=term;}
 }
 let lo=sum.min(sum+next);let hi=sum.max(sum+next);let radicand=(8+i)*(D*D/8);let residual=sum*sum-radicand;
 if lo<=0||lo*lo>radicand||hi*hi<radicand{return Err("square-root enclosure")}
 Ok(AvoidedCrossing{coefficient_denominator:256,coefficients,denominator:D,terms,sum,next,lower:lo,upper:hi,residual_numerator:residual,residual_denominator:D*D,positive_level_lower:gap*lo,positive_level_upper:gap*hi})
}
#[derive(Debug)]
pub struct LaplaceEndpoint{pub rows:Vec<[i64;5]>,pub denominator:i64,pub sum:i64,pub next:i64,pub lower:i64,pub upper:i64,pub next_ratio_numerator:i64,pub next_ratio_denominator:i64}
pub fn laplace_endpoint_certificate(x:i64,n:i64)->Result<LaplaceEndpoint,&'static str>{
 integer(x,1,32)?;integer(n,0,8)?;
 let(mut den,mut sum,mut fact,mut sign)=(1,0,1,1);let mut rows=vec![[0,den,sum,fact,sign]];
 for j in 0..n{sum=x*(sum+sign*fact);den*=x;fact*=j+1;sign=-sign;rows.push([j+1,den,sum,fact,sign]);}
 let next=sign*fact;
 Ok(LaplaceEndpoint{rows,denominator:den,sum,next,lower:sum.min(sum+next),upper:sum.max(sum+next),next_ratio_numerator:n+1,next_ratio_denominator:x})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/perturbation-asymptotics.txt").lines();assert_eq!(lines.clone().count(),230);
  for line in lines{let a:Vec<_>=line.split('|').collect();let p=ints(a[1]);match a[0]{
   "A"=>{let r=avoided_crossing_certificate(p[0],p[1],p[2]).unwrap();assert_eq!(r.coefficients,ints(a[2]));assert_eq!(r.terms,ints(a[3]));assert_eq!(vec![r.coefficient_denominator,r.denominator,r.sum,r.next,r.lower,r.upper,r.residual_numerator,r.residual_denominator,r.positive_level_lower,r.positive_level_upper],ints(a[4]));},
   "L"=>{let r=laplace_endpoint_certificate(p[0],p[1]).unwrap();assert_eq!(r.rows.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[2]));assert_eq!(vec![r.denominator,r.sum,r.next,r.lower,r.upper,r.next_ratio_numerator,r.next_ratio_denominator],ints(a[3]));},
   _=>panic!("unknown fixture")
  }}
 }
 #[test]fn guards(){
  for [g,i,n] in [[0,0,0],[-1,0,0],[17,0,0],[1,-1,0],[1,9,0],[1,0,5],[1,0,-1],[i64::MIN,0,0],[1,i64::MAX,0]]{assert!(avoided_crossing_certificate(g,i,n).is_err());}
  for [x,n] in [[0,0],[33,0],[1,-1],[1,9],[i64::MAX,1],[1,i64::MIN]]{assert!(laplace_endpoint_certificate(x,n).is_err());}
  for i in 0..=8{for n in 0..4{let a=avoided_crossing_certificate(1,i,n).unwrap();let b=avoided_crossing_certificate(1,i,n+1).unwrap();assert_eq!(b.sum,a.sum+a.next);assert!(b.lower>=a.lower&&b.upper<=a.upper);}}
  let a=laplace_endpoint_certificate(1,8).unwrap();assert_eq!(a.next,40320);assert!(a.upper-a.lower>1);assert_eq!(avoided_crossing_certificate(16,0,4).unwrap().positive_level_lower,16*8388608);
 }
}
