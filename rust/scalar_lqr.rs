#[path="bayes_feature_gp.rs"] mod bayes_feature_gp;
use self::bayes_feature_gp::{Rat,exact_spd_conditioning_solve};
type R<T>=Result<T,&'static str>;
const CAP:i128=9007199254740991;
fn f(mut n:i128,mut d:i128)->R<Rat>{if d==0{return Err("zero denominator")}if d<0{n=-n;d=-d}let(mut a,mut b)=(n.abs(),d);while b!=0{(a,b)=(b,a%b)}n/=a;d/=a;if n.abs()>CAP||d>CAP{Err("reduced rational cap")}else{Ok([n as i64,d as i64])}}
fn rat(x:i64)->Rat{[x,1]}fn add(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[1] as i128+y[0] as i128*x[1] as i128,x[1] as i128*y[1] as i128)}
fn mul(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[0] as i128,x[1] as i128*y[1] as i128)}
fn div(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[1] as i128,x[1] as i128*y[0] as i128)}
fn neg(x:Rat)->Rat{[-x[0],x[1]]}fn sub(x:Rat,y:Rat)->R<Rat>{add(x,neg(y))}fn sq(x:Rat)->R<Rat>{mul(x,x)}
fn total(xs:impl IntoIterator<Item=R<Rat>>)->R<Rat>{let mut v=rat(0);for x in xs{v=add(v,x?)?}Ok(v)}
#[derive(Debug,PartialEq)]pub struct ScalarLqr{pub horizon:usize,pub h:Vec<Vec<i64>>,pub g:Vec<i64>,pub p:Vec<Rat>,pub d:Vec<Rat>,pub k:Vec<Rat>,pub optimal_controls:Vec<Rat>,pub optimal_states:Vec<Rat>,pub candidate_states:Vec<Rat>,pub lambda:Vec<Rat>,pub gradient:Vec<Rat>,pub optimal_cost:Rat,pub candidate_cost:Rat,pub gap:Rat,pub bellman:Vec<Rat>,pub quadratic_gap:Rat}
pub fn scalar_lqr_exact(a:i64,b:i64,q:i64,qt:i64,r:i64,x0:i64,candidate:&[i64])->R<ScalarLqr>{
 let n=candidate.len();if !(-2..=2).contains(&a)||!(-2..=2).contains(&b)||!(0..=4).contains(&q)||!(1..=4).contains(&qt)||!(1..=4).contains(&r)||!(-8..=8).contains(&x0)||!(1..=4).contains(&n)||candidate.iter().any(|v|!(-8..=8).contains(v)){return Err("invalid bounded input")}
 let u:Vec<_>=candidate.iter().map(|&v|rat(v)).collect();let(aa,bb,qq,qtf,rr,x0f)=(rat(a),rat(b),rat(q),rat(qt),rat(r),rat(x0));
 let c:Vec<_>=(0..=n).map(|i|a.pow(i as u32)*x0).collect();
 let gmat:Vec<Vec<i64>>=(0..=n).map(|i|(0..n).map(|j|if j<i{b*a.pow((i-j-1) as u32)}else{0}).collect()).collect();
 let mut w=vec![q;n];w.push(qt);
 let h:Vec<Vec<i64>>=(0..n).map(|j|(0..n).map(|k|(0..=n).map(|i|w[i]*gmat[i][j]*gmat[i][k]).sum::<i64>()+if j==k{r}else{0}).collect()).collect();
 let g:Vec<i64>=(0..n).map(|j|(0..=n).map(|i|w[i]*gmat[i][j]*c[i]).sum()).collect();
 let parent=exact_spd_conditioning_solve(&h,&g.iter().map(|v|-v).collect::<Vec<_>>())?;
 let mut p=vec![rat(0);n+1];p[n]=qtf;let mut d=vec![rat(0);n];let mut k=d.clone();
 for i in (0..n).rev(){d[i]=add(rr,mul(sq(bb)?,p[i+1])?)?;k[i]=div(mul(mul(aa,bb)?,p[i+1])?,d[i])?;p[i]=add(qq,div(mul(mul(sq(aa)?,rr)?,p[i+1])?,d[i])?)?;}
 let mut xs=vec![x0f];let mut us=vec![];for i in 0..n{let v=neg(mul(k[i],xs[i])?);us.push(v);xs.push(add(mul(aa,xs[i])?,mul(bb,v)?)?);}
 if us!=parent.solution{return Err("Riccati/condensed mismatch")}
 let mut xc=vec![x0f];for i in 0..n{xc.push(add(mul(aa,xc[i])?,mul(bb,u[i])?)?);}
 let mut lambda=vec![rat(0);n+1];lambda[n]=mul(qtf,xc[n])?;let mut gradient=vec![rat(0);n];
 for i in (0..n).rev(){gradient[i]=add(mul(rr,u[i])?,mul(bb,lambda[i+1])?)?;lambda[i]=add(mul(qq,xc[i])?,mul(aa,lambda[i+1])?)?;}
 for i in 0..n{if gradient[i]!=add(rat(g[i]),total(h[i].iter().zip(&u).map(|(&v,&z)|mul(rat(v),z)))?)?{return Err("adjoint/condensed mismatch")}}
 let cost=|x:&[Rat],u:&[Rat]|->R<Rat>{div(add(total((0..n).map(|i|add(mul(qq,sq(x[i])?)?,mul(rr,sq(u[i])?)?)))?,mul(qtf,sq(x[n])?)?)?,rat(2))};
 let optimum=cost(&xs,&us)?;let candidate_cost=cost(&xc,&u)?;let gap=sub(candidate_cost,optimum)?;
 let bellman=(0..n).map(|i|div(mul(d[i],sq(add(u[i],mul(k[i],xc[i])?)?)?)?,rat(2))).collect::<R<Vec<_>>>()?;
 let diff=u.iter().zip(&us).map(|(&v,&z)|sub(v,z)).collect::<R<Vec<_>>>()?;
 let quadratic_gap=div(total((0..n).map(|i|mul(diff[i],total(h[i].iter().zip(&diff).map(|(&v,&z)|mul(rat(v),z)))?)))?,rat(2))?;
 if optimum!=div(mul(p[0],sq(x0f)?)?,rat(2))?||gap!=total(bellman.iter().copied().map(Ok))?||gap!=quadratic_gap{return Err("exact gap mismatch")}
 Ok(ScalarLqr{horizon:n,h,g,p,d,k,optimal_controls:us,optimal_states:xs,candidate_states:xc,lambda,gradient,optimal_cost:optimum,candidate_cost,gap,bellman,quadratic_gap})
}
#[cfg(test)]mod tests{
 use super::*;
 fn seq(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn enc(v:Rat)->String{format!("{}/{}",v[0],v[1])}
 fn vecfr(v:&[Rat])->String{v.iter().map(|&v|enc(v)).collect::<Vec<_>>().join(",")}
 #[test]fn fixtures(){for line in include_str!("../tests/fixtures/scalar-lqr.tsv").lines(){let s:Vec<_>=line.split('\t').collect();let a=seq(s[0]);let z=scalar_lqr_exact(a[0],a[1],a[2],a[3],a[4],a[5],&seq(s[1])).unwrap();let vals=[enc(rat(z.horizon as i64)),vecfr(&z.h.iter().flatten().map(|&v|rat(v)).collect::<Vec<_>>()),vecfr(&z.g.iter().map(|&v|rat(v)).collect::<Vec<_>>()),vecfr(&z.p),vecfr(&z.d),vecfr(&z.k),vecfr(&z.optimal_controls),vecfr(&z.optimal_states),vecfr(&z.candidate_states),vecfr(&z.lambda),vecfr(&z.gradient),enc(z.optimal_cost),enc(z.candidate_cost),enc(z.gap),vecfr(&z.bellman),enc(z.quadratic_gap)];assert_eq!(vals,s[2..],"{line}");}}
 #[test]fn guards(){assert!(scalar_lqr_exact(3,1,1,1,1,0,&[0]).is_err());assert!(scalar_lqr_exact(1,1,-1,1,1,0,&[0]).is_err());assert!(scalar_lqr_exact(1,1,1,0,1,0,&[0]).is_err());assert!(scalar_lqr_exact(1,1,1,1,0,0,&[0]).is_err());assert!(scalar_lqr_exact(1,1,1,1,1,i64::MIN,&[0]).is_err());assert!(scalar_lqr_exact(1,1,1,1,1,0,&[]).is_err());assert!(scalar_lqr_exact(1,1,1,1,1,0,&[9]).is_err());assert!(scalar_lqr_exact(-2,2,4,4,1,-8,&[8;4]).is_err());}
}
