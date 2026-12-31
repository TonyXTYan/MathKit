//! Bounded continuous uniform and exact finite-sum reference.
#[path="continuous_probability.rs"] mod parent;
const DEN:u64=1<<33;
const SPLIT:f64=134217729.0;
type R<T>=Result<T,&'static str>;
type Frac=(i128,i128);
fn real(x:f64,lo:f64,hi:f64)->R<f64>{if x.is_finite()&&x>=lo&&x<=hi{Ok(if x==0.0{0.0}else{x})}else{Err("bounded real")}}
fn count(x:usize,lo:usize,hi:usize)->R<usize>{if lo<=x&&x<=hi{Ok(x)}else{Err("bounded integer")}}
fn coordinate(x:f64)->R<f64>{let x=real(x,-1e90,1e90)?;if x!=0.0&&x.abs()<1e-90{Err("coordinate scale unresolved")}else{Ok(x)}}
fn two_sum(a:f64,b:f64)->(f64,f64){let s=a+b;let z=s-a;(s,(a-(s-z))+(b-z))}
fn two_prod(a:f64,b:f64)->(f64,f64){let p=a*b;let ca=SPLIT*a;let cb=SPLIT*b;let ah=ca-(ca-a);let al=a-ah;let bh=cb-(cb-b);let bl=b-bh;(p,((ah*bh-p)+ah*bl+al*bh)+al*bl)}
fn expansion(xs:&[f64])->f64{let mut e=Vec::new();for &x in xs{let mut q=x;let mut f=Vec::new();for v in e{let(s,r)=two_sum(q,v);if r!=0.0{f.push(r)}q=s;}if q!=0.0{f.push(q)}e=f;}e.into_iter().sum()}
fn weighted(a:f64,b:f64,p:f64)->f64{let(q,qe)=two_sum(1.0,-p);let(a1,a2)=two_prod(a,q);let(a3,a4)=two_prod(a,qe);let(b1,b2)=two_prod(b,p);expansion(&[a1,a2,a3,a4,b1,b2])}
#[derive(Debug,PartialEq)]pub struct Uniform{pub pdf:f64,pub cdf:f64,pub survival:f64,pub mean:f64,pub variance:f64,pub quantile:f64,pub quantile_interior_resolved:bool,pub cdf_endpoint_rounded:bool,pub survival_endpoint_rounded:bool}
pub fn affine_uniform_law(a:f64,b:f64,x:f64,p:f64)->R<Uniform>{
 let(a,b,x)=(coordinate(a)?,coordinate(b)?,coordinate(x)?);let width=b-a;if width<1e-90{return Err("interval width unresolved")}
 let p=real(p,0.0,1.0)?;if p!=0.0&&p<1e-90{return Err("probability scale unresolved")}
 let inside=a<x&&x<b;let left=if inside{(x-a)/width}else{0.0};let right=if inside{(b-x)/width}else{0.0};
 let cdf=if x<=a{0.0}else if x>=b{1.0}else if left<=right{left}else{1.0-right};
 let survival=if x<=a{1.0}else if x>=b{0.0}else if left<=right{1.0-left}else{right};
 let q=if p==0.0{a}else if p==1.0{b}else{weighted(a,b,p)};if q<a||q>b{return Err("quantile outside interval")}
 Ok(Uniform{pdf:if a<=x&&x<b{1.0/width}else{0.0},cdf,survival,mean:weighted(a,b,0.5),variance:width*width/12.0,quantile:q,quantile_interior_resolved:p==0.0||p==1.0||a<q&&q<b,cdf_endpoint_rounded:inside&&(cdf==0.0||cdf==1.0),survival_endpoint_rounded:inside&&(survival==0.0||survival==1.0)})
}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let r=a%b;a=b;b=r;}a}
fn frac(a:i128,b:i128)->Frac{assert!(b>0);let g=gcd(a,b);(a/g,b/g)}
fn num(r:Frac)->f64{r.0 as f64/r.1 as f64}
fn factorial(n:usize)->i128{(2..=n).fold(1,|a,k|a*k as i128)}
fn choose(n:usize,k:usize)->i128{(1..=k).fold(1,|c,j|c*(n-j+1)as i128/j as i128)}
// Internal bounds n<=10, d<=128, |m|<=n*d; total absolute magnitude <2^115.
fn sum_power(n:usize,m:usize,d:usize,power:usize)->i128{let mut acc=0i128;for k in 0..=n{if m>k*d{let u=(m-k*d)as i128;acc+=(if k%2==0{1}else{-1})*choose(n,k)*u.pow(power as u32)}}acc}
fn exact_mean(n:usize,m:usize,d:usize)->R<[Frac;3]>{
 if m==0{return Ok([(0,1),(1,1),if n==1{(1,1)}else{(0,1)}])}if m>=d{return Ok([(1,1),(0,1),(0,1)])}
 let scale=d as i128;let den=factorial(n)*scale.pow(n as u32);let c=sum_power(n,n*m,d,n);
 let pdf=if n==1{(1,1)}else{frac(n as i128*sum_power(n,n*m,d,n-1),factorial(n-1)*scale.pow((n-1)as u32))};
 if c<0||c>den||pdf.0<0{return Err("exact distribution certificate")}Ok([frac(c,den),frac(den-c,den),pdf])
}
fn threshold(m:usize,d:usize)->R<()>{count(d,1,64)?;count(m,0,d)?;Ok(())}
#[derive(Debug,PartialEq)]pub struct NormalApprox{pub z:f64,pub cdf:Option<f64>,pub survival:Option<f64>}
fn normal_approx(n:usize,m:usize,d:usize)->R<NormalApprox>{let z=(2*m as i64-d as i64)as f64/d as f64*(3.0*n as f64).sqrt();if z.abs()>38.0{return Ok(NormalApprox{z,cdf:None,survival:None})}let r=parent::normal_law(z)?;Ok(NormalApprox{z,cdf:Some(r.cdf),survival:Some(r.survival)})}
#[derive(Debug,PartialEq)]pub struct MeanLaw{pub cdf:f64,pub survival:f64,pub pdf:f64,pub cdf_exact:Frac,pub survival_exact:Frac,pub pdf_exact:Frac,pub mean_exact:Frac,pub variance_exact:Frac,pub normal:NormalApprox}
pub fn uniform_mean_law(n:usize,m:usize,d:usize)->R<MeanLaw>{
 count(n,1,10)?;threshold(m,d)?;let r=exact_mean(n,m,d)?;
 Ok(MeanLaw{cdf:num(r[0]),survival:num(r[1]),pdf:num(r[2]),cdf_exact:r[0],survival_exact:r[1],pdf_exact:r[2],mean_exact:(1,2),variance_exact:frac(1,(12*n)as i128),normal:normal_approx(n,m,d)?})
}
fn effective(n:usize,mode:&str)->R<usize>{match mode{"fresh"=>Ok(n),"copied"=>Ok(1),_=>Err("sample mode")}}
#[derive(Debug,PartialEq)]pub struct MeanTail{pub variance_exact:Frac,pub chebyshev_bound:f64,pub chebyshev_exact:Frac,pub tail:Option<f64>,pub tail_exact:Option<Frac>}
pub fn uniform_mean_tail(n:usize,m:usize,d:usize,mode:&str)->R<MeanTail>{
 count(n,1,4096)?;threshold(m,d)?;if m==0{return Err("positive tolerance required")}
 let e=effective(n,mode)?;let(top,bottom)=((d*d)as i128,(12*e*m*m)as i128);let bound=if top<bottom{frac(top,bottom)}else{(1,1)};
 let exact=if 2*m>=d{Some((0,1))}else if e<=10{let r=exact_mean(e,d-2*m,2*d)?[0];Some(frac(2*r.0,r.1))}else{None};
 Ok(MeanTail{variance_exact:frac(1,(12*e)as i128),chebyshev_bound:num(bound),chebyshev_exact:bound,tail:exact.map(num),tail_exact:exact})
}
fn draw(seed:u32)->R<(u64,u32)>{let(v,s)=parent::open_uniform(seed);let u=2*s as u64+1;if v*DEN as f64!=u as f64{return Err("midpoint correspondence")}Ok((u,s))}
#[derive(Debug,PartialEq)]pub struct Trace{pub seed:u32,pub numerators:Vec<u64>,pub denominator:u64,pub prefix_numerators:Vec<u64>,pub prefix_means:Vec<f64>}
pub fn seeded_uniform_trace(mut seed:u32,n:usize)->R<Trace>{
 count(n,0,4096)?;let(mut numerators,mut prefix,mut means)=(Vec::new(),Vec::new(),Vec::new());let mut running=0;
 for k in 1..=n{let(u,s)=draw(seed)?;seed=s;running+=u;numerators.push(u);prefix.push(running);means.push(running as f64/(k as u64*DEN)as f64);}
 Ok(Trace{seed,numerators,denominator:DEN,prefix_numerators:prefix,prefix_means:means})
}
#[derive(Debug,PartialEq)]pub struct Experiment{pub seed:u32,pub draws:usize,pub mode:String,pub mean_numerators:Vec<u64>,pub denominator:u64,pub standardized:Vec<f64>,pub hits:usize,pub empirical_cdf:f64,pub mc_se:f64,pub ideal_variance:f64,pub ideal_cdf:Option<f64>,pub ideal_cdf_exact:Option<Frac>,pub normal:Option<NormalApprox>}
pub fn uniform_mean_experiment(mut seed:u32,n:usize,repetitions:usize,m:usize,d:usize,mode:&str)->R<Experiment>{
 count(n,1,512)?;count(repetitions,1,4096)?;threshold(m,d)?;let e=effective(n,mode)?;if n*repetitions>16384{return Err("draw budget")}
 let denominator=n as u64*DEN;let(mut means,mut standardized,mut hits)=(Vec::new(),Vec::new(),0);
 for _ in 0..repetitions{let mut s=0u64;if mode=="copied"{let(u,b)=draw(seed)?;seed=b;s=n as u64*u}else{for _ in 0..n{let(u,b)=draw(seed)?;seed=b;s+=u}}
 if s*d as u64<=m as u64*denominator{hits+=1}means.push(s);standardized.push((s as i64-(denominator/2)as i64)as f64/denominator as f64*(12.0*n as f64).sqrt());}
 let cdf=hits as f64/repetitions as f64;let mc=(cdf*(1.0-cdf)/repetitions as f64).sqrt();let exact=if e<=10{Some(exact_mean(e,m,d)?[0])}else{None};
 Ok(Experiment{seed,draws:e*repetitions,mode:mode.into(),mean_numerators:means,denominator,standardized,hits,empirical_cdf:cdf,mc_se:mc,ideal_variance:1.0/(12*e)as f64,ideal_cdf:exact.map(num),ideal_cdf_exact:exact,normal:if mode=="fresh"{Some(normal_approx(n,m,d)?)}else{None}})
}
#[cfg(test)]mod tests{
use super::*;
fn close(a:Option<f64>,b:&str){if b=="-"{assert_eq!(a,None)}else{let b=b.parse::<f64>().unwrap();let a=a.unwrap();assert!((a-b).abs()<=3e-12*b.abs().max(1e-300),"{} != {}",a,b)}}
fn exact(a:Option<Frac>,b:&str){assert_eq!(a.map_or("-".into(),|r|format!("{}/{}",r.0,r.1)),b)}
fn ints(s:&str)->Vec<u64>{if s=="-"{vec![]}else{s.split(':').map(|x|x.parse().unwrap()).collect()}}
#[test]fn fixtures(){for line in include_str!("../tests/fixtures/uniform-convergence.txt").lines(){
 let p:Vec<_>=line.split('|').collect();let a:Vec<_>=p[1].split(',').collect();let b:Vec<_>=p[2].split(',').collect();let n=|i:usize|a[i].parse::<usize>().unwrap();let f=|i:usize|a[i].parse::<f64>().unwrap();
 match p[0]{
 "L"=>{let r=uniform_mean_law(n(0),n(1),n(2)).unwrap();for (j,v) in [r.cdf_exact,r.survival_exact,r.pdf_exact,r.variance_exact].iter().enumerate(){exact(Some(*v),b[j])}close(r.normal.cdf,b[4]);close(r.normal.survival,b[5]);},
 "A"=>{let r=affine_uniform_law(f(0),f(1),f(2),f(3)).unwrap();for (i,v) in [r.pdf,r.cdf,r.survival,r.mean,r.variance,r.quantile].iter().enumerate(){close(Some(*v),b[i])}for (i,v) in [r.quantile_interior_resolved,r.cdf_endpoint_rounded,r.survival_endpoint_rounded].iter().enumerate(){assert_eq!(*v,b[i+6]=="1")}},
 "T"=>{let r=uniform_mean_tail(n(0),n(1),n(2),a[3]).unwrap();exact(Some(r.variance_exact),b[0]);exact(Some(r.chebyshev_exact),b[1]);exact(r.tail_exact,b[2]);},
 "S"=>{let r=seeded_uniform_trace(n(0)as u32,n(1)).unwrap();assert_eq!(r.seed,b[0].parse().unwrap());assert_eq!(r.numerators,ints(b[1]));assert_eq!(r.prefix_numerators,ints(b[2]));},
 "E"=>{let r=uniform_mean_experiment(n(0)as u32,n(1),n(2),n(3),n(4),a[5]).unwrap();assert_eq!(r.seed,b[0].parse().unwrap());assert_eq!(r.hits,b[1].parse().unwrap());assert_eq!(r.draws,b[2].parse().unwrap());exact(r.ideal_cdf_exact,b[3]);assert_eq!(r.mean_numerators,ints(b[4]));},
 _=>panic!("fixture type")
 }
}}
#[test]fn guards(){
 let all=seeded_uniform_trace(42,100).unwrap();let a=seeded_uniform_trace(42,37).unwrap();let b=seeded_uniform_trace(a.seed,63).unwrap();assert_eq!([a.numerators,b.numerators].concat(),all.numerators);assert_eq!(b.seed,all.seed);
 let e=uniform_mean_experiment(42,64,12,1,2,"copied").unwrap();let f=uniform_mean_experiment(42,1,12,1,2,"fresh").unwrap();assert_eq!(e.seed,f.seed);assert_eq!(e.mean_numerators,f.mean_numerators.iter().map(|x|64*x).collect::<Vec<_>>());assert_eq!(e.ideal_variance,1.0/12.0);assert_eq!(e.normal,None);
 assert!(!affine_uniform_law(1.0,1.0+f64::EPSILON,1.0,0.5).unwrap().quantile_interior_resolved);
 assert!(affine_uniform_law(1.0,1.0,0.0,0.5).is_err());assert!(affine_uniform_law(0.0,1.0,0.0,1e-91).is_err());assert!(uniform_mean_law(11,1,2).is_err());assert!(uniform_mean_tail(3,0,1,"fresh").is_err());assert!(seeded_uniform_trace(1,4097).is_err());assert!(uniform_mean_experiment(1,512,33,1,2,"fresh").is_err());
}
}
