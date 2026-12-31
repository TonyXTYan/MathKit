// Bounded probability/inference reference, using existing finite probability LCG.
#[path="probability.rs"] mod probability;
type R<T>=Result<T,&'static str>;
const MOD:f64=4294967296.;
fn real(x:f64,lo:f64,hi:f64)->R<f64>{if x.is_finite()&&x>=lo&&x<=hi{Ok(x)}else{Err("outside supported real domain")}}
fn count(n:usize,lo:usize,hi:usize)->R<usize>{if n>=lo&&n<=hi{Ok(n)}else{Err("outside supported integer domain")}}
fn prob(p:f64)->R<f64>{real(p,1e-300,1.)?;if p==1.{Err("probability must be less than 1")}else{Ok(p)}}
fn sqrt2pi()->f64{(2.*std::f64::consts::PI).sqrt()}
fn central(z:f64)->R<f64>{let mut t=z/sqrt2pi();let mut s=t;let x=z*z/2.;for i in 1..=128{let n=i as f64;t*=(-x/n)*(2.*n-1.)/(2.*n+1.);s+=t;if t.abs()<=2e-16*s.abs()||t==0.{return Ok(s)}}Err("central series unresolved")}
fn upper(z:f64)->R<f64>{let x=z*z/2.;if x<1.5{return Ok(0.5-central(z)?)}let mut b=x+0.5;let mut c=1e300;let mut d=1./b;let mut h=d;
 for j in 1..=256{let i=j as f64;let a=-i*(i-0.5);b+=2.;d=a*d+b;if d.abs()<1e-300{d=1e-300}c=b+a/c;if c.abs()<1e-300{c=1e-300}d=1./d;let delta=d*c;h*=delta;if (delta-1.).abs()<=2e-15{return Ok(0.5*(-x+0.5*x.ln()-std::f64::consts::PI.ln()/2.).exp()*h)}}Err("tail fraction unresolved")}
#[derive(Debug)]
pub struct Law {pub density:f64,pub cdf:f64,pub survival:f64}
pub fn normal_law(z:f64)->R<Law>{real(z,-38.,38.)?;let q=upper(z.abs())?;Ok(Law{density:(-z*z/2.).exp()/sqrt2pi(),cdf:if z<0.{q}else{1.-q},survival:if z<0.{1.-q}else{q}})}
pub fn normal_quantile(p:f64,upper_tail:bool)->R<f64>{prob(p)?;if p==0.5{return Ok(0.)}let sign=(if p<0.5{-1.}else{1.})*(if upper_tail{-1.}else{1.});let tail=p.min(1.-p);let use_central=tail>0.25;let target=if use_central{(p-0.5).abs()}else{tail};if use_central&&target<=1e-9{return Ok(sign*target*sqrt2pi())}let(mut lo,mut hi)=(0.,if use_central{1.}else{38.});for _ in 0..64{let mid=lo+(hi-lo)/2.;if mid==lo||mid==hi{break}if if use_central{central(mid)?<target}else{upper(mid)?>target}{lo=mid}else{hi=mid}}Ok(sign*(lo+(hi-lo)/2.))}
fn rate(x:f64)->R<f64>{real(x,0.,64.)?;if x>0.&&x<0.125{Err("positive lambda below supported range")}else{Ok(x)}}
fn add(a:&mut [f64;2],x:f64){let t=a[0]+x;a[1]+=if a[0].abs()>=x.abs(){(a[0]-t)+x}else{(x-t)+a[0]};a[0]=t;}
fn total(a:[f64;2])->f64{a[0]+a[1]}
pub fn poisson_law(lam:f64,k:usize)->R<Law>{rate(lam)?;count(k,0,256)?;if lam==0.{return Ok(Law{density:if k==0{1.}else{0.},cdf:1.,survival:0.})}
 let mut term=(-lam).exp();let mut lower=[term,0.];for i in 1..=k{term*=lam/i as f64;add(&mut lower,term)}let pmf=term;let mut tail=[0.,0.];for i in k+1..=2048{term*=lam/i as f64;add(&mut tail,term);if i as f64>lam&&(term==0.||term<=2e-16*total(tail)){break}}
 let(mut cdf,mut survival)=(total(lower),total(tail));if cdf<survival{survival=1.-cdf}else{cdf=1.-survival}Ok(Law{density:pmf,cdf,survival})}
pub fn poisson_quantile(lam:f64,p:f64)->R<usize>{rate(lam)?;prob(p)?;if lam==0.{return Ok(0)}let(mut lo,mut hi)=(-1i32,256i32);while hi-lo>1{let m=(lo+hi)/2;let r=poisson_law(lam,m as usize)?;if if p<=0.5{r.cdf>=p}else{r.survival<=1.-p}{hi=m}else{lo=m}}let target=if p<=0.5{p}else{1.-p};for k in [hi-1,hi].iter(){if *k>=0{let r=poisson_law(lam,*k as usize)?;let v=if p<=0.5{r.cdf}else{r.survival};if (v-target).abs()<=2e-12*v.max(target){return Err("quantile boundary unresolved")}}}Ok(hi as usize)}
pub fn open_uniform(seed:u32)->(f64,u32){let s=probability::next_seed(seed);((s as f64+0.5)/MOD,s)}
pub fn continuous_samples(kind:&str,mut seed:u32,n:usize,lam:f64)->R<(Vec<f64>,u32)>{count(n,0,16384)?;if kind=="poisson"{rate(lam)?;}else if kind!="normal"||lam!=0.{return Err("unsupported law or normal parameter")}
 let mut values=Vec::with_capacity(n);for _ in 0..n{let(u,s)=open_uniform(seed);seed=s;values.push(if kind=="normal"{normal_quantile(u,false)?}else{poisson_quantile(lam,u)? as f64})}Ok((values,seed))}
#[derive(Debug)]
pub struct Coverage{pub estimates:Vec<f64>,pub seed:u32,pub hits:usize,pub coverage:f64,pub mc_se:f64,pub bias:f64,pub rmse:f64,pub standard_error:f64,pub critical:f64,pub half_width:f64}
pub fn mean_coverage(mut seed:u32,n:usize,repetitions:usize,confidence:f64)->R<Coverage>{count(n,1,256)?;count(repetitions,1,4096)?;if n*repetitions>16384{return Err("draw budget exceeded")}real(confidence,0.01,0.999999)?;
 let critical=normal_quantile((1.-confidence)/2.,true)?;let se=1./(n as f64).sqrt();let mut estimates=Vec::with_capacity(repetitions);let(mut s,mut sq,mut hits)=([0.,0.],[0.,0.],0);for _ in 0..repetitions{let(v,t)=continuous_samples("normal",seed,n,0.)?;seed=t;let mut a=[0.,0.];for x in v{add(&mut a,x)}let m=total(a)/n as f64;estimates.push(m);add(&mut s,m);add(&mut sq,m*m);if m.abs()<=critical*se{hits+=1}}
 let r=repetitions as f64;let coverage=hits as f64/r;Ok(Coverage{estimates,seed,hits,coverage,mc_se:(coverage*(1.-coverage)/r).sqrt(),bias:total(s)/r,rmse:(total(sq)/r).sqrt(),standard_error:se,critical,half_width:critical*se})}

#[cfg(test)] mod continuous_tests {
 use super::*;
 fn near(x:f64,y:f64){assert!((x-y).abs() <= (1e-11*y.abs()).max(5e-323),"{} vs {}",x,y)}
 fn absnear(x:f64,y:f64){assert!((x-y).abs()<=2e-13,"{} vs {}",x,y)}
 fn num(s:&str)->f64{s.parse().unwrap()}
 fn int(s:&str)->usize{s.parse().unwrap()}
 #[test] fn fixtures(){for line in include_str!("../tests/continuous-probability-fixtures.tsv").lines().filter(|l|!l.starts_with('#')){
 let a:Vec<&str>=line.split('\t').collect();match a[0]{
 "N"|"P"=>{let(r,k)=if a[0]=="N"{(normal_law(num(a[1])).unwrap(),2)}else{(poisson_law(num(a[1]),int(a[2])).unwrap(),3)};near(r.density,num(a[k]));near(r.cdf,num(a[k+1]));near(r.survival,num(a[k+2]));}
 "Q"=>{near(normal_quantile(num(a[1]),false).unwrap(),num(a[2]));near(normal_quantile(num(a[1]),true).unwrap(),-num(a[2]));}
 "K"=>assert_eq!(poisson_quantile(num(a[1]),num(a[2])).unwrap(),int(a[3])),
 "U"=>assert_eq!(open_uniform(a[1].parse().unwrap()),(num(a[2]),a[3].parse().unwrap())),
 "S"=>{let(s,n,l)=(a[2].parse().unwrap(),int(a[3]),num(a[4]));let(v,end)=continuous_samples(a[1],s,n,l).unwrap();assert_eq!(end,a[6].parse().unwrap());for(x,y)in v.iter().zip(a[5].split(',').map(num)){absnear(*x,y)}let(mut u,t)=continuous_samples(a[1],s,3,l).unwrap();let(w,fin)=continuous_samples(a[1],t,n-3,l).unwrap();u.extend(w);assert_eq!(u,v);assert_eq!(fin,end);}
 "C"=>{let r=mean_coverage(a[1].parse().unwrap(),int(a[2]),int(a[3]),num(a[4])).unwrap();assert_eq!(r.seed,a[5].parse().unwrap());assert_eq!(r.hits,int(a[6]));for(x,y)in [r.coverage,r.mc_se,r.bias,r.rmse,r.standard_error,r.critical,r.half_width].iter().zip(a[7..14].iter()){absnear(*x,num(y))}for(x,y)in r.estimates.iter().zip(a[14].split(',').map(num)){absnear(*x,y)}}
 _=>panic!("unknown fixture")
 }}} 
 #[test] fn guards(){let p=(-0.5f64).exp();for q in [p,f64::from_bits(p.to_bits()-1),f64::from_bits(p.to_bits()+1)].iter(){assert!(poisson_quantile(0.5,*q).is_err())}
 assert_eq!(poisson_quantile(0.5,p-1e-10).unwrap(),0);assert_eq!(poisson_quantile(0.5,p+1e-10).unwrap(),1);
 for u in [0.,1.,f64::NAN,f64::INFINITY,1e-301].iter(){assert!(normal_quantile(*u,false).is_err());assert!(poisson_quantile(1.,*u).is_err())}
 for l in [-1.,0.124,65.,f64::NAN].iter(){assert!(poisson_law(*l,0).is_err())}
 assert!(normal_law(39.).is_err());assert!(poisson_law(1.,257).is_err());assert!(mean_coverage(0,256,4096,0.95).is_err());assert!(continuous_samples("normal",0,0,1.).is_err());
 assert_eq!(continuous_samples("poisson",42,0,0.).unwrap(),(vec![],42));
 for s in [0u32,u32::MAX].iter(){let prev=s.wrapping_sub(1013904223).wrapping_mul(4276115653);assert_eq!(open_uniform(prev),((*s as f64+0.5)/MOD,*s))}
 }
}
