#[path="continuous_probability.rs"] mod continuous_probability;
type R<T>=Result<T,&'static str>;
fn min_input()->f64{2f64.powi(-350)}
fn min_state()->f64{2f64.powi(-450)}
fn real(x:f64,lo:f64,hi:f64,min:f64)->R<f64>{if x.is_finite()&&lo<=x&&x<=hi&&(x==0.||x.abs()>=min){Ok(if x==0.{0.}else{x})}else{Err("real domain")}}
fn count(n:usize,lo:usize,hi:usize)->R<usize>{if lo<=n&&n<=hi{Ok(n)}else{Err("integer domain")}}
fn time(dt:f64)->R<f64>{real(dt,0.,64.,2f64.powi(-20))}
fn rate(k:f64)->R<f64>{real(k,0.,64.,2f64.powi(-40))}
fn state(x:f64)->R<f64>{real(x,-1e100,1e100,min_state())}
fn vector(a:&[f64],max:usize)->R<()>{count(a.len(),1,max)?;for &x in a{real(x,-8.,8.,min_input())?;}Ok(())}
fn block_size(b:usize,n:usize)->R<usize>{count(b,1,n)?;if n%b!=0{Err("block must divide steps")}else{Ok(b)}}
fn grow(e:Vec<f64>,x:f64)->Vec<f64>{let mut q=x;let mut out=vec![];for v in e{let t=q+v;let b=t-q;let low=(q-(t-b))+(v-b);if low!=0.{out.push(low)}q=t}if q!=0.{out.push(q)}out}
fn total(e:&[f64])->f64{e.iter().fold(0.,|s,x|s+x)}
fn sum(a:&[f64])->f64{let mut e=vec![];for &v in a{e=grow(e,v)}total(&e)}
fn add_prod(e:Vec<f64>,a:f64,b:f64)->R<Vec<f64>>{if a==0.||b==0.{return Ok(e)}let p=a*b;if !p.is_finite()||p.abs()<f64::MIN_POSITIVE{return Err("product unresolved")}Ok(grow(grow(e,a.mul_add(b,-p)),p))}
fn combine(pairs:&[(f64,f64)])->R<f64>{let mut e=vec![];for &(a,b) in pairs{e=add_prod(e,a,b)?;}Ok(total(&e))}
#[derive(Debug,Clone)]
pub struct BrownianTrace{pub increments:Vec<f64>,pub path:Vec<f64>,pub quadratic_variation:f64}
#[derive(Debug,Clone)]
pub struct BrownianPair{pub fine:BrownianTrace,pub coarse:BrownianTrace}
fn trace(d:&[f64],b:usize)->R<BrownianPair>{let(mut e,mut q,mut p)=(vec![],vec![],vec![0.]);for &v in d{e=grow(e,v);q=add_prod(q,v,v)?;p.push(total(&e));}let(mut c,mut cp,mut cq)=(vec![],vec![0.],vec![]);for(i,chunk)in d.chunks(b).enumerate(){let v=sum(chunk);c.push(v);cq=add_prod(cq,v,v)?;cp.push(p[(i+1)*b]);}Ok(BrownianPair{fine:BrownianTrace{increments:d.to_vec(),path:p,quadratic_variation:total(&q)},coarse:BrownianTrace{increments:c,path:cp,quadratic_variation:total(&cq)}})}
pub fn brownian_trace(z:&[f64],dt:f64,b:usize)->R<BrownianPair>{vector(z,4096)?;let dt=time(dt)?;block_size(b,z.len())?;if dt*z.len() as f64>64.{return Err("time horizon")}let d=z.iter().map(|v|state(dt.sqrt()*v)).collect::<R<Vec<_>>>()?;trace(&d,b)}
pub fn seeded_brownian(seed:u32,n:usize,dt:f64,b:usize)->R<(BrownianPair,Vec<f64>,u32)>{count(n,1,4096)?;let dt=time(dt)?;block_size(b,n)?;if dt*n as f64>64.{return Err("time horizon")}let(v,s)=continuous_probability::continuous_samples("normal",seed,n,0.)?;Ok((brownian_trace(&v,dt,b)?,v,s))}
#[derive(Debug,Clone,Copy)]
pub struct Coeff{pub h:f64,pub decay:f64,pub relaxation:f64,pub c:f64,pub v:f64,pub s:f64,pub integral_variance:f64,pub covariance:f64,pub conditional_variance:f64}
fn coeff(k:f64,dt:f64)->R<Coeff>{let h=k*dt;if h>64.{return Err("k*dt exceeds 64")}if h==0.{return Ok(Coeff{h,decay:1.,relaxation:0.,c:1.,v:1.,s:0.,integral_variance:dt,covariance:dt,conditional_variance:0.})}
 let decay=(-h).exp();let r=-(-h).exp_m1();let c=r/h;let v=-(-2.*h).exp_m1()/(2.*h);
 let s=if h<=1.{let mut term=1./12.;let mut series=term;for j in 2..32{let n=j as f64;term*=h*h*(2.*n)/((2.*n-2.)*(2.*n+2.)*(2.*n+1.));series+=term;if term<=2e-16*series{break}}h*(decay*series).sqrt()}else{(v-c*c).sqrt()};
 if !(s>0.)||!s.is_finite(){return Err("conditional OU covariance unresolved")}Ok(Coeff{h,decay,relaxation:r,c,v,s,integral_variance:dt*v,covariance:dt*c,conditional_variance:dt*s*s})}
pub fn ou_coefficients(k:f64,dt:f64)->R<Coeff>{coeff(rate(k)?,time(dt)?)}
fn params(x:f64,k:f64,t:f64,s:f64)->R<()> {state(x)?;rate(k)?;real(t,-1e6,1e6,min_input())?;real(s,0.,1000.,min_input())?;Ok(())}
fn exact(x:f64,t:f64,s:f64,a:Coeff,i:f64)->R<f64>{let r=a.relaxation;state(if a.h<=0.5{combine(&[(1.,x),(r,t),(-r,x),(s,i)])?}else{combine(&[(a.decay,x),(r,t),(s,i)])?})}
fn euler(x:f64,t:f64,s:f64,a:Coeff,d:f64)->R<f64>{state(combine(&[(1.,x),(a.h,t),(-a.h,x),(s,d)])?)}
#[derive(Debug)]
pub struct OuMoments{pub mean:f64,pub variance:f64,pub coefficients:Coeff}
pub fn ou_moments(x:f64,k:f64,t:f64,s:f64,dt:f64)->R<OuMoments>{params(x,k,t,s)?;let a=coeff(k,time(dt)?)?;Ok(OuMoments{mean:exact(x,t,0.,a,0.)?,variance:s*s*a.integral_variance,coefficients:a})}
fn noise(a:Coeff,dt:f64,z:f64,b:f64)->R<(f64,f64)>{let root=dt.sqrt();Ok((state(root*z)?,state(combine(&[(root*a.c,z),(root*a.s,b)])?)?))}
#[derive(Debug)]
pub struct OuStep{pub dw:f64,pub integral:f64,pub exact:f64,pub euler:f64,pub coefficients:Coeff}
pub fn ou_coupled_step(x:f64,k:f64,t:f64,s:f64,dt:f64,z:f64,b:f64)->R<OuStep>{params(x,k,t,s)?;let dt=time(dt)?;real(z,-8.,8.,min_input())?;real(b,-8.,8.,min_input())?;let a=coeff(k,dt)?;let(d,i)=noise(a,dt,z,b)?;Ok(OuStep{dw:d,integral:i,exact:exact(x,t,s,a,i)?,euler:euler(x,t,s,a,d)?,coefficients:a})}
fn path_inputs(x:f64,k:f64,t:f64,s:f64,dt:f64,n:usize,b:usize)->R<()> {params(x,k,t,s)?;let dt=time(dt)?;block_size(b,n)?;let tt=dt*n as f64;if tt>64.||k*tt>64.{return Err("time or k*time exceeds 64")}Ok(())}
#[derive(Debug,Clone)]
pub struct OuTrace{pub integrals:Vec<f64>,pub exact:Vec<f64>,pub euler:Vec<f64>}
#[derive(Debug,Clone)]
pub struct OuPath{pub time:f64,pub dt:f64,pub block:usize,pub brownian:BrownianPair,pub fine:OuTrace,pub coarse:OuTrace,pub exact_final:f64,pub coarse_exact_final:f64}
fn path(x:f64,k:f64,t:f64,s:f64,dt:f64,z:&[f64],bs:&[f64],b:usize)->R<OuPath>{let a=coeff(k,dt)?;let ac=coeff(k,dt*b as f64)?;let(mut d,mut ints,mut ep,mut em)=(vec![],vec![],vec![x],vec![x]);for(&v,&w)in z.iter().zip(bs){let(dw,i)=noise(a,dt,v,w)?;d.push(dw);ints.push(i);ep.push(exact(*ep.last().unwrap(),t,s,a,i)?);em.push(euler(*em.last().unwrap(),t,s,a,dw)?);}
 let brown=trace(&d,b)?;let(mut ce,mut cm,mut ci)=(vec![x],vec![x],vec![]);for(j,chunk)in ints.chunks(b).enumerate(){let mut i=0.;for &v in chunk{i=state(combine(&[(a.decay,i),(1.,v)])?)?;}ci.push(i);ce.push(exact(*ce.last().unwrap(),t,s,ac,i)?);cm.push(euler(*cm.last().unwrap(),t,s,ac,brown.coarse.increments[j])?);}
 let exact_final=*ep.last().unwrap();let coarse_exact_final=*ce.last().unwrap();Ok(OuPath{time:dt*z.len()as f64,dt,block:b,brownian:brown,fine:OuTrace{integrals:ints,exact:ep,euler:em},coarse:OuTrace{integrals:ci,exact:ce,euler:cm},exact_final,coarse_exact_final})}
pub fn coupled_ou_path(x:f64,k:f64,t:f64,s:f64,dt:f64,z:&[f64],bs:&[f64],b:usize)->R<OuPath>{vector(z,1024)?;vector(bs,1024)?;if z.len()!=bs.len(){return Err("normal length mismatch")}path_inputs(x,k,t,s,dt,z.len(),b)?;path(x,k,t,s,dt,z,bs,b)}
fn paired(seed:u32,n:usize)->R<(Vec<f64>,Vec<f64>,u32)>{let(v,s)=continuous_probability::continuous_samples("normal",seed,2*n,0.)?;Ok((v.iter().step_by(2).copied().collect(),v.iter().skip(1).step_by(2).copied().collect(),s))}
pub fn seeded_ou_path(x:f64,k:f64,t:f64,s:f64,dt:f64,seed:u32,n:usize,b:usize)->R<(OuPath,Vec<f64>,Vec<f64>,u32)>{count(n,1,1024)?;path_inputs(x,k,t,s,dt,n,b)?;let(z,bs,seed)=paired(seed,n)?;Ok((path(x,k,t,s,dt,&z,&bs,b)?,z,bs,seed))}
struct Stats{mean:f64,rmse:f64,se:Option<f64>,sample_variance:Option<f64>,rmse_se:Option<f64>}
fn stats(xs:&[f64])->Stats{let n=xs.len();let scale=xs.iter().map(|x|x.abs()).fold(0.,f64::max);if scale==0.{return Stats{mean:0.,rmse:0.,se:if n==1{None}else{Some(0.)},sample_variance:if n==1{None}else{Some(0.)},rmse_se:None}}
 let q:Vec<_>=xs.iter().map(|v|(v/scale).powi(2)).collect();let qb=sum(&q)/n as f64;
 let off:Vec<_>=xs.iter().map(|v|v-xs[0]).collect();let os=off.iter().map(|v|v.abs()).fold(0.,f64::max);
 let(sv,se)=if n==1{(None,None)}else if os==0.{(Some(0.),Some(0.))}else{let v:Vec<_>=off.iter().map(|x|x/os).collect();let m=sum(&v)/n as f64;let vn=sum(&v.iter().map(|x|(x-m).powi(2)).collect::<Vec<_>>())/(n-1)as f64;(Some(os*os*vn),Some(os*(vn/n as f64).sqrt()))};
 let rmse_se=if n==1||qb==0.{None}else{let qo:Vec<_>=xs.iter().map(|x|((x.abs()-xs[0].abs())/scale)*((x.abs()+xs[0].abs())/scale)).collect();let qm=sum(&qo)/n as f64;let qv=sum(&qo.iter().map(|x|(x-qm).powi(2)).collect::<Vec<_>>())/(n-1)as f64;Some(scale*(qv/n as f64).sqrt()/(2.*qb.sqrt()))};
 Stats{mean:if os<=xs[0].abs()/2.{xs[0]+sum(&off)/n as f64}else{sum(xs)/n as f64},rmse:scale*qb.sqrt(),se,sample_variance:sv,rmse_se}}
#[derive(Debug)]
pub struct Level{pub block:usize,pub dt:f64,pub strong_rmse:f64,pub mean_error:f64,pub weak_se:Option<f64>,pub rmse_se:Option<f64>}
#[derive(Debug)]
pub struct OuEnsemble{pub seed:u32,pub count:usize,pub exact_mean:f64,pub exact_variance:f64,pub sample_mean:f64,pub sample_variance:Option<f64>,pub sample_mean_se:Option<f64>,pub levels:Vec<Level>}
pub fn ou_ensemble(x:f64,k:f64,t:f64,s:f64,dt:f64,mut seed:u32,n:usize,blocks:&[usize],repetitions:usize)->R<OuEnsemble>{count(n,1,1024)?;count(repetitions,1,512)?;if 2*n*repetitions>16384{return Err("draw budget")}count(blocks.len(),1,8)?;for(i,&b)in blocks.iter().enumerate(){block_size(b,n)?;if blocks[..i].contains(&b){return Err("duplicate blocks")}}
 path_inputs(x,k,t,s,dt,n,blocks[0])?;let mut errors=vec![vec![];blocks.len()];let mut ex=vec![];for _ in 0..repetitions{let(z,bs,ss)=paired(seed,n)?;seed=ss;for(j,&b)in blocks.iter().enumerate(){let f=path(x,k,t,s,dt,&z,&bs,b)?;if j==0{ex.push(f.exact_final)}errors[j].push(f.coarse.euler.last().unwrap()-f.exact_final);}}
 let v=stats(&ex);let a=ou_moments(x,k,t,s,dt*n as f64)?;let levels=blocks.iter().zip(errors).map(|(&b,e)|{let q=stats(&e);Level{block:b,dt:b as f64*dt,strong_rmse:q.rmse,mean_error:q.mean,weak_se:q.se,rmse_se:q.rmse_se}}).collect();Ok(OuEnsemble{seed,count:repetitions,exact_mean:a.mean,exact_variance:a.variance,sample_mean:v.mean,sample_variance:v.sample_variance,sample_mean_se:v.se,levels})}
pub fn gbm_drift_conversion(drift:f64,sigma:f64,convention:&str)->R<(f64,f64,f64)>{real(drift,-64.,64.,min_input())?;real(sigma,0.,8.,min_input())?;let c=sigma*sigma/2.;match convention{"ito"=>Ok((drift,combine(&[(1.,drift),(-sigma,sigma/2.)])?,c)),"stratonovich"=>Ok((combine(&[(1.,drift),(sigma,sigma/2.)])?,drift,c)),_=>Err("unknown convention")}}

#[cfg(test)]mod tests{
 use super::*;
 fn f(s:&str)->f64{s.parse().unwrap()}
 fn n(s:&str)->usize{s.parse().unwrap()}
 fn ns(s:&str)->Vec<f64>{s.split(',').map(f).collect()}
 fn opts(s:&str)->Vec<Option<f64>>{s.split(',').map(|x|if x=="null"{None}else{Some(f(x))}).collect()}
 fn near(a:f64,b:f64,rel:bool){assert!((a-b).abs()<=2e-11*(if rel{b.abs().max(1e-300)}else{b.abs().max(1.)}),"{} != {}",a,b)}
 fn opt(a:Option<f64>,b:Option<f64>){match(a,b){(None,None)=>{},(Some(a),Some(b))=>near(a,b,false),_=>panic!("optional mismatch")}}
 fn cmp(a:&[f64],b:&[f64],rel:bool){assert_eq!(a.len(),b.len());for(&x,&y)in a.iter().zip(b){near(x,y,rel)}}
 fn all(a:&[Vec<f64>],b:&[&str]){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){cmp(x,&ns(y),false)}}
 fn co(a:Coeff)->Vec<f64>{vec![a.h,a.decay,a.relaxation,a.c,a.v,a.s,a.integral_variance,a.covariance,a.conditional_variance]}
 fn fb(r:&BrownianPair)->Vec<Vec<f64>>{vec![r.fine.increments.clone(),r.fine.path.clone(),vec![r.fine.quadratic_variation],r.coarse.increments.clone(),r.coarse.path.clone(),vec![r.coarse.quadratic_variation]]}
 fn fp(r:&OuPath)->Vec<Vec<f64>>{let mut a=fb(&r.brownian);a.extend(vec![r.fine.integrals.clone(),r.fine.exact.clone(),r.fine.euler.clone(),r.coarse.integrals.clone(),r.coarse.exact.clone(),r.coarse.euler.clone()]);a}
 #[test]fn oracle(){let files=[include_str!("../tests/ou-reference-fixtures-1.tsv"),include_str!("../tests/ou-reference-fixtures-2.tsv"),include_str!("../tests/ou-reference-fixtures-3.tsv"),include_str!("../tests/ou-reference-fixtures-4.tsv"),include_str!("../tests/ou-reference-fixtures-5.tsv")];for line in files.iter().flat_map(|x|x.lines()).filter(|s|!s.starts_with('#')){let a:Vec<_>=line.split('\t').collect();match a[0]{
 "C"=>cmp(&co(ou_coefficients(f(a[1]),f(a[2])).unwrap()),&ns(a[3]),true),
 "M"=>{let r=ou_moments(f(a[1]),f(a[2]),f(a[3]),f(a[4]),f(a[5])).unwrap();near(r.mean,f(a[6]),false);near(r.variance,f(a[7]),true);}
 "S"=>{let r=ou_coupled_step(f(a[1]),f(a[2]),f(a[3]),f(a[4]),f(a[5]),f(a[6]),f(a[7])).unwrap();let e=ns(a[8]);near(r.dw,e[0],true);near(r.integral,e[1],true);near(r.exact,e[2],e[2]!=0.&&e[2].abs()<1e-6);near(r.euler,e[3],false);}
 "B"=>all(&fb(&brownian_trace(&ns(a[1]),f(a[2]),n(a[3])).unwrap()),&a[4..]),
 "R"=>{let(r,z,s)=seeded_brownian(a[1].parse().unwrap(),n(a[2]),f(a[3]),n(a[4])).unwrap();assert_eq!(s,a[5].parse().unwrap());cmp(&z,&ns(a[6]),false);all(&fb(&r),&a[7..]);}
 "P"=>all(&fp(&coupled_ou_path(f(a[1]),f(a[2]),f(a[3]),f(a[4]),f(a[5]),&ns(a[7]),&ns(a[8]),n(a[6])).unwrap()),&a[9..]),
 "T"=>{let(r,z,b,s)=seeded_ou_path(f(a[1]),f(a[2]),f(a[3]),f(a[4]),f(a[5]),a[6].parse().unwrap(),n(a[7]),n(a[8])).unwrap();assert_eq!(s,a[9].parse().unwrap());cmp(&z,&ns(a[10]),false);cmp(&b,&ns(a[11]),false);all(&fp(&r),&a[12..]);}
 "E"=>{let bs:Vec<_>=a[8].split(',').map(n).collect();let r=ou_ensemble(f(a[1]),f(a[2]),f(a[3]),f(a[4]),f(a[5]),a[6].parse().unwrap(),n(a[7]),&bs,n(a[9])).unwrap();assert_eq!(r.seed,a[10].parse().unwrap());let e=opts(a[11]);for(v,w)in [Some(r.exact_mean),Some(r.exact_variance),Some(r.sample_mean),r.sample_variance,r.sample_mean_se].iter().zip(e){opt(*v,w)}let e=opts(a[12]);for(j,l)in r.levels.iter().enumerate(){let v=[Some(l.block as f64),Some(l.dt),Some(l.strong_rmse),Some(l.mean_error),l.weak_se,l.rmse_se];for(i,r)in v.iter().enumerate(){let refv=e[6*j+i];if i==5&&refv.is_none()&&l.strong_rmse<2e-13&&r.is_some(){assert!(r.unwrap()<2e-13)}else{opt(*r,refv)}}}}
 "G"=>{let(i,t,c)=gbm_drift_conversion(f(a[1]),f(a[2]),a[3]).unwrap();cmp(&[i,t,c],&ns(a[4]),true)}
 _=>panic!("unknown fixture")
 }}}
 #[test]fn guards_replay(){let c=ou_coefficients(2f64.powi(-40),2f64.powi(-20)).unwrap();assert!(c.s>0.&&c.conditional_variance>0.);let s=ou_coupled_step(0.,2f64.powi(-40),0.,1.,2f64.powi(-20),0.,1.).unwrap();assert_eq!(s.dw,0.);assert!(s.integral>0.);near(s.exact,s.integral,true);
 let(b,z,end)=seeded_brownian(42,16,1./16.,4).unwrap();let(_,mut z1,s)=seeded_brownian(42,8,1./16.,2).unwrap();let(_,z2,s2)=seeded_brownian(s,8,1./16.,2).unwrap();z1.extend(z2);assert_eq!(z,z1);assert_eq!(s2,end);assert_eq!(b.fine.path.last(),b.coarse.path.last());
 let(r,z,b,fin)=seeded_ou_path(1.,2.,3.,0.5,1./16.,42,16,4).unwrap();let(p,mut z1,mut b1,s)=seeded_ou_path(1.,2.,3.,0.5,1./16.,42,8,2).unwrap();let(q,z2,b2,end)=seeded_ou_path(p.exact_final,2.,3.,0.5,1./16.,s,8,2).unwrap();z1.extend(z2);b1.extend(b2);assert_eq!(z,z1);assert_eq!(b,b1);assert_eq!(fin,end);assert_eq!(q.exact_final,r.exact_final);near(r.coarse_exact_final,r.exact_final,false);
 let(large,_,_,seed)=seeded_ou_path(1e6,0.,0.,1000.,1.,1000,1,1).unwrap();assert!(large.exact_final>1e6);let(next,_,_,fin)=seeded_ou_path(large.exact_final,0.,0.,1000.,1.,seed,1,1).unwrap();let(whole,_,_,end)=seeded_ou_path(1e6,0.,0.,1000.,1.,1000,2,1).unwrap();assert_eq!(next.exact_final,whole.exact_final);assert_eq!(fin,end);
 near(ou_ensemble(1e6,0.,0.,1e-10,1.,42,1,&[1],32).unwrap().sample_variance.unwrap(),1.1790152152910665e-20,true);
 for (sig,e) in [(1e-10,2.9822551779098574e-11),(1e-11,2.3464258260496857e-11)].iter(){near(ou_ensemble(1e6,1.,0.,*sig,1.,153,2,&[2],16).unwrap().levels[0].rmse_se.unwrap(),*e,true)}
 for(x,n)in [(0.1,3),(1000000.0000000001,5),(1e99,3)].iter(){assert_eq!(ou_ensemble(*x,0.,0.,0.,0.,42,1,&[1],*n).unwrap().sample_mean,*x)}
 let z=ou_ensemble(2.,0.,3.,0.,0.,42,4,&[1,4],2).unwrap();assert_eq!(z.sample_variance,Some(0.));assert_eq!(z.levels[0].strong_rmse,0.);assert_eq!(z.levels[0].rmse_se,None);
 assert!(ou_coefficients(-1.,1.).is_err());assert!(ou_coefficients(1.,2f64.powi(-21)).is_err());assert!(ou_coefficients(2f64.powi(-41),1.).is_err());assert!(ou_coefficients(64.,2.).is_err());assert!(ou_coupled_step(0.,1.,0.,1.,0.1,f64::NAN,1.).is_err());assert!(brownian_trace(&[1.,2.,3.],1.,2).is_err());assert!(coupled_ou_path(0.,1.,0.,1.,0.1,&[1.],&[1.,2.],1).is_err());assert!(ou_ensemble(0.,1.,0.,1.,0.01,42,64,&[1],512).is_err());assert!(ou_ensemble(0.,1.,0.,1.,0.01,42,4,&[1,1],1).is_err());assert!(ou_moments(1e-200,1.,0.,1.,1.).is_err());assert!(gbm_drift_conversion(1.,1.,"bad").is_err());}
}
