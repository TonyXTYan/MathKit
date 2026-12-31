//! Real periodic Fourier–Galerkin Burgers, normalized radix2 reuse.
#[path="radix2_fft.rs"] mod radix2_fft;
pub use self::radix2_fft::{Backend,Sample};
use self::radix2_fft::radix2_fft_with_backend;
type Res<T>=Result<T,&'static str>;
fn real(x:f64,a:f64,b:f64)->Res<f64>{if x.is_finite()&&a<=x&&x<=b{Ok(x)}else{Err("numeric domain")}}
fn two(a:f64,b:f64)->[f64;2]{let s=a+b;let v=s-a;[s,(a-(s-v))+(b-v)]}
fn prod(a:f64,b:f64)->[f64;2]{let p=a*b;if a==0.||b==0.{return [0.,0.]}
 let split=|x:f64|{let t=134217729.*x;let h=t-(t-x);(h,x-h)};let(ah,al)=split(a);let(bh,bl)=split(b);[p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]}
fn sum<I:IntoIterator<Item=f64>>(a:I)->f64{let mut e=vec![];for x in a{let mut q=x;let mut out=vec![];for v in e{let [s,l]=two(q,v);if l!=0.{out.push(l)}q=s;}if q!=0.{out.push(q)}e=out;}e.into_iter().sum()}
fn maxabs<I:IntoIterator<Item=f64>>(a:I)->f64{a.into_iter().map(f64::abs).fold(0.,f64::max)}
fn checked(mean:f64,c:&[Sample],n:usize,nu:f64)->Res<()>{real(mean,-64.,64.)?;real(nu,0.,1.)?;if (mean!=0.&&mean.abs()<1e-100)||(nu!=0.&&nu<1e-100){return Err("nonzero parameter under resolution")}if c.is_empty()||c.len()>128||n<8||n>1024||!n.is_power_of_two()||n<=3*c.len(){return Err("modal/grid domain N>3K")}for &x in c.iter().flatten(){real(x,-16.,16.)?;if x!=0.&&x.abs()<1e-100{return Err("initial mode amplitude under resolution")}}Ok(())}
fn coeff(c:&[Sample],k:isize)->Sample{if k==0||k.abs()>c.len() as isize{[0.,0.]}else if k>0{c[k as usize-1]}else{let [x,y]=c[(-k)as usize-1];[x,-y]}}
fn inverse(c:&[Sample],n:usize,mode:Backend)->Res<(Vec<f64>,Vec<f64>,f64,f64,&'static str)>{
 let s=maxabs(c.iter().flatten().copied());if s==0.{return Ok((vec![0.;n],vec![0.;n],0.,0.,"none"))}
 let mut b=vec![[0.,0.];n];for(k,&[x,y])in c.iter().enumerate(){b[k+1]=[x/s,y/s];b[n-k-1]=[x/s,-y/s];}
 let t=radix2_fft_with_backend(&b,true,mode)?;Ok((t.values.iter().map(|p|p[0]*s).collect(),t.values.iter().map(|p|p[0]).collect(),s,maxabs(t.values.iter().map(|p|p[1]))*s,t.backend))
}
fn direct(c:&[Sample],k:isize)->Sample{let mut re=vec![];let mut im=vec![];let m=c.len() as isize;for p in -m..=m{let q=k-p;if p==0||q==0||q.abs()>m{continue}let[a,b]=coeff(c,p);let[x,y]=coeff(c,q);re.extend_from_slice(&prod(a,x));re.extend_from_slice(&prod(-b,y));im.extend_from_slice(&prod(a,y));im.extend_from_slice(&prod(b,x));}[sum(re),sum(im)]}
fn flux(c:&[Sample],normal:&[f64],scale:f64,n:usize,mode:Backend)->Res<(Vec<Sample>,usize)>{
 if scale==0.{return Ok((vec![[0.,0.];c.len()],0))}let f=radix2_fft_with_backend(&normal.iter().map(|x|[x*x,0.]).collect::<Vec<_>>(),false,mode)?.values;
 let mut conv=vec![];let mut count=0;let threshold=1e-8*2.*c.len() as f64;
 for k in 1..=c.len(){let[x,y]=f[k];let r=f[n-k];let a=0.5*sum(vec![x,r[0]]);let b=0.5*sum(vec![y,-r[1]]);let need_a=a.abs()<=threshold;let need_b=b.abs()<=threshold;let ex=if need_a||need_b{direct(c,k as isize)}else{[0.,0.]};count+=need_a as usize+need_b as usize;conv.push([if need_a{ex[0]}else{(a*scale)*scale},if need_b{ex[1]}else{(b*scale)*scale}]);}Ok((conv,count))
}
fn energy(c:&[Sample],nu:f64)->(f64,f64,f64,bool){
 let scale=maxabs(c.iter().flatten().copied());if scale==0.{return (0.,0.,0.,false)}
 let sq=c.iter().map(|&[x,y]|sum(prod(x/scale,x/scale).iter().chain(prod(y/scale,y/scale).iter()).copied())).collect::<Vec<_>>();
 let en=sum(sq.iter().copied());let mut terms=vec![];for(i,&v)in sq.iter().enumerate(){terms.extend_from_slice(&prod(((i+1)*(i+1))as f64,v));}let dn=sum(terms);
 let e=(en*scale)*scale;let d=((2.*nu*dn)*scale)*scale;let tail=&c[2*c.len()/3..];let ts=maxabs(tail.iter().flatten().copied());let ratio=ts/scale;let mut t=vec![];if ts>0.{for &v in tail.iter().flatten(){t.extend_from_slice(&prod(v/ts,v/ts));}}let tn=sum(t);let tf=(tn/en*ratio)*ratio;
 (e,d,tf,e==0.||(nu>0.&&d==0.)||(ts>0.&&tf==0.))
}
fn energy_derivative(c:&[Sample],d:&[Sample])->f64{
 let scale=maxabs(c.iter().flatten().copied());let ds=maxabs(d.iter().flatten().copied());if scale==0.||ds==0.{return 0.}
 let mut t=vec![];for (&[x,y],&[a,b]) in c.iter().zip(d){if scale<1e-150||ds<1e-150{t.extend_from_slice(&prod(x/scale,a/ds));t.extend_from_slice(&prod(y/scale,b/ds));}else{t.extend_from_slice(&prod(2.*x,a));t.extend_from_slice(&prod(2.*y,b));}}
 let z=sum(t);if scale<1e-150||ds<1e-150{((2.*z)*scale)*ds}else{z}
}
#[derive(Debug,Clone)]pub struct State{pub fft_calls:usize,pub backend:&'static str,pub derivative:Vec<Sample>,pub convolution:Vec<Sample>,pub direct_components:usize,pub fluctuation:Vec<f64>,pub imaginary_residual:f64,pub peak_fluctuation:f64,pub fluctuation_energy:f64,pub dissipation:f64,pub tail_fraction:f64,pub energy_underflow:bool,pub energy_derivative:f64,pub energy_balance_residual:f64}
fn state(mean:f64,c:&[Sample],n:usize,nu:f64,mode:Backend)->Res<State>{
 let(fluctuation,normal,scale,imaginary_residual,backend)=inverse(c,n,mode)?;let(conv,count)=flux(c,&normal,scale,n,mode)?;let peak_fluctuation=maxabs(fluctuation.iter().copied());let mut der=vec![];
 for(i,(&[x,y],&[a,b]))in c.iter().zip(&conv).enumerate(){let k=(i+1)as f64;let(mut re,mut im)=(vec![],vec![]);for v in prod(mean,k).iter().copied(){re.extend_from_slice(&prod(v,y));}re.extend_from_slice(&prod(0.5*k,b));for v in prod(nu,-k*k).iter().copied(){re.extend_from_slice(&prod(v,x));}for v in prod(mean,-k).iter().copied(){im.extend_from_slice(&prod(v,x));}im.extend_from_slice(&prod(-0.5*k,a));for v in prod(nu,-k*k).iter().copied(){im.extend_from_slice(&prod(v,y));}let p=[sum(re),sum(im)];der.push(p);}
 let(e,diss,tail,underflow)=energy(c,nu);let actual=energy_derivative(c,&der);
 Ok(State{fft_calls:if scale==0.{0}else{2},backend,derivative:der,convolution:conv,direct_components:count,fluctuation,imaginary_residual,peak_fluctuation,fluctuation_energy:e,dissipation:diss,tail_fraction:tail,energy_underflow:underflow,energy_derivative:actual,energy_balance_residual:sum(vec![actual,diss])})
}
pub fn spectral_burgers_rhs(mean:f64,modes:&[Sample],n:usize,nu:f64)->Res<State>{spectral_burgers_rhs_with_backend(mean,modes,n,nu,Backend::Scalar)}
pub fn spectral_burgers_rhs_with_backend(mean:f64,modes:&[Sample],n:usize,nu:f64,backend:Backend)->Res<State>{checked(mean,modes,n,nu)?;if backend==Backend::Simd&&!radix2_fft::simd_available(){return Err("AVX unavailable")}state(mean,modes,n,nu,backend)}
fn allowed(c:&[Sample],mean:f64,nu:f64,dt:f64,s:&State)->bool{let k=c.len()as f64;let mut adv=vec![-0.25];let mut visc=vec![-0.5];for v in prod(dt,k).iter().copied(){adv.extend_from_slice(&prod(v,mean.abs()));adv.extend_from_slice(&prod(v,s.peak_fluctuation));}for v in prod(dt,nu).iter().copied(){visc.extend_from_slice(&prod(v,k*k));}c.iter().flatten().all(|x|x.is_finite()&&x.abs()<=16.)&&s.peak_fluctuation<=128.&&sum(adv)<=0.&&sum(visc)<=0.}
fn add(c:&[Sample],d:&[Sample],h:f64)->Vec<Sample>{c.iter().zip(d).map(|(p,q)|[sum(vec![p[0],prod(h,q[0])[0],prod(h,q[0])[1]]),sum(vec![p[1],prod(h,q[1])[0],prod(h,q[1])[1]])]).collect()}
fn final_step(c:&[Sample],a:&[Sample],b:&[Sample],d:&[Sample],e:&[Sample],dt:f64)->Vec<Sample>{c.iter().enumerate().map(|(i,p)|{let mut out=[0.;2];for j in 0..2{let mut t=vec![p[j]];for(k,q)in [a,b,d,e].iter().enumerate(){t.extend_from_slice(&prod(dt*if k==1||k==2{1./3.}else{1./6.},q[i][j]));}out[j]=sum(t);}out}).collect()}
fn samples(mean:f64,fluct:&[f64])->(Vec<f64>,f64){let v=fluct.iter().map(|x|sum(vec![mean,*x])).collect::<Vec<_>>();let scale=maxabs(fluct.iter().copied());let vis=if scale==0.{0.}else{maxabs(v.iter().zip(fluct).map(|(&x,&f)|sum(vec![x,-mean,-f])))/scale};(v,vis)}
#[derive(Debug)]pub struct Frame{pub step:usize,pub time:f64,pub modes:Vec<Sample>,pub fluctuation_energy:f64,pub dissipation:f64,pub tail_fraction:f64,pub energy_underflow:bool,pub energy_balance_residual:f64,pub peak_fluctuation:f64}
fn frame(k:usize,c:&[Sample],s:&State,dt:f64)->Frame{Frame{step:k,time:k as f64*dt,modes:c.to_vec(),fluctuation_energy:s.fluctuation_energy,dissipation:s.dissipation,tail_fraction:s.tail_fraction,energy_underflow:s.energy_underflow,energy_balance_residual:s.energy_balance_residual,peak_fluctuation:s.peak_fluctuation}}
#[derive(Debug)]pub struct Solution{pub resolved:bool,pub reason:Option<&'static str>,pub accepted_steps:usize,pub time:f64,pub mean:f64,pub modes:Vec<Sample>,pub frames:Vec<Frame>,pub state:State,pub values:Vec<f64>,pub sample_visibility:f64,pub fft_calls:usize,pub direct_components_total:usize,pub backend:&'static str}
pub fn spectral_burgers_solve(mean:f64,modes:&[Sample],n:usize,nu:f64,dt:f64,steps:usize,record_every:usize)->Res<Solution>{spectral_burgers_solve_with_backend(mean,modes,n,nu,dt,steps,record_every,Backend::Scalar)}
pub fn spectral_burgers_solve_with_backend(mean:f64,modes:&[Sample],n:usize,nu:f64,dt:f64,steps:usize,record_every:usize,mode:Backend)->Res<Solution>{
 checked(mean,modes,n,nu)?;real(dt,1e-12,0.1)?;if steps>512||record_every<1||record_every>512{return Err("step count domain")}if mode==Backend::Simd&&!radix2_fft::simd_available(){return Err("AVX unavailable")}
 let mut c=modes.to_vec();let mut s=state(mean,&c,n,nu,mode)?;let mut accepted=0;let mut reason=None;let mut frames=vec![frame(0,&c,&s,dt)];let mut transforms=s.fft_calls;let mut count=s.direct_components;
 for i in 0..steps{
  if !allowed(&c,mean,nu,dt,&s){reason=Some("practical step/scale limit");break}
  let a=&s.derivative;let bc=add(&c,a,dt/2.);let b=state(mean,&bc,n,nu,mode)?;transforms+=b.fft_calls;count+=b.direct_components;if !allowed(&bc,mean,nu,dt,&b){reason=Some("practical stage limit");break}
  let dc=add(&c,&b.derivative,dt/2.);let d=state(mean,&dc,n,nu,mode)?;transforms+=d.fft_calls;count+=d.direct_components;if !allowed(&dc,mean,nu,dt,&d){reason=Some("practical stage limit");break}
  let ec=add(&c,&d.derivative,dt);let e=state(mean,&ec,n,nu,mode)?;transforms+=e.fft_calls;count+=e.direct_components;if !allowed(&ec,mean,nu,dt,&e){reason=Some("practical stage limit");break}
  let next=final_step(&c,a,&b.derivative,&d.derivative,&e.derivative,dt);let q=state(mean,&next,n,nu,mode)?;transforms+=q.fft_calls;count+=q.direct_components;if !allowed(&next,mean,nu,dt,&q){reason=Some("practical final stage limit");break}
  c=next;s=q;accepted=i+1;if accepted%record_every==0||accepted==steps{frames.push(frame(accepted,&c,&s,dt));}
 }
 if frames.last().unwrap().step!=accepted{frames.push(frame(accepted,&c,&s,dt));}let(values,sample_visibility)=samples(mean,&s.fluctuation);let backend=s.backend;
 Ok(Solution{resolved:accepted==steps,reason,accepted_steps:accepted,time:accepted as f64*dt,mean,modes:c,frames,state:s,values,sample_visibility,fft_calls:transforms,direct_components_total:count,backend})
}
#[cfg(test)]mod tests{use super::*;#[test]fn sine(){let mut c=vec![[0.,0.];8];c[0]=[0.,-0.5];let r=spectral_burgers_rhs(0.,&c,32,0.01).unwrap();assert_eq!(r.derivative[0],[0.,0.005]);assert!((r.derivative[1][1]-0.25).abs()<1e-15);let z=spectral_burgers_solve(0.,&c,32,0.01,0.01,20,10).unwrap();assert!(z.resolved);assert!((z.state.fluctuation_energy-0.24899189650247233).abs()<1e-12);assert_eq!(z.fft_calls,162);}}
#[cfg(test)]mod reference_tests{
 use super::*;
 fn arr(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn pairs(s:&str)->Vec<Sample>{arr(s).chunks_exact(2).map(|p|[p[0],p[1]]).collect()}
 fn flat(c:&[Sample])->Vec<f64>{c.iter().flatten().copied().collect()}
 fn near(a:&[f64],b:&[f64],scale:f64,tol:f64){assert_eq!(a.len(),b.len());let er=maxabs(a.iter().zip(b).map(|(&x,&y)|x-y));assert!(er<=tol*scale.max(1e-300),"error {} scale {}",er,scale);}
 #[test]fn references(){let mut count=0;for p in std::fs::read_dir("tests/fixtures").unwrap(){let p=p.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("burgers-spectral-"){continue}
 for line in std::fs::read_to_string(p).unwrap().lines(){let q=line.split('|').collect::<Vec<_>>();let m:f64=q[1].parse().unwrap();let n:usize=q[2].parse().unwrap();let nu:f64=q[3].parse().unwrap();count+=1;
 if q[0]=="R"{let c=pairs(q[4]);let conv=arr(q[5]);let r=arr(q[6]);let en=arr(q[7]);let z=spectral_burgers_rhs(m,&c,n,nu).unwrap();near(&flat(&z.convolution),&conv,maxabs(conv.iter().copied()).max(maxabs(flat(&c)).powi(2)),5e-10);near(&flat(&z.derivative),&r,maxabs(r.iter().copied()).max(maxabs(flat(&c)).powi(2)),5e-10);near(&[z.fluctuation_energy,z.dissipation],&en[..2],maxabs(en[..2].iter().copied()),5e-10);near(&[z.tail_fraction],&en[2..],1.,5e-10);let mass=2.*c.iter().zip(&z.derivative).map(|(&[x,y],&[a,b])|(x*a).abs()+(y*b).abs()).sum::<f64>();assert!(z.energy_balance_residual.abs()<=5e-10*mass.max(z.dissipation).max(1e-300));}
 else{let dt=q[4].parse().unwrap();let steps=q[5].parse().unwrap();let record=q[6].parse().unwrap();let c=pairs(q[7]);let expected=arr(q[8]);let en=arr(q[9]);let z=spectral_burgers_solve(m,&c,n,nu,dt,steps,record).unwrap();assert!(z.resolved,"{:?}",z.reason);assert_eq!(z.accepted_steps,steps);assert_eq!(z.mean,m);near(&flat(&z.modes),&expected,maxabs(expected.iter().copied()),5e-10);near(&[z.state.fluctuation_energy,z.state.dissipation],&en[..2],maxabs(en[..2].iter().copied()),5e-10);near(&[z.state.tail_fraction],&en[2..],1.,5e-10);assert_eq!(z.frames.last().unwrap().step,steps);}
 }}assert_eq!(count,96);}
 #[test]fn analytic(){let(k,n,m,a,dt,steps)=(16,64,0.2,0.8,0.005,50);let t=dt*steps as f64;let mut c=vec![[0.,0.];k];c[0]=[0.,-a/2.];let z=spectral_burgers_solve(m,&c,n,0.,dt,steps,10).unwrap();assert!(z.resolved);assert_eq!(z.mean,m);
 let expected=(0..n).map(|i|{let x=std::f64::consts::TAU*i as f64/n as f64;let mut y=x-m*t;for _ in 0..12{y-=(y+t*a*y.sin()-x+m*t)/(1.+t*a*y.cos());}m+a*y.sin()}).collect::<Vec<_>>();near(&z.values,&expected,1.,2e-7);
 let mut p=vec![[0.,0.];8];p[7]=[0.1,-0.2];let v=spectral_burgers_solve(0.5,&p,32,0.2,0.005,20,5).unwrap();let phase=-0.4f64;let decay=(-1.28f64).exp();assert!(v.resolved);near(&v.modes[7],&[decay*(0.1*phase.cos()+0.2*phase.sin()),decay*(0.1*phase.sin()-0.2*phase.cos())],0.2,5e-7);}
 #[test]fn guards(){let z=spectral_burgers_solve(4.,&[[0.,0.]],8,0.,0.0625,3,2).unwrap();assert!(z.resolved);assert_eq!(z.fft_calls,0);assert_eq!(z.direct_components_total,0);assert_eq!(z.values,vec![4.;8]);assert_eq!(spectral_burgers_solve(4.,&[[0.,0.]],8,0.,0.06250000000000001,1,1).unwrap().accepted_steps,0);
 let c=[[0.,0.125],[0.11366217835321021,0.06753778823351747],[-0.09460031191349103,-0.0520183545683928],[-0.03492693727486573,-0.12374906207505568]];let dt=0.09597407264994287;let z=spectral_burgers_solve(0.,&c,16,0.,dt,5,5).unwrap();let p=spectral_burgers_solve(0.,&c,16,0.,dt,2,5).unwrap();assert!(!z.resolved);assert_eq!(z.accepted_steps,2);assert_eq!(z.modes,p.modes);assert_eq!(z.frames.last().unwrap().step,2);
 let mut hi=vec![[0.,0.];128];hi[127]=[0.1,0.];for &(m,nu) in &[(f64::from_bits(1),0.),(0.,f64::from_bits(1)),(f64::MIN_POSITIVE,0.),(0.,f64::MIN_POSITIVE)]{assert!(spectral_burgers_rhs(m,&hi,512,nu).is_err());}near(&spectral_burgers_rhs(1e-100,&hi,512,1e-100).unwrap().derivative[127],&[-1.6384e-97,-1.28e-99],1.6384e-97,2e-15);
 assert!(spectral_burgers_rhs(0.,&[[1e-101,0.]],8,0.).is_err());assert!(spectral_burgers_rhs(0.,&[[0.,0.];3],8,0.).is_err());assert!(spectral_burgers_rhs(0.,&[[0.,0.]],usize::MAX,0.).is_err());let tiny=spectral_burgers_solve(1.,&[[1e-100,0.]],8,0.,0.001,1,1).unwrap();assert!(tiny.resolved);assert_eq!(tiny.sample_visibility,1.);assert_eq!(tiny.values,vec![1.;8]);}
 #[test]fn actual_simd_solver_parity(){let k=32;let c=(1..=k).map(|i|[0.005*(i as f64*0.4).sin(),0.004*(i as f64*0.2).cos()]).collect::<Vec<_>>();let a=spectral_burgers_solve_with_backend(0.2,&c,128,0.01,0.001,16,4,Backend::Scalar).unwrap();let b=spectral_burgers_solve_with_backend(0.2,&c,128,0.01,0.001,16,4,Backend::Auto).unwrap();assert!(a.resolved&&b.resolved);assert_eq!(a.fft_calls,b.fft_calls);assert_eq!(a.direct_components_total,b.direct_components_total);near(&flat(&a.modes),&flat(&b.modes),1.,1e-14);assert_eq!(b.backend,if radix2_fft::simd_available(){"avx"}else{"scalar"});if radix2_fft::simd_available(){let c=spectral_burgers_solve_with_backend(0.2,&c,128,0.01,0.001,16,4,Backend::Simd).unwrap();assert_eq!(c.backend,"avx");assert_eq!(b.modes,c.modes);}}
}

#[cfg(test)]mod decayed_mode_test{use super::*;#[test]fn decayed_mode(){let mut c=vec![[0.,0.];16];c[15]=[1e-100,0.];let z=spectral_burgers_solve(0.,&c,64,1.,0.001953125,286,286).unwrap();assert!(z.resolved);assert_eq!(z.state.fluctuation_energy,0.);assert!(z.state.energy_underflow);assert_eq!(z.state.tail_fraction,1.);assert_eq!(z.state.dissipation,3.95e-322);assert_eq!(z.state.energy_derivative,-z.state.dissipation);assert_eq!(z.state.energy_balance_residual,0.);assert!(z.frames.last().unwrap().energy_underflow);assert!((z.modes[15][0]/8.811771854856349e-163-1.).abs()<2e-12);}}
