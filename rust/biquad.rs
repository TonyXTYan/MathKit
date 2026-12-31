// Bounded calibrated biquad sections, see docs/calibrated-biquad.md.
#[path="signals.rs"] mod signals;
use std::f64::consts::PI;
type Checked<T>=Result<T,&'static str>;
#[derive(Clone,Copy,Debug,PartialEq)] pub enum Kind {Lowpass,Highpass,Bandpass,Notch}
pub type Spec=(Kind,f64,f64);
#[derive(Debug)] pub struct Biquad {pub kind:Kind,pub f0:f64,pub q:f64,pub b:[f64;3],pub a1:f64,pub a2:f64,pub rho:f64,pub rho_bound:f64}
fn bound(x:f64,l:f64,h:f64)->Checked<f64>{if x.is_finite()&&x>=l&&x<=h{Ok(x)}else{Err("Bounded real required")}}
fn count(n:usize,l:usize,h:usize)->Checked<usize>{if n>=l&&n<=h{Ok(n)}else{Err("Bounded integer required")}}
fn sum(xs:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0_f64,0_f64);for v in xs{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}s+c}
fn half(f:f64)->(f64,f64){((PI*f).sin(),(PI*(0.5-f)).sin())}
fn pair(f:f64)->(f64,f64){let(s,c)=half(f.abs());(2.*c*c-1.,if f==0.{0.}else{f.signum()*2.*s*c})}
pub fn biquad(kind:Kind,f0:f64,q:f64)->Checked<Biquad>{
 let f0=bound(f0,0.005,0.495)?;let q=bound(q,0.25,16.)?;let(s,c)=half(f0);let cos0=2.*c*c-1.;let alpha=s*c/q;let d=1.+alpha;
 let a1=-2.*cos0/d;let a2=(1.-alpha)/d;
 let b=match kind{Kind::Lowpass=>[s*s/d,2.*s*s/d,s*s/d],Kind::Highpass=>[c*c/d,-2.*c*c/d,c*c/d],Kind::Bandpass=>[alpha/d,0.,-alpha/d],Kind::Notch=>[1./d,a1,1./d]};
 let delta=a1*a1-4.*a2;let rho=if delta<0.{a2.sqrt()}else{(a1.abs()+delta.sqrt())/2.};
 if !(rho>=0.&&rho+1e-12<1.){return Err("Unresolved pole stability");}
 let rho_bound=rho.max((a1.abs()+(delta+64.*f64::EPSILON).max(0.).sqrt())/2.)+1e-12;
 if !(rho_bound<1.){return Err("Unresolved pole bound");}
 Ok(Biquad{kind,f0,q,b,a1,a2,rho,rho_bound})
}
fn sections(s:&[Spec])->Checked<Vec<Biquad>>{count(s.len(),1,8)?;s.iter().map(|&(k,f,q)|biquad(k,f,q)).collect()}
fn run(x:&[f64],c:&Biquad)->Checked<Vec<f64>>{let(mut x1,mut x2,mut y1,mut y2)=(0.,0.,0.,0.);let mut out=Vec::with_capacity(x.len());
 for &v in x{let y=sum([c.b[0]*v,c.b[1]*x1,c.b[2]*x2,-c.a1*y1,-c.a2*y2].iter().copied());if !y.is_finite()||y.abs()>1e110{return Err("Filter output outside range");}out.push(y);x2=x1;x1=v;y2=y1;y1=y;}Ok(out)}
pub fn filter_cascade(x:&[f64],s:&[Spec])->Checked<Vec<f64>>{count(x.len(),1,32768)?;let mut v:Vec<_>=x.iter().map(|&x|bound(x,-1e100,1e100)).collect::<Checked<_>>()?;for c in sections(s)?{v=run(&v,&c)?;}Ok(v)}
#[derive(Debug)] pub struct Response{pub re:f64,pub im:f64,pub magnitude:f64,pub phase:Option<f64>,pub group_delay:Option<f64>}
pub fn biquad_response(kind:Kind,f0:f64,q:f64,f:f64)->Checked<Response>{
 let c=biquad(kind,f0,q)?;let f=bound(f,-0.5,0.5)?;if f!=0.&&f.abs()<1e-150{return Err("Underresolved frequency");}
 let u=f.abs();let(s,t)=half(u);let(co,si)=pair(f);let(s0,t0)=half(c.f0);let alpha=s0*t0/c.q;
 let diff=-2.*(PI*(u+c.f0)).sin()*(PI*(u-c.f0)).sin();let dr=2.*diff;let di=2.*alpha*si;let norm=dr*dr+di*di;
 let(nr,ni)=match kind{Kind::Lowpass=>(4.*s0*s0*t*t,0.),Kind::Highpass=>(-4.*t0*t0*s*s,0.),Kind::Bandpass=>(0.,2.*alpha*si),Kind::Notch=>(2.*diff,0.)};
 let re=(nr*dr+ni*di)/norm;let im=(ni*dr-nr*di)/norm;let magnitude=re.hypot(im);let zero=nr==0.&&ni==0.;
 Ok(Response{re,im,magnitude,phase:if zero{None}else{Some(im.atan2(re))},group_delay:if zero{None}else{Some((dr*(2.*alpha*co)-di*(-2.*si))/norm)}})
}
pub fn cascade_response(s:&[Spec],f:f64)->Checked<Response>{let(mut re,mut im,mut delay,mut defined)=(1_f64,0_f64,0_f64,true);
 for c in sections(s)?{let r=biquad_response(c.kind,c.f0,c.q,f)?;let x=re*r.re-im*r.im;im=re*r.im+im*r.re;re=x;if let Some(d)=r.group_delay{delay+=d}else{defined=false}}
 let magnitude=re.hypot(im);defined &= magnitude!=0.;Ok(Response{re,im,magnitude,phase:if defined{Some(im.atan2(re))}else{None},group_delay:if defined{Some(delay)}else{None}})}
#[derive(Debug)] pub struct Metrics{pub impulse:Vec<f64>,pub noise_gain:f64,pub noise_gain_upper:f64,pub tail_l1:f64,pub tail_energy:f64,pub settled:bool,pub enbw_unit_cycles:f64,pub enbw_unit_cycles_upper:f64}
pub fn biquad_metrics(kind:Kind,f0:f64,q:f64,n:usize,tolerance:f64)->Checked<Metrics>{let c=biquad(kind,f0,q)?;count(n,3,32768)?;bound(tolerance,1e-12,1.)?;
 let mut x=vec![0.;n+1];x[0]=1.;let mut h=run(&x,&c)?;let energy=sum(h[..n].iter().map(|x|x*x));let rho=c.rho_bound;let k=h[n].abs()+rho*h[n-1].abs();let r=rho*rho;let l1=k/(1.-rho).powi(2);let l2=k*k*(1.+r)/(1.-r).powi(3);h.truncate(n);
 Ok(Metrics{impulse:h,noise_gain:energy,noise_gain_upper:energy+l2,tail_l1:l1,tail_energy:l2,settled:l1<=tolerance,enbw_unit_cycles:energy/2.,enbw_unit_cycles_upper:(energy+l2)/2.})}
#[derive(Debug)] pub struct Quad{pub x:f64,pub y:f64,pub amplitude:f64,pub phase:Option<f64>}
#[derive(Debug)] pub struct FilteredLockIn{pub mixed_x:Vec<f64>,pub mixed_y:Vec<f64>,pub coherent:signals::Quadrature,pub filtered:Vec<Quad>}
pub fn filtered_lock_in(x:&[f64],f:f64,phase:f64,s:&[Spec])->Checked<FilteredLockIn>{
 let cs=sections(s)?;if f==0.||f.abs()==0.5{return Err("Quadrature calibration excludes DC/Nyquist");}if cs.iter().any(|c|c.kind!=Kind::Lowpass){return Err("Lock-in requires unit-DC low-pass sections");}
 let r=signals::lock_in(x,f,phase,1.)?;let mut a=r.mixed_x.clone();let mut b=r.mixed_y.clone();for c in cs{a=run(&a,&c)?;b=run(&b,&c)?;}
 let filtered=a.into_iter().zip(b).map(|(x,y)|Quad{x,y,amplitude:x.hypot(y),phase:if x==0.&&y==0.{None}else{Some(y.atan2(x))}}).collect();
 Ok(FilteredLockIn{mixed_x:r.mixed_x,mixed_y:r.mixed_y,coherent:r.coherent,filtered})}
#[cfg(test)] mod tests{use super::*;
fn near(x:f64,y:f64,t:f64){assert!((x-y).abs()<=t*y.abs().max(1.),"{} != {}",x,y)}
#[test] fn fixture(){for row in include_str!("../tests/fixtures-biquad.txt").lines(){let v:Vec<_>=row.split_whitespace().collect();let n=|i:usize|v[i].parse::<f64>().unwrap();let k=match v[0]{"lowpass"=>Kind::Lowpass,"highpass"=>Kind::Highpass,"bandpass"=>Kind::Bandpass,_=>Kind::Notch};let r=biquad_response(k,n(1),n(2),n(3)).unwrap();
assert!((r.re-n(4)).hypot(r.im-n(5))<=1e-10*n(4).hypot(n(5)).max(1e-290),"{}",row);if v[6]=="null"{assert_eq!(r.phase,None);assert_eq!(r.group_delay,None)}else{near(r.group_delay.unwrap(),n(6),1e-9)}}}
#[test] fn calibration(){let s=(Kind::Lowpass,0.025,0.707);let m=biquad_metrics(s.0,s.1,s.2,2048,1e-6).unwrap();assert!(m.settled);near(m.noise_gain,m.impulse.iter().map(|x|x*x).sum(),1e-10);
near(*filter_cascade(&vec![1.;2048],&[s,s]).unwrap().last().unwrap(),1.,1e-10);
let r=biquad_response(s.0,s.1,s.2,0.1).unwrap();near(cascade_response(&[s,s],0.1).unwrap().group_delay.unwrap(),2.*r.group_delay.unwrap(),1e-10);
let x:Vec<_>=(0..2048).map(|j|2.*(2.*PI*0.125*j as f64+0.3).cos()).collect();let l=filtered_lock_in(&x,0.125,0.,&[s,s]).unwrap();near(l.coherent.x,2.*0.3_f64.cos(),1e-10);near(l.coherent.y,2.*0.3_f64.sin(),1e-10);near(l.filtered.last().unwrap().amplitude,2.,1e-4);
let x:Vec<_>=(0..2048).map(|j|(2.*PI*(0.125+1./256.)*j as f64).cos()).collect();let l=filtered_lock_in(&x,0.125,0.,&[s,s]).unwrap();near((l.filtered[1600].phase.unwrap()-l.filtered[1536].phase.unwrap()).cos(),0.,1e-3);
assert!(biquad_response(Kind::Notch,0.1,16.,f64::from_bits(0.1_f64.to_bits()+1)).unwrap().magnitude>0.);
assert!(biquad(Kind::Lowpass,0.001,1.).is_err());assert!(filter_cascade(&[1.],&[]).is_err());assert!(biquad_metrics(s.0,s.1,s.2,2,1e-6).is_err());assert!(filtered_lock_in(&[1.],0.,0.,&[s]).is_err());}}
