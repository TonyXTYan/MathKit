//! Bounded analytic references, not outward-rounded floating point certificates.
const MIN:f64=f64::MIN_POSITIVE;
const EPS:f64=f64::EPSILON;
type Err=String;
fn real(x:f64,lo:f64,hi:f64)->Result<f64,Err>{if !x.is_finite()||x<lo||x>hi{Err("bounded real".into())}else{Ok(if x==0.0{0.0}else{x})}}
fn kind(f:&str)->Result<(),Err>{if ["sin","cos","exp"].contains(&f){Ok(())}else{Err("elementary function".into())}}
fn sum2(a:f64,b:f64)->(f64,f64){let s=a+b;let z=s-a;(s,(a-(s-z))+(b-z))}
fn sum(values:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0.0,0.0);for v in values{let(t,e)=sum2(s,v);s=t;c+=e;}s+c}
fn normal(x:f64)->Result<f64,Err>{if x!=0.0&&x.abs()<MIN{Err("subnormal result unresolved".into())}else{Ok(if x==0.0{0.0}else{x})}}
fn log_bound(log:Option<f64>)->Option<f64>{match log{None=>Some(0.0),Some(x) if x<MIN.ln()=>None,Some(x)=>Some(x.exp())}}
#[derive(Debug,PartialEq)] pub struct Integral{pub value:f64,pub relative_resolved:bool}
pub fn elementary_integral(f:&str,a:f64,b:f64)->Result<Integral,Err>{
 kind(f)?;let(mut a,mut b)=(real(a,-40.0,40.0)?,real(b,-40.0,40.0)?);
 if a==b{return Ok(Integral{value:0.0,relative_resolved:true})}
 let sign=if a<b{1.0}else{-1.0};if sign<0.0{std::mem::swap(&mut a,&mut b);}
 let(w,we)=sum2(b,-a);let(mid2,me)=sum2(a,b);let(m,e,h,he)=(mid2/2.0,me/2.0,w/2.0,we/2.0);
 if w<MIN{return Err("interval width unresolved".into())}
 let half=h+he;let sinc=if half==0.0{1.0}else{(h.sin()*he.cos()+h.cos()*he.sin())/half};let sinhc=if half==0.0{1.0}else{(h.sinh()*he.cosh()+h.cosh()*he.sinh())/half};
 let sm=m.sin()*e.cos()+m.cos()*e.sin();let cm=m.cos()*e.cos()-m.sin()*e.sin();
 let center=if f=="sin"{sm}else if f=="cos"{cm}else{m.exp()*e.exp()};let factor=if f=="exp"{sinhc}else{sinc};
 let v=sign*((w*center)*factor+we*center*factor);let structural=f=="sin"&&a==-b;
 let resolved=structural||f=="exp"||(center.abs()>64.0*EPS/1e-6&&factor.abs()>64.0*EPS/1e-6);
 if v==0.0&&!structural&&resolved{return Err("nonzero integral under-resolved".into())}
 Ok(Integral{value:normal(v)?,relative_resolved:resolved})
}
#[derive(Debug,PartialEq)] pub struct Washer{pub quadratic_mean:f64,pub volume:f64}
pub fn affine_washer_volume(length:f64,outer:[f64;2],inner:[f64;2])->Result<Washer,Err>{
 let l=real(length,0.0,1e90)?;let r=[real(inner[0],0.0,1e90)?,real(inner[1],0.0,1e90)?];let big=[real(outer[0],0.0,1e90)?,real(outer[1],0.0,1e90)?];
 if (0..2).any(|i|big[i]<r[i]){return Err("crossed radii".into())}
 if [l,big[0],big[1],r[0],r[1]].iter().any(|&x|x!=0.0&&x<1e-90){return Err("scale unresolved".into())}
 let d=[big[0]-r[0],big[1]-r[1]];let s=[big[0]+r[0],big[1]+r[1]];
 let mean=(d[0]*s[0]+(d[0]*s[1]+d[1]*s[0])/2.0+d[1]*s[1])/3.0;
 Ok(Washer{quadratic_mean:mean,volume:std::f64::consts::PI*(l*mean)})
}
#[derive(Debug,PartialEq)] pub struct Improper{pub partial:f64,pub converges:bool,pub total:Option<f64>,pub tail:Option<f64>}
pub fn power_improper_integral(p:f64,r:f64)->Result<Improper,Err>{
 let p=real(p,-16.0,16.0)?;let r=real(r,1.0,1e12)?;let d=1.0-p;let l=r.ln();let converges=p>1.0;
 Ok(Improper{partial:if d==0.0{l}else{(d*l).exp_m1()/d},converges,total:if converges{Some(1.0/(p-1.0))}else{None},tail:if converges{Some((d*l).exp()/(p-1.0))}else{None}})
}
#[derive(Debug,PartialEq)] pub struct Taylor{pub value:f64,pub reference:f64,pub degree:usize,pub terms:Vec<f64>,pub log_remainder_bound:Option<f64>,pub remainder_bound:Option<f64>,pub roundoff_indicator:f64,pub relative_resolved:bool}
pub fn elementary_taylor(f:&str,x:f64,n:usize)->Result<Taylor,Err>{
 kind(f)?;let x=real(x,-8.0,8.0)?;if n>64||x!=0.0&&x.abs()<1e-140{return Err("argument/order unresolved".into())}
 let(mut t,mut lf)=(1.0,0.0);let mut terms=Vec::with_capacity(n+1);
 for k in 0..=n{if k>0{t*=x/(k as f64)}terms.push(if f=="exp"{t}else if f=="sin"{if k%2==0{0.0}else if k%4==1{t}else{-t}}else{if k%2==1{0.0}else if k%4==0{t}else{-t}});lf+=((k+1) as f64).ln();}
 let value=sum(terms.iter().copied());let mass=sum(terms.iter().map(|t|t.abs()));
 let log=if x==0.0{None}else{Some(((n+1)as f64)*x.abs().ln()-lf+if f=="exp"{x.max(0.0)}else{0.0})};
 Ok(Taylor{value:normal(value)?,reference:if f=="sin"{x.sin()}else if f=="cos"{x.cos()}else{x.exp()},degree:n,terms,log_remainder_bound:log,remainder_bound:log_bound(log),roundoff_indicator:64.0*EPS*mass,relative_resolved:value.abs()>64.0*EPS*mass/1e-6||mass==0.0})
}
#[derive(Debug,PartialEq)] pub struct Harmonic{pub partial:f64,pub limit:f64,pub remainder_bound:f64,pub remainder_sign:i32}
pub fn alternating_harmonic(n:usize)->Result<Harmonic,Err>{
 if !(1..=4096).contains(&n){return Err("bounded integer".into())}
 Ok(Harmonic{partial:sum((0..n).map(|i|(if i%2==1{-1.0}else{1.0})/((i+1)as f64))),limit:std::f64::consts::LN_2,remainder_bound:1.0/((n+1)as f64),remainder_sign:if n%2==1{-1}else{1}})
}
#[derive(Debug,PartialEq)] pub struct Flat{pub value:Option<f64>,pub log_value:Option<f64>,pub taylor:f64,pub positive:bool}
pub fn flat_taylor_counterexample(x:f64)->Result<Flat,Err>{
 let x=real(x,-2.0,2.0)?;if x==0.0{return Ok(Flat{value:Some(0.0),log_value:None,taylor:0.0,positive:false})}if x.abs()<1e-140{return Err("argument scale unresolved".into())}
 let z=1.0/x;let log=Some(-(z*z));Ok(Flat{value:log_bound(log),log_value:log,taylor:0.0,positive:true})
}
#[derive(Debug,PartialEq)] pub struct Geometric{pub partial:f64,pub converges:bool,pub total:Option<f64>,pub tail:Option<f64>,pub log_abs_tail:Option<f64>}
pub fn geometric_series(r:f64,n:usize)->Result<Geometric,Err>{
 let r=real(r,-2.0,2.0)?;if !(1..=128).contains(&n){return Err("bounded integer".into())}
 if r==0.0{return Ok(Geometric{partial:1.0,converges:true,total:Some(1.0),tail:Some(0.0),log_abs_tail:None})}
 if r==1.0{return Ok(Geometric{partial:n as f64,converges:false,total:None,tail:None,log_abs_tail:None})}
 let a=(n as f64)*r.abs().ln();let negative=r<0.0&&n%2==1;let numerator=if negative{1.0+a.exp()}else{-a.exp_m1()};let partial=numerator/(1.0-r);
 let converges=r.abs()<1.0;let lr=if converges{Some(a-(-r).ln_1p())}else{None};let tail=if converges{log_bound(lr)}else{None};
 Ok(Geometric{partial:if partial==0.0{0.0}else{partial},converges,total:if converges{Some(1.0/(1.0-r))}else{None},tail:tail.map(|t|if negative{-t}else{t}),log_abs_tail:lr})
}
#[cfg(test)] mod tests{
use super::*;
fn close(a:Option<f64>,b:Option<f64>){
 match(a,b){(None,None)=>(),(Some(a),Some(b))=>assert!((a-b).abs()<=2e-12*b.abs().max(1e-300),"{} vs {}",a,b),_=>panic!("null mismatch {:?} {:?}",a,b)}
}
#[test]fn refs(){for line in include_str!("../tests/fixtures/elementary-calculus.txt").lines(){
 let p:Vec<_>=line.split('|').collect();let a:Vec<_>=p[1].split(',').collect();let b:Vec<Option<f64>>=p[2].split(',').map(|x|if x=="-"{None}else{Some(x.parse().unwrap())}).collect();
 let f=|i:usize|a[i].parse::<f64>().unwrap();let n=|i:usize|a[i].parse::<usize>().unwrap();
 match p[0]{
 "I"=>{let r=elementary_integral(a[0],f(1),f(2)).unwrap();close(Some(r.value),b[0]);},
 "V"=>{let r=affine_washer_volume(f(0),[f(1),f(2)],[f(3),f(4)]).unwrap();close(Some(r.quadratic_mean),b[0]);close(Some(r.volume),b[1]);},
 "P"=>{let r=power_improper_integral(f(0),f(1)).unwrap();close(Some(r.partial),b[0]);close(r.total,b[1]);close(r.tail,b[2]);},
 "T"=>{let r=elementary_taylor(a[0],f(1),n(2)).unwrap();let v=b[0].unwrap();assert!((r.value-v).abs()<=r.roundoff_indicator+2e-14*v.abs());close(r.log_remainder_bound,b[1]);close(Some(r.reference),b[2]);},
 "H"=>{let r=alternating_harmonic(n(0)).unwrap();close(Some(r.partial),b[0]);close(Some(r.limit),b[1]);close(Some(r.remainder_bound),b[2]);close(Some(r.remainder_sign as f64),b[3]);},
 "F"=>{let r=flat_taylor_counterexample(f(0)).unwrap();close(r.value,b[0]);close(r.log_value,b[1]);assert_eq!(r.positive,b[2]==Some(1.0));},
 "G"=>{let r=geometric_series(f(0),n(1)).unwrap();close(Some(r.partial),b[0]);close(r.total,b[1]);close(r.tail,b[2]);close(r.log_abs_tail,b[3]);},
 _=>panic!("unknown case")
 }
}}
#[test]fn guards(){
 for f in ["sin","cos"]{assert!(!elementary_integral(f,-32.053442346937864,-13.20388642539883).unwrap().relative_resolved)}
 close(Some(elementary_integral("cos",-32.053442346937864,-13.20388642539883).unwrap().value),Some(2.206626163859953e-13));
 assert!(!elementary_taylor("sin",std::f64::consts::PI,23).unwrap().relative_resolved);
 assert!(elementary_taylor("sin",std::f64::consts::PI,13).unwrap().relative_resolved);
 assert!(elementary_integral("cos",0.0,f64::from_bits(1)).is_err());assert!(affine_washer_volume(1.0,[1.0,0.0],[0.0,1.0]).is_err());assert!(power_improper_integral(17.0,1.0).is_err());assert!(elementary_taylor("sin",1.0,65).is_err());assert!(alternating_harmonic(0).is_err());assert!(geometric_series(2.1,1).is_err());assert!(flat_taylor_counterexample(1e-141).is_err());
}
}
