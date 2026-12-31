//! Exact bounded periodic layered scalar elliptic solution on [0,1].
pub type Rational=(i128,i128);
#[derive(Debug,Clone)]
pub struct Sample{pub x:Rational,pub value:Rational,pub effective_value:Rational,pub error:Rational,pub flux:Rational,pub resistance_primitive:Rational}
#[derive(Debug,Clone)]
pub struct Segment {pub period:usize,pub phase:usize,pub start:usize,pub end:usize,pub conductivity:i64,pub gradient_start:Rational,pub gradient_end:Rational,pub flux_balance_residual:Rational}
#[derive(Debug,Clone)]
pub struct Homogenization {pub periods:i64,pub phase_widths:Vec<i64>,pub conductivities:Vec<i64>,pub forcing:i64,pub effective_conductivity:Rational,pub total_resistance:Rational,pub first_resistance_moment:Rational,pub reciprocal_contrast:Rational,
 pub initial_flux:Rational,pub effective_initial_flux:Rational,pub initial_flux_difference:Rational,pub initial_flux_difference_bound:Rational,pub uniform_error_bound:Rational,pub max_sample_error:Rational,pub samples:Vec<Sample>,pub segments:Vec<Segment>,pub certificate_valid:bool}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{let r=a%b;a=b;b=r}a}
fn q(a:i128,b:i128)->Rational{let g=gcd(a,b);(a/g,b/g)}
pub fn periodic_layered_homogenization(widths:&[i64],conductivities:&[i64],periods:i64,left:i64,right:i64,forcing:i64)->Result<Homogenization,&'static str>{
 if !(2..=3).contains(&widths.len())||conductivities.len()!=widths.len()||widths.iter().any(|x|!(1..=16).contains(x))||conductivities.iter().any(|x|!(1..=64).contains(x))||!(1..=64).contains(&periods)||[left,right,forcing].iter().any(|x|!(-1000..=1000).contains(x)){return Err("bounded layered parameters")}
 let w:Vec<i128>=widths.iter().map(|x|*x as i128).collect();let a:Vec<i128>=conductivities.iter().map(|x|*x as i128).collect();
 let(n,u0,u1,f)=(periods as i128,left as i128,right as i128,forcing as i128);let delta=u1-u0;let aa=a.iter().product::<i128>();let v:Vec<_>=a.iter().map(|x|aa/x).collect();let ll=2*w.iter().sum::<i128>()*n;let contrast=v.iter().max().unwrap()-v.iter().min().unwrap();
 let(mut s,mut r,mut m)=(0i128,0i128,0i128);let mut raw=vec![(s,r,m)];let mut descriptors=Vec::new();
 for j in 0..periods as usize{for k in 0..w.len(){let start=s;let index=raw.len()-1;for _ in 0..2{let t=s+w[k];r+=v[k]*(t-s);m+=v[k]*(t*t-s*s);s=t;raw.push((s,r,m));}descriptors.push((j,k,index,raw.len()-1,a[k]));if s-start!=2*w[k]{return Err("layer width certificate failed")}}}
 let(rr,mm)=(r,m);if s!=ll||rr<=0{return Err("resistance certificate failed")}
 let qd=2*ll*rr;let qp=2*aa*ll*ll*delta+f*mm;let qep=2*delta*aa*ll+f*rr;let ud=2*aa*ll*ll*rr;let ed=2*aa*ll*ll*ll;let hd=ed*rr;
 let bd=qd*aa*n;let bp=(qp.abs()+3*f.abs()*qd)*contrast;let flux_diff=qp-ll*qep;let flux_bound=2*f.abs()*contrast*ll*ll/n;
 if flux_diff.abs()>flux_bound{return Err("flux homogenization certificate failed")}
 let mut maximum=0;let mut samples=Vec::new();
 for &(s,r,m)in &raw{let un=u0*ud+qp*r-f*m*rr;let en=(u0*ll+delta*s)*2*aa*ll*ll+f*s*(ll-s)*rr;let error=un*ll-en*rr;let flux=qp-2*f*rr*s;let primitive=r*ll-s*rr;let moment=m*ll-s*s*rr;
 if primitive.abs()>contrast*ll*ll/n||moment.abs()>4*contrast*ll*ll*ll/n||error.abs()>bp*ll*ll/n{return Err("sample bound failure")}maximum=maximum.max(error.abs());samples.push(Sample{x:q(s,ll),value:q(un,ud),effective_value:q(en,ed),error:q(error,hd),flux:q(flux,qd),resistance_primitive:q(primitive,aa*ll*ll)})}
 if samples[0].value!=q(u0,1)||samples.last().unwrap().value!=q(u1,1){return Err("boundary certificate failed")}
 let mut segments=Vec::new();for(j,k,start,end,al)in descriptors{let(sl,rl,ml)=raw[start];let(sh,rh,mh)=raw[end];let ql=qp-2*f*rr*sl;let qh=qp-2*f*rr*sh;
 if qh-ql!=-2*f*rr*(sh-sl)||rh-rl!=aa/al*(sh-sl)||mh-ml!=aa/al*(sh*sh-sl*sl){return Err("balance failure")}
 segments.push(Segment{period:j,phase:k,start,end,conductivity:al as i64,gradient_start:q(ql,qd*al),gradient_end:q(qh,qd*al),flux_balance_residual:q(0,1)});}
 Ok(Homogenization{periods,phase_widths:widths.to_vec(),conductivities:conductivities.to_vec(),forcing,effective_conductivity:q(aa*ll,rr),total_resistance:q(rr,aa*ll),first_resistance_moment:q(mm,2*aa*ll*ll),
 reciprocal_contrast:q(contrast,aa),initial_flux:q(qp,qd),effective_initial_flux:q(qep,2*rr),initial_flux_difference:q(flux_diff,qd),initial_flux_difference_bound:q(f.abs()*contrast*ll,n*rr),
 uniform_error_bound:q(bp,bd),max_sample_error:q(maximum,hd),samples,segments,certificate_valid:true})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn rat(s:&str)->Rational{let mut it=s.split('/');(it.next().unwrap().parse().unwrap(),it.next().unwrap().parse().unwrap())}
 fn qs(s:&str)->Vec<Rational>{s.split(',').map(rat).collect()}
 #[test]fn fixtures(){for file in [include_str!("../tests/periodic-homogenization-1.txt"),include_str!("../tests/periodic-homogenization-2.txt"),include_str!("../tests/periodic-homogenization-3.txt")].iter(){for line in file.lines(){
 let a:Vec<_>=line.split('|').collect();let r=periodic_layered_homogenization(&ints(a[0]),&ints(a[1]),a[2].parse().unwrap(),a[3].parse().unwrap(),a[4].parse().unwrap(),a[5].parse().unwrap()).unwrap();
 assert_eq!(vec![r.effective_conductivity,r.total_resistance,r.first_resistance_moment,r.reciprocal_contrast,r.initial_flux,r.effective_initial_flux,r.initial_flux_difference,r.initial_flux_difference_bound,r.uniform_error_bound,r.max_sample_error],qs(a[6]));assert_eq!(r.samples.len(),a[7].parse().unwrap());assert_eq!(r.segments.len(),a[8].parse().unwrap());
 for item in a[9].split(';'){let mut it=item.split(':');let i=it.next().unwrap().parse::<usize>().unwrap();let v=qs(it.next().unwrap());let s=&r.samples[i];assert_eq!(vec![s.x,s.value,s.effective_value,s.error,s.flux,s.resistance_primitive],v)}
 for item in a[10].split(';'){let mut it=item.split(':');let i=it.next().unwrap().parse::<usize>().unwrap();let v:Vec<_>=it.next().unwrap().split(',').collect();let s=&r.segments[i];assert_eq!(vec![s.period as i64,s.phase as i64,s.start as i64,s.end as i64,s.conductivity],v[..5].iter().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>());assert_eq!(vec![s.gradient_start,s.gradient_end,s.flux_balance_residual],v[5..].iter().map(|x|rat(x)).collect::<Vec<_>>())}assert!(r.certificate_valid);
 }}}
 #[test]fn guards_and_constant(){assert!(periodic_layered_homogenization(&[],&[],1,0,1,0).is_err());assert!(periodic_layered_homogenization(&[1,2],&[0,3],1,0,1,0).is_err());assert!(periodic_layered_homogenization(&[i64::MIN,1],&[2,3],1,0,1,0).is_err());assert!(periodic_layered_homogenization(&[1,2],&[2,3],65,0,1,0).is_err());let r=periodic_layered_homogenization(&[1,2,3],&[5,5,5],64,-1000,1000,1000).unwrap();assert_eq!(r.uniform_error_bound,(0,1));assert_eq!(r.max_sample_error,(0,1));assert_eq!(r.effective_conductivity,(5,1));assert_eq!(periodic_layered_homogenization(&[1,1],&[2,4],2,0,1,0).unwrap().max_sample_error,(1,12));assert_eq!(periodic_layered_homogenization(&[1,1],&[2,4],4,0,1,0).unwrap().max_sample_error,(1,24));}
}
