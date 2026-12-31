//! Bounded second-kind integer cylindrical Bessel on positive real argument.
#[path="bessel_j.rs"] mod bessel_j;
use self::bessel_j::bessel_j_jet;
const GAMMA:f64=0.57721566490153286060651209;
#[derive(Debug,Clone)]
pub struct Coefficients {pub order:i64,pub order_sign:i64,pub singular:Vec<(i64,(i128,i128))>,pub harmonic_weights:Vec<(i128,i128)>}
#[derive(Debug,Clone)]
pub struct YJet {pub value:f64,pub derivative:f64,pub second_derivative:f64,pub singular_terms:usize,pub regular_terms:usize,pub absolute_roundoff_indicators:[f64;3],pub relative_resolved:[bool;3],pub relative_indicators:[Option<f64>;3],pub j_value:f64,pub j_derivative:f64,pub j_second_derivative:f64,pub scaled_wronskian:f64,pub expected_scaled_wronskian:f64,pub wronskian_residual:f64,pub normalized_ode_residual:Option<f64>}
fn order(n:i64)->Result<usize,&'static str>{if (-16..=16).contains(&n){Ok(n.abs() as usize)}else{Err("bounded order")}}
fn gcd(mut a:i128,mut b:i128)->i128{while b!=0{let t=a%b;a=b;b=t}a}
fn frac(a:i128,b:i128)->(i128,i128){let d=gcd(a,b);(a/d,b/d)}
fn plus((a,b):(i128,i128),(c,d):(i128,i128))->(i128,i128){frac(a*d+b*c,b*d)}
fn factorial(n:usize)->i128{(1..=n).fold(1,|a,j|a*j as i128)}
fn harmonic(n:usize)->(i128,i128){(1..=n).fold((0,1),|a,j|plus(a,(1,j as i128)))}
pub fn bessel_y_coefficients(n:i64,terms:usize)->Result<Coefficients,&'static str>{
 let k=order(n)?;if !(1..=12).contains(&terms){return Err("bounded terms")}
 Ok(Coefficients{order:n,order_sign:if n<0&&k%2==1{-1}else{1},singular:(0..k).map(|j|(2*j as i64-k as i64,frac(factorial(k-j-1),factorial(j)))).collect(),
 harmonic_weights:(0..terms).map(|j|plus(harmonic(j),harmonic(k+j))).collect()})
}
#[derive(Clone,Copy,Default)]struct Acc{s:f64,c:f64,m:f64}
impl Acc{fn add(&mut self,v:f64){let t=self.s+v;self.c+=if self.s.abs()>=v.abs(){(self.s-t)+v}else{(v-t)+self.s};self.s=t;self.m+=v.abs()}fn val(self)->f64{self.s+self.c}}
fn contribution(a:&mut [Acc;3],t:f64,p:f64,x:f64){a[0].add(t);a[1].add(p*t/x);a[2].add(p*(p-1.)*t/(x*x))}
pub fn bessel_y_jet(n:i64,x:f64)->Result<YJet,&'static str>{
 let k=order(n)?;if !x.is_finite()||x<2f64.powi(-30)||x>8.{return Err("bounded positive argument")}
 let sign=if n<0&&k%2==1{-1.}else{1.};let pi=std::f64::consts::PI;let mut a=[Acc::default();3];let mut t=1.;
 if k>0{for _ in 0..k{t*=2./x}for j in 1..k{t*=j as f64}for j in 0..k{contribution(&mut a,-t/pi,2.*j as f64-k as f64,x);if j<k-1{t*=x*x/(4*(j+1)*(k-j-1)) as f64}}}
 t=1.;for j in 1..=k{t*=x/(2*j) as f64}
 let mut h0=0.;let mut h1=(1..=k).map(|j|1./j as f64).sum::<f64>();
 for j in 0..97{contribution(&mut a,-(h0+h1-2.*GAMMA)*t/pi,(k+2*j) as f64,x);t*=-(x*x)/(4*(j+1)*(k+j+1)) as f64;h0+=1./(j+1) as f64;h1+=1./(k+j+1) as f64}
 let jj=bessel_j_jet(k as i64,x)?;let log=(x/2.).ln();let c=2./pi;
 a[0].add(c*log*jj.value);a[1].add(c*jj.value/x);a[1].add(c*log*jj.derivative);
 a[2].add(2.*c*jj.derivative/x);a[2].add(-c*jj.value/(x*x));a[2].add(c*log*jj.second_derivative);
 let ji=jj.absolute_roundoff_indicators;let extra=[(c*log).abs()*ji[0],c*ji[0]/x+(c*log).abs()*ji[1],2.*c*ji[1]/x+c*ji[0]/(x*x)+(c*log).abs()*ji[2]];
 let(mut y,mut ind,mut rr,mut ri)=([0.;3],[0.;3],[false;3],[None;3]);
 for j in 0..3{y[j]=sign*a[j].val();ind[j]=128.*f64::EPSILON*a[j].m+extra[j];if !y[j].is_finite()||!ind[j].is_finite(){return Err("unresolved Bessel Y")}rr[j]=y[j].abs()>100.*ind[j];if rr[j]{ri[j]=Some(ind[j]/y[j].abs())}}
 let(jv,jd,jdd)=(sign*jj.value,sign*jj.derivative,sign*jj.second_derivative);let wr=x*(jv*y[1]-jd*y[0]);let expected=2./pi;let mut ode=Acc::default();for v in [x*x*y[2],x*y[1],(x*x-(k*k) as f64)*y[0]].iter(){ode.add(*v)}
 Ok(YJet{value:y[0],derivative:y[1],second_derivative:y[2],singular_terms:k,regular_terms:97,absolute_roundoff_indicators:ind,relative_resolved:rr,relative_indicators:ri,j_value:jv,j_derivative:jd,j_second_derivative:jdd,
 scaled_wronskian:wr,expected_scaled_wronskian:expected,wronskian_residual:wr-expected,normalized_ode_residual:if ode.m==0.{None}else{Some(ode.val()/ode.m)}})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn nums(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn ratio(s:&str)->(i128,i128){let mut it=s.split('/');(it.next().unwrap().parse().unwrap(),it.next().unwrap().parse().unwrap())}
 fn close(a:f64,b:f64){assert!((a-b).abs()<=3e-12*b.abs().max(1.),"{} != {}",a,b)}
 #[test] fn y_fixtures(){
 for file in [include_str!("../tests/special-functions/bessel-y-fixtures-1.txt"),include_str!("../tests/special-functions/bessel-y-fixtures-2.txt"),include_str!("../tests/special-functions/bessel-y-fixtures-3.txt"),include_str!("../tests/special-functions/bessel-y-fixtures-4.txt")].iter(){
 for line in file.lines(){let f:Vec<_>=line.split('|').collect();let n=f[1].parse().unwrap();if f[0]=="c"{
 let r=bessel_y_coefficients(n,12).unwrap();assert_eq!(r.order_sign,f[2].parse().unwrap());let a:Vec<_>=if f[3]=="-"{vec![]}else{f[3].split(',').map(|v|{let mut it=v.split(':');(it.next().unwrap().parse::<i64>().unwrap(),ratio(it.next().unwrap()))}).collect()};assert_eq!(r.singular,a);assert_eq!(r.harmonic_weights,f[4].split(',').map(ratio).collect::<Vec<_>>());
 }else{let r=bessel_y_jet(n,f[2].parse().unwrap()).unwrap();for(j,(&v,&w)) in [r.value,r.derivative,r.second_derivative].iter().zip(nums(f[3]).iter()).enumerate(){close(v,w);assert!((v-w).abs()<=r.absolute_roundoff_indicators[j]+1e-300);if r.relative_resolved[j]&&w!=0.{assert_eq!(v.is_sign_positive(),w.is_sign_positive());assert!(r.relative_indicators[j].is_some())}else{assert!(r.relative_indicators[j].is_none())}}for(&v,&w)in [r.j_value,r.j_derivative,r.j_second_derivative].iter().zip(nums(f[4]).iter()){close(v,w)}assert!(r.wronskian_residual.abs()<4e-12&&r.normalized_ode_residual.unwrap().abs()<4e-12)}
 }}}
 #[test] fn y_guard_reuse(){
 for(n,x)in [(17,2.),(-17,2.),(i64::MIN,1.),(0,f64::from_bits(8f64.to_bits()+1)),(1,0.),(1,-1.),(1,f64::from_bits(1)),(0,f64::NAN),(0,f64::from_bits(2f64.powi(-30).to_bits()-1))].iter(){assert!(bessel_y_jet(*n,*x).is_err())}
 for q in [0,13].iter(){assert!(bessel_y_coefficients(2,*q).is_err())}
 for n in 0..=16{for x in [2f64.powi(-30),0.25,3.,6.,8.].iter(){let a=bessel_y_jet(n,*x).unwrap();let b=bessel_y_jet(-n,*x).unwrap();let p=bessel_j_jet(n,*x).unwrap();assert_eq!([a.j_value,a.j_derivative,a.j_second_derivative],[p.value,p.derivative,p.second_derivative]);let s=if n%2==0{1.}else{-1.};assert_eq!([s*a.value,s*a.derivative,s*a.second_derivative],[b.value,b.derivative,b.second_derivative]);assert_eq!(a.regular_terms,97);assert_eq!(a.singular_terms,n as usize);}}
 let r=bessel_y_jet(0,0.8935769662791675).unwrap();assert!(!r.relative_resolved[0]&&r.relative_indicators[0].is_none());
 }
}
