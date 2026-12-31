//! Bounded Legendre, associated Legendre, spherical harmonics and Gauss rule.
type R<T>=Result<T,&'static str>;const PI:f64=std::f64::consts::PI;const MAX:usize=16;const POLE_SINE:f64=8.673617379884035e-19;
fn order(l:usize)->R<usize>{if l>MAX{Err("order 0..16")}else{Ok(l)}}
fn degree(l:usize,m:i64)->R<usize>{if m< -(l as i64)||m>l as i64{Err("azimuthal order")}else{Ok(m.abs() as usize)}}
fn real(x:f64,a:f64,b:f64)->R<f64>{if !x.is_finite()||x<a||x>b{Err("bounded finite real")}else{Ok(x)}}
fn choose(n:usize,k:usize)->i128{if k>n{return 0}let k=k.min(n-k);let mut c=1;for j in 1..=k{c=c*(n-j+1) as i128/j as i128}c}
#[derive(Debug,PartialEq,Eq)]pub struct Coefficients{pub numerators:Vec<String>,pub denominator:String}
pub fn legendre_coefficients(l:usize)->R<Coefficients>{let l=order(l)?;let mut c=vec![0i128;l+1];for k in 0..=l/2{c[l-2*k]=(if k%2==1{-1}else{1})*choose(l,k)*choose(2*l-2*k,l)}Ok(Coefficients{numerators:c.iter().map(ToString::to_string).collect(),denominator:(1i128<<l).to_string()})}
fn jets(l:usize,x:f64)->[f64;3]{if l==0{return [1.,0.,0.]}let mut a=[1.,0.,0.];let mut b=[x,1.,0.];for k in 1..l{let j=k as f64;let c=[((2.*j+1.)*x*b[0]-j*a[0])/(j+1.),((2.*j+1.)*(b[0]+x*b[1])-j*a[1])/(j+1.),((2.*j+1.)*(2.*b[1]+x*b[2])-j*a[2])/(j+1.)];a=b;b=c;}b}
#[derive(Debug,PartialEq)]pub struct Jet{pub value:f64,pub derivative:f64,pub second_derivative:f64}
pub fn legendre_jet(l:usize,x:f64)->R<Jet>{let l=order(l)?;let x=real(x,-1.,1.)?;let z=jets(l,x);Ok(Jet{value:z[0],derivative:z[1],second_derivative:z[2]})}
fn assoc(l:usize,m:usize,c:f64,s:f64)->[f64;2]{let (mut p,mut dp)=(1.,0.);for k in 1..=m{let j=k as f64;let v=-(2.*j-1.)*s*p;let d=-(2.*j-1.)*(c*p+s*dp);p=v;dp=d;}if l==m{return [p,dp]}
 let(mut a,mut da)=(p,dp);let mut b=(2*m+1) as f64*c*p;let mut db=(2*m+1) as f64*(-s*p+c*dp);
 for k in m+1..l{let j=k as f64;let h=m as f64;let q=((2.*j+1.)*c*b-(j+h)*a)/(j-h+1.);let dq=((2.*j+1.)*(-s*b+c*db)-(j+h)*da)/(j-h+1.);a=b;da=db;b=q;db=dq;}[b,db]}
fn ratio(l:usize,m:usize)->f64{let mut r=1.;for k in l-m+1..=l+m{r/=k as f64;}r}
#[derive(Debug,PartialEq)]pub struct Associated{pub value:f64,pub polar_derivative:f64}
pub fn associated_legendre(l:usize,m:i64,x:f64)->R<Associated>{let l=order(l)?;let k=degree(l,m)?;let x=real(x,-1.,1.)?;let s=((1.-x)*(1.+x)).sqrt();let z=assoc(l,k,x,s);let f=if m<0{(if k%2==1{-1.}else{1.})*ratio(l,k)}else{1.};Ok(Associated{value:f*z[0],polar_derivative:f*z[1]})}
fn phase(k:i64,phi:f64)->[f64;2]{for j in -4i64..=4{if phi==j as f64*PI/2.{return [[1.,0.],[0.,1.],[-1.,0.],[0.,-1.]][(k*j).rem_euclid(4) as usize]}}let a=k as f64*phi;[a.cos(),a.sin()]}
#[derive(Debug,PartialEq)]pub struct Harmonic{pub value:[f64;2],pub theta_derivative:[f64;2],pub phi_derivative:[f64;2],pub amplitude:f64,pub normalization:f64,pub abs_squared:Option<f64>,pub log_abs_squared:Option<f64>}
pub fn spherical_harmonic(l:usize,m:i64,theta:f64,phi:f64)->R<Harmonic>{
 let l=order(l)?;let k=degree(l,m)?;let theta=real(theta,0.,PI)?;let phi=real(phi,-2.*PI,2.*PI)?;let pole=theta==0.||theta==PI;
 let c=if theta==0.{1.}else if theta==PI{-1.}else{theta.cos()};let s=if pole{0.}else{theta.sin()};
 if k>0&&!pole&&s<POLE_SINE{return Err("nonzero polar sine below supported range")}
 let z=assoc(l,k,c,s);let normalization=(((2*l+1) as f64/(4.*PI))*ratio(l,k)).sqrt();let sign=if m<0&&k%2==1{-1.}else{1.};let a=sign*normalization*z[0];let da=sign*normalization*z[1];let u=phase(m,phi);let v=[a*u[0],a*u[1]];let power=a*a;
 Ok(Harmonic{value:v,theta_derivative:[da*u[0],da*u[1]],phi_derivative:[-(m as f64)*v[1],m as f64*v[0]],amplitude:a,normalization,abs_squared:if power==0.&&a!=0.{None}else{Some(power)},log_abs_squared:if a==0.{None}else{Some(2.*a.abs().ln())}})
}
fn roots(n:usize)->R<Vec<f64>>{let mut prev=vec![];for k in 1..=n{let mut edges=vec![-1.];edges.extend(prev);edges.push(1.);let mut r=vec![];
 for j in 0..k{let(mut a,mut b)=(edges[j],edges[j+1]);let(mut fa,mut fb)=(jets(k,a)[0],jets(k,b)[0]);if !(fa*fb<0.){return Err("interlacing bracket unresolved")}
 for _ in 0..80{let c=a+(b-a)/2.;if c==a||c==b{break}let f=jets(k,c)[0];if f==0.{a=c;b=c;fa=0.;fb=0.;break}if (f<0.)==(fa<0.){a=c;fa=f}else{b=c;fb=f}}
 r.push(if fa.abs()<=fb.abs(){a}else{b});}
 for j in 0..k/2{r[j]=-r[k-1-j]}if k%2==1{r[(k-1)/2]=0.}prev=r;
 }Ok(prev)}
#[derive(Debug,PartialEq)]pub struct Gauss{pub nodes:Vec<f64>,pub weights:Vec<f64>,pub theoretical_degree:usize,pub root_residual_max:f64,pub moment_residual_max:f64,pub weight_sum:f64,pub certificate_valid:bool}
pub fn gauss_legendre(n:usize)->R<Gauss>{let n=order(n)?;if n==0{return Err("quadrature order 1..16")}let nodes=roots(n)?;let weights:Vec<f64>=nodes.iter().map(|&x|{let d=jets(n,x)[1];2./((1.-x)*(1.+x)*d*d)}).collect();
 let root=nodes.iter().map(|&x|jets(n,x)[0].abs()).fold(0.,f64::max);let moments:Vec<f64>=(0..2*n).map(|k|nodes.iter().zip(&weights).map(|(&x,&w)|w*x.powi(k as i32)).sum()).collect();let moment=moments.iter().enumerate().map(|(k,&v)|(v-if k%2==1{0.}else{2./(k+1) as f64}).abs()).fold(0.,f64::max);
 if nodes.iter().enumerate().any(|(j,&x)|!(-1.<x&&x<1.)||(j>0&&x<=nodes[j-1]))||weights.iter().any(|&w|!(w>0.))||root>2e-13||moment>2e-12{return Err("quadrature numerical certificate unresolved")}
 Ok(Gauss{nodes,weights,theoretical_degree:2*n-1,root_residual_max:root,moment_residual_max:moment,weight_sum:moments[0],certificate_valid:true})}
#[cfg(test)]mod tests{use super::*;#[test]fn smoke(){assert_eq!(legendre_coefficients(3).unwrap().numerators,vec!["0","-12","0","20"]);assert_eq!(legendre_jet(3,1.).unwrap().derivative,6.);for n in 1..=16{assert!(gauss_legendre(n).unwrap().certificate_valid)}assert!(spherical_harmonic(1,-1,0.,0.).unwrap().theta_derivative[0]>0.);}}
#[cfg(test)]mod oracle_tests{
 use super::*;
 fn nums(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn close(a:f64,b:f64,t:f64){assert!((a-b).abs()<=t*b.abs().max(1.),"{} != {}",a,b);}
 fn relative(a:f64,b:f64,t:f64){if b==0.{close(a,b,2e-13)}else{assert!((a-b).abs()<=(2.*f64::from_bits(1)).max(t*b.abs()),"{} != {}",a,b);}}
 fn vec_close(a:&[f64],b:&[f64]){assert_eq!(a.len(),b.len());for (&x,&y) in a.iter().zip(b){close(x,y,2e-11)}}
 fn reference(s:&str){for line in s.lines(){let f:Vec<_>=line.split('|').collect();let l=f[1].parse::<usize>().unwrap();match f[0]{
 "c"=>{let r=legendre_coefficients(l).unwrap();assert_eq!(r.numerators,f[2].split(',').map(str::to_owned).collect::<Vec<_>>());assert_eq!(r.denominator,f[3]);},
 "j"=>{let r=legendre_jet(l,f[2].parse().unwrap()).unwrap();vec_close(&[r.value,r.derivative,r.second_derivative],&nums(f[3]));},
 "a"=>{let r=associated_legendre(l,f[2].parse().unwrap(),f[3].parse().unwrap()).unwrap();let a=nums(f[4]);relative(r.value,a[0],2e-11);relative(r.polar_derivative,a[1],2e-11);},
 "s"=>{let r=spherical_harmonic(l,f[2].parse().unwrap(),f[3].parse().unwrap(),f[4].parse().unwrap()).unwrap();vec_close(&r.value,&nums(f[5]));vec_close(&r.theta_derivative,&nums(f[6]));vec_close(&r.phi_derivative,&nums(f[7]));relative(r.amplitude,f[8].parse().unwrap(),2e-11);relative(r.normalization,f[9].parse().unwrap(),2e-11);if f[10]=="null"{assert!(r.abs_squared.is_none())}else{relative(r.abs_squared.unwrap(),f[10].parse().unwrap(),4e-11)}if f[11]=="null"{assert!(r.log_abs_squared.is_none())}else{close(r.log_abs_squared.unwrap(),f[11].parse().unwrap(),1e-11)}},
 "g"=>{let r=gauss_legendre(l).unwrap();vec_close(&r.nodes,&nums(f[2]));vec_close(&r.weights,&nums(f[3]));assert!(r.certificate_valid);assert_eq!(r.theoretical_degree,2*l-1);},_=>panic!()
 }}}
 #[test]fn fixtures(){for x in [include_str!("../tests/special-functions/legendre-spherical-fixtures-1.txt"),include_str!("../tests/special-functions/legendre-spherical-fixtures-2.txt"),include_str!("../tests/special-functions/legendre-spherical-fixtures-3.txt"),include_str!("../tests/special-functions/legendre-spherical-fixtures-4.txt")].iter(){reference(x)}}
 #[test]fn orthogonality(){let r=gauss_legendre(16).unwrap();for l in 0..16{for k in 0..16{let v=r.nodes.iter().zip(&r.weights).map(|(&x,&w)|w*legendre_jet(l,x).unwrap().value*legendre_jet(k,x).unwrap().value).sum();close(v,if l==k{2./(2*l+1) as f64}else{0.},2e-13)}for m in -(l as i64)..=l as i64{let v: f64=r.nodes.iter().zip(&r.weights).map(|(&x,&w)|w*spherical_harmonic(l,m,x.acos(),0.).unwrap().abs_squared.unwrap()).sum();close(2.*PI*v,1.,2e-13)}}}
 #[test]fn guards(){assert!(legendre_jet(17,0.).is_err());assert!(legendre_jet(2,f64::NAN).is_err());assert!(associated_legendre(2,i64::MIN,0.).is_err());assert!(spherical_harmonic(2,1,2f64.powi(-61),0.).is_err());assert!(gauss_legendre(0).is_err());let r=spherical_harmonic(16,16,2f64.powi(-59),0.).unwrap();assert!(r.amplitude!=0.&&r.abs_squared.is_none()&&r.log_abs_squared.unwrap().is_finite());}
}
