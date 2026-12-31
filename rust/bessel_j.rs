//! Bounded integer cylindrical Bessel J, differentiated series and periodic quadrature.
#[derive(Debug,Clone)]
pub struct Jet {pub value:f64,pub derivative:f64,pub second_derivative:f64,pub method:&'static str,pub absolute_roundoff_indicators:[f64;3],pub analytic_tail_log_bounds:Option<[f64;3]>,pub comparison:Option<[f64;3]>,pub relative_resolved:[bool;3],pub terms:usize,pub samples:usize}
#[derive(Debug,Clone)]
pub struct Coefficients {pub order:i64,pub leading_numerator:i128,pub leading_denominator:i128,pub coefficients:Vec<(i128,i128)>}
#[derive(Debug,Clone)]
pub struct Root {pub root:f64,pub value:f64,pub derivative:f64,pub scan_bracket:[f64;2],pub scan_values:[f64;2],pub refined_bracket:[f64;2],pub refined_values:[f64;2],pub iterations:usize,pub radial_norm_at_root_estimate:f64,pub certificate_valid:bool}
#[derive(Debug,Clone)]
pub struct RootScan {pub status:&'static str,pub requested:usize,pub scan_step:f64,pub scan_limit:f64,pub modes:Vec<Root>}
fn order(n:i64)->Result<usize,&'static str>{if !(-16..=16).contains(&n){Err("bounded order")}else{Ok(n.abs() as usize)}}
fn sign(k:usize)->f64{if k%2==0{1.}else{-1.}}
pub fn bessel_series_coefficients(n:i64,terms:usize)->Result<Coefficients,&'static str>{
 let k=order(n)?;if !(1..=12).contains(&terms){return Err("bounded terms")}
 let leading_denominator=(1i128<<k)*(1..=k).fold(1i128,|a,j|a*j as i128);let mut d=1i128;let mut coefficients=Vec::new();
 for j in 0..terms{if j>0{d*=4*j as i128*(k+j) as i128};coefficients.push((sign(j) as i128,d));}
 Ok(Coefficients{order:n,leading_numerator:if n<0{sign(k) as i128}else{1},leading_denominator,coefficients})
}
#[derive(Clone,Copy,Default)]
struct Sum{s:f64,c:f64,m:f64}
impl Sum{fn add(&mut self,x:f64){let t=self.s+x;self.c+=if self.s.abs()>=x.abs(){(self.s-t)+x}else{(x-t)+self.s};self.s=t;self.m+=x.abs()}fn value(self)->f64{self.s+self.c}}
fn logfact(n:usize)->f64{(2..=n).map(|i|(i as f64).ln()).sum()}
fn rule(n:usize,x:f64,N:usize)->([f64;3],[f64;3]){
 let mut a=[Sum::default();3];
 for j in 0..N{let theta=2.*std::f64::consts::PI*j as f64/N as f64;let s=if j==0||j==N/2{0.}else if j==N/4{1.}else if j==3*N/4{-1.}else{theta.sin()};let p=n as f64*theta-x*s;let c=p.cos();let u=p.sin();a[0].add(c);a[1].add(s*u);a[2].add(-s*s*c)}
 let mut z=[0.;3];let mut m=[0.;3];for j in 0..3{z[j]=a[j].value()/N as f64;m[j]=a[j].m/N as f64}(z,m)
}
pub fn bessel_j_jet(n:i64,x:f64)->Result<Jet,&'static str>{
 let k=order(n)?;if !x.is_finite()||x.abs()>40.||(x!=0.&&x.abs()<2f64.powi(-50)){return Err("bounded argument")}
 let s=if n<0{sign(k)}else{1.};let a=x.abs();let (mut z,method,ind,logs,comparison,terms,samples)=if x==0.{
 ([if k==0{1.}else{0.},if k==1{0.5}else{0.},if k==0{-0.5}else if k==2{0.25}else{0.}],"origin",[0.;3],None,None,0,0)
 }else if a<=6f64.max(k as f64/2.+4.){
 let mut lead=1.;for j in 1..=k{lead*=a/(2*j) as f64}
 let f=[lead,lead/a,lead/(a*a)];let mut acc=[Sum::default();3];let mut t=1.;
 for j in 0..97{let p=(k+2*j) as f64;acc[0].add(t);acc[1].add(p*t);acc[2].add(p*(p-1.)*t);t*=-(a*a)/(4*(j+1)*(k+j+1)) as f64;}
 let mut z=[0.;3];let mut ind=[0.;3];for j in 0..3{z[j]=f[j]*acc[j].value();ind[j]=64.*f64::EPSILON*f[j]*acc[j].m;}
 let p=(k+194) as f64;let lt=p*(a/2.).ln()-logfact(97)-logfact(k+97);let r=2.*a*a/(4*98*(k+98)) as f64;let h=(-r).ln_1p();
 (z,"series",ind,Some([lt-h,lt+p.ln()-a.ln()-h,lt+(p*(p-1.)).ln()-2.*a.ln()-h]),None,97,0)
 }else{
 let(z,m)=rule(k,a,256);let(b,_)=rule(k,a,128);let L=256-k-2;let lf=L as f64;let la=2f64.ln()+lf*(a/2.).ln()-logfact(L)+a*a/(4.*(lf+1.))-(-a/(2.*(lf+1.))).ln_1p();
 let mut ind=[0.;3];let mut cmp=[0.;3];for j in 0..3{ind[j]=64.*f64::EPSILON*(1.+k as f64+a)*m[j];cmp[j]=(z[j]-b[j]).abs()}
 (z,"periodic-quadrature",ind,Some([la;3]),Some(cmp),0,256)
 };
 let mut rr=[false;3];for j in 0..3{z[j]*=s*if x<0.{sign(k)*if j==1{-1.}else{1.}}else{1.};if !z[j].is_finite(){return Err("unresolved Bessel")}rr[j]=z[j].abs()>100.*ind[j]}
 Ok(Jet{value:z[0],derivative:z[1],second_derivative:z[2],method,absolute_roundoff_indicators:ind,analytic_tail_log_bounds:logs,comparison,relative_resolved:rr,terms,samples})
}
pub fn bessel_positive_zeros(n:i64,count:usize)->Result<RootScan,&'static str>{
 order(n)?;if !(1..=3).contains(&count){return Err("bounded count")}
 let mut modes=Vec::new();let mut prev=0.25;let mut last=bessel_j_jet(n,prev)?.value;
 for i in 2..=160{if modes.len()==count{break}let x=i as f64/4.;let fx=bessel_j_jet(n,x)?.value;if fx==0.{continue}
 if last!=0.&&(last<0.)!=(fx<0.){let(mut a,mut b,mut fa,mut fb)=(prev,x,last,fx);let mut iterations=0;let mut hit=None;
 while iterations<80{let c=a+(b-a)/2.;if c==a||c==b{break}let f=bessel_j_jet(n,c)?.value;if f==0.{hit=Some(c);break}if (f<0.)==(fa<0.){a=c;fa=f}else{b=c;fb=f}iterations+=1;}
 let root=hit.unwrap_or(if fa.abs()<=fb.abs(){a}else{b});let v=bessel_j_jet(n,root)?;if !(fa*fb<0.&&v.value.abs()<=2e-12&&root>0.&&root<=40.){return Err("unresolved root certificate")}
 modes.push(Root{root,value:v.value,derivative:v.derivative,scan_bracket:[prev,x],scan_values:[last,fx],refined_bracket:[a,b],refined_values:[fa,fb],iterations,radial_norm_at_root_estimate:0.5*v.derivative*v.derivative,certificate_valid:true})}
 prev=x;last=fx;
 }
 Ok(RootScan{status:if modes.len()==count{"complete-scan"}else{"partial-scan"},requested:count,scan_step:0.25,scan_limit:40.,modes})
}

#[cfg(test)]
mod tests{
 use super::*;
 fn nums(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn close(a:f64,b:f64,t:f64){assert!((a-b).abs()<=t*b.abs().max(1.),"{} != {}",a,b)}
 #[test]fn independent_fixtures(){
 for file in [include_str!("../tests/special-functions/bessel-j-fixtures-1.txt"),include_str!("../tests/special-functions/bessel-j-fixtures-2.txt"),include_str!("../tests/special-functions/bessel-j-fixtures-3.txt"),include_str!("../tests/special-functions/bessel-j-fixtures-4.txt"),include_str!("../tests/special-functions/bessel-j-fixtures-5.txt")].iter(){
 for line in file.lines(){let f:Vec<_>=line.split('|').collect();let n=f[1].parse().unwrap();match f[0]{
 "c"=>{let r=bessel_series_coefficients(n,12).unwrap();assert_eq!(r.leading_numerator,f[2].parse().unwrap());assert_eq!(r.leading_denominator,f[3].parse().unwrap());for(j,(a,b))in f[4].split(',').zip(f[5].split(',')).enumerate(){assert_eq!(r.coefficients[j],(a.parse().unwrap(),b.parse().unwrap()));}},
 "j"=>{let x=f[2].parse::<f64>().unwrap();let r=bessel_j_jet(n,x).unwrap();for(j,(&v,&w))in [r.value,r.derivative,r.second_derivative].iter().zip(nums(f[3]).iter()).enumerate(){if x!=0.&&x.abs()<1e-3&&w!=0.{assert!((v-w).abs()<=2e-12*w.abs())}else{close(v,w,2e-12)}assert!(r.absolute_roundoff_indicators[j]>=0.);if r.relative_resolved[j]&&w!=0.{assert_eq!(v.is_sign_positive(),w.is_sign_positive())}}},
 _=>{let r=bessel_positive_zeros(n,3).unwrap();assert_eq!(r.status,"complete-scan");let z=nums(f[2]);let w=nums(f[3]);for(j,m)in r.modes.iter().enumerate(){close(m.root,z[j],2e-12);close(m.radial_norm_at_root_estimate,w[j],2e-12);assert!(m.certificate_valid&&m.scan_bracket[0]<z[j]&&z[j]<m.scan_bracket[1]&&m.refined_values[0]*m.refined_values[1]<0.);}}}
 }}
 }
 #[test]fn guards_ode(){for(n,x)in [(17,2.),(-17,2.),(i64::MIN,1.),(0,40.00000000000001),(1,f64::from_bits(1)),(0,f64::NAN)].iter(){assert!(bessel_j_jet(*n,*x).is_err())}
 for q in [0,13].iter(){assert!(bessel_series_coefficients(2,*q).is_err())}for q in [0,4].iter(){assert!(bessel_positive_zeros(2,*q).is_err())}
 for n in -15..=15{for x in [0.25,3.,8.,20.,39.].iter(){let a=bessel_j_jet(n,*x).unwrap();let p=bessel_j_jet(n-1,*x).unwrap();let q=bessel_j_jet(n+1,*x).unwrap();close(p.value-q.value,2.*a.derivative,2e-12);close(x*x*a.second_derivative+x*a.derivative+(x*x-(n*n) as f64)*a.value,0.,2e-10);assert!(a.analytic_tail_log_bounds.unwrap().iter().all(|v|*v<0.))}}
 }
}
