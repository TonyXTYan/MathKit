// Exact CP1 chart and explicit monomial line bundle; Rust 2015 and 2021.
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
#[derive(Debug)]
pub struct Overlap{pub point:[i64;3],pub derivative:[i64;3],pub jacobian_det:[i64;2],pub metric:[i64;2],pub connection:[i64;3],pub pulled_connection:[i64;3],pub gauge_difference:[i64;3],pub curvature:[i64;2]}
#[derive(Debug)]
pub struct ChartCertificate{pub metric:[i64;2],pub connection:[i64;3],pub curvature:[i64;2],pub cap_flux:[i64;2],pub complement_flux:[i64;2],pub chern_number:i64,pub gaussian_curvature:i64,pub overlap:Option<Overlap>}
pub fn cp1_chart_certificate(a:i64,b:i64,d:i64,k:i64)->Result<ChartCertificate,&'static str>{
 integer(a,-8,8)?;integer(b,-8,8)?;integer(d,1,8)?;integer(k,-4,4)?;
 let n=a*a+b*b;let q=d*d;let dd=n+q;let d2=dd*dd;let q2=q*q;
 let metric=[q2,d2];let connection=[-k*b*d,k*a*d,dd];let curvature=[2*k*q2,d2];let cap=[k*n,dd];let complement=[k*q,dd];
 if cap[0]+complement[0]!=k*dd{return Err("flux certificate")}
 let overlap=if n==0{None}else{
  let n2=n*n;let re=q*(b*b-a*a);let im=2*q*a*b;
  let point=[d*a,-d*b,n];let derivative=[re,im,n2];let jac=[q2,n2];let gm=[n2,d2];
  if re*re+im*im!=q2*n2||gm[0]*jac[0]*metric[1]!=metric[0]*gm[1]*jac[1]{return Err("metric covariance certificate")}
  let p=point[0]*point[0]+point[1]*point[1];if point[0]*n*d!=a*p||-point[1]*n*d!=b*p{return Err("chart inverse certificate")}
  let cm=[k*b*d,k*a*d,dd];let pull=[cm[0]*re+cm[1]*im,-cm[0]*im+cm[1]*re,dd*n2];let gauge=[-k*b*d,k*a*d,n];let fm=[2*k*n2,d2];
  for i in 0..2{if (connection[i]*n2-pull[i])*n!=gauge[i]*pull[2]{return Err("connection covariance certificate")}}
  if fm[0]*jac[0]*curvature[1]!=curvature[0]*fm[1]*jac[1]{return Err("curvature covariance certificate")}
  Some(Overlap{point,derivative,jacobian_det:jac,metric:gm,connection:cm,pulled_connection:pull,gauge_difference:gauge,curvature:fm})
 };
 Ok(ChartCertificate{metric,connection,curvature,cap_flux:cap,complement_flux:complement,chern_number:k,gaussian_curvature:4,overlap})
}
#[derive(Debug)]
pub struct Clutching{pub phases:Vec<i64>,pub increments:Vec<i64>,pub denominator:i64,pub degree:i64}
pub fn cp1_clutching_certificate(k:i64,samples:i64,orientation:i64)->Result<Clutching,&'static str>{
 integer(k,-4,4)?;integer(samples,3,32)?;integer(orientation,-1,1)?;
 if orientation==0||2*k.abs()>=samples{return Err("orientation or aliased clutching sampling")}
 let phases:Vec<i64>=(0..=samples).map(|j|(orientation*k*j).rem_euclid(samples)).collect();let mut increments=Vec::new();
 for j in 0..samples as usize{let raw=phases[j+1]-phases[j];let delta=if 2*raw>samples{raw-samples}else if 2*raw< -samples{raw+samples}else{raw};if delta!=orientation*k{return Err("clutching lift certificate")}increments.push(delta);}
 let net=increments.iter().sum::<i64>();
 if phases[0]!=phases[samples as usize]||net!=orientation*k*samples{return Err("clutching closure")}
 Ok(Clutching{phases,increments,denominator:samples,degree:net/samples})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/cp1-line-bundle.txt").lines();assert_eq!(lines.clone().count(),248);
  for line in lines{let a:Vec<_>=line.split('|').collect();let x=ints(a[1]);match a[0]{
   "C"=>{let r=cp1_chart_certificate(x[0],x[1],x[2],x[3]).unwrap();let mut v=Vec::new();v.extend_from_slice(&r.metric);v.extend_from_slice(&r.connection);v.extend_from_slice(&r.curvature);v.extend_from_slice(&r.cap_flux);v.extend_from_slice(&r.complement_flux);v.extend_from_slice(&[r.chern_number,r.gaussian_curvature]);assert_eq!(v,ints(a[2]));
    if a[3]=="-"{assert!(r.overlap.is_none());}else{let o=r.overlap.unwrap();let mut v=Vec::new();v.extend_from_slice(&o.point);v.extend_from_slice(&o.derivative);v.extend_from_slice(&o.jacobian_det);v.extend_from_slice(&o.metric);v.extend_from_slice(&o.connection);v.extend_from_slice(&o.pulled_connection);v.extend_from_slice(&o.gauge_difference);v.extend_from_slice(&o.curvature);assert_eq!(v,ints(a[3]));}},
   "W"=>{let r=cp1_clutching_certificate(x[0],x[1],x[2]).unwrap();assert_eq!(r.phases,ints(a[2]));assert_eq!(r.increments,ints(a[3]));assert_eq!(vec![r.denominator,r.degree],ints(a[4]));},
   _=>panic!("unknown fixture")
  }}
 }
 #[test]fn guards(){
  for [a,b,d,k] in [[9,0,1,1],[0,-9,1,1],[0,0,0,1],[0,0,9,1],[0,0,1,5],[i64::MIN,0,1,0],[0,0,i64::MAX,0]]{assert!(cp1_chart_certificate(a,b,d,k).is_err());}
  for [k,n,o] in [[5,16,1],[1,2,1],[1,33,1],[1,16,0],[1,16,2],[2,4,1],[-2,4,-1],[4,7,1],[i64::MIN,3,1],[0,i64::MAX,1]]{assert!(cp1_clutching_certificate(k,n,o).is_err());}
  let r=cp1_chart_certificate(0,0,1,-4).unwrap();assert!(r.overlap.is_none());assert_eq!(r.metric,[1,1]);assert_eq!(r.cap_flux,[0,1]);assert_eq!(r.complement_flux,[-4,1]);
  for k in -4..=4{let a=cp1_chart_certificate(1,0,1,k).unwrap();let c=cp1_clutching_certificate(k,9,1).unwrap();let r=cp1_clutching_certificate(k,9,-1).unwrap();assert_eq!(a.chern_number,c.degree);assert_eq!(r.degree,-c.degree);assert!(c.increments.iter().all(|&x|x==k));}
 }
}
