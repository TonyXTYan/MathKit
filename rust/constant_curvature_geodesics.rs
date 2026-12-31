//! Bounded constant-curvature analytic embedding reference.
use std::f64::consts::PI;
type V=[f64;3];type Res<T>=Result<T,&'static str>;
#[derive(Clone,Debug)]pub struct EmbeddingResiduals{
 pub position_norm:f64,pub tangent_norm:f64,pub transverse_norm:f64,pub position_tangent:f64,pub position_transverse:f64,pub tangent_transverse:f64,pub transported_norm:f64,pub position_transported:f64,pub transport_along:f64,pub transport_across:f64}
#[derive(Clone,Debug)]pub struct Geodesic{
 pub radius:f64,pub curvature:f64,pub signed_arc:f64,pub signed_distance:f64,pub metric:&'static str,
 pub start_position:V,pub start_tangent:V,pub start_transport:V,pub position:V,pub tangent:V,pub transverse:V,pub transport:V,
 pub residuals:EmbeddingResiduals,pub max_residual:f64,pub error_indicator:f64,
 pub position_relative_resolved:[bool;3],pub tangent_relative_resolved:[bool;3],pub transport_relative_resolved:[bool;3]}
fn real(x:f64,lo:f64,hi:f64)->Res<f64>{if !x.is_finite()||x<lo||x>hi{Err("bounded finite real")}else{Ok(x)}}
fn sc(x:f64)->(f64,f64){if x==0.{(0.,1.)}else if x==PI/2.{(1.,0.)}else if x== -PI/2.{(-1.,0.)}else if x.abs()==PI{(0.,-1.)}else if x.abs()==2.*PI{(0.,1.)}else{x.sin_cos()}}
fn add(a:f64,x:V,b:f64,y:V)->V{[a*x[0]+b*y[0],a*x[1]+b*y[1],a*x[2]+b*y[2]]}
fn dot(x:V,y:V,sign:f64)->f64{let mut s: f64=0.;let mut c=0.;for &v in &[sign*x[0]*y[0],x[1]*y[1],x[2]*y[2]]{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t}s+c}
fn maxabs(x:V)->f64{x[0].abs().max(x[1].abs()).max(x[2].abs())}
struct Args{r:f64,lon:f64,heading:f64,beta:f64,arc:f64,distance:f64}
fn args(r:f64,lon:f64,heading:f64,beta:f64,arc:f64,maxarc:f64)->Res<Args>{
 let r=real(r,1e-50,1e50)?;let lon=real(lon,-PI,PI)?;let heading=real(heading,-PI,PI)?;let beta=real(beta,-PI,PI)?;let arc=real(arc,-maxarc,maxarc)?;
 let distance=r*arc;if arc!=0.&&distance.abs()<f64::MIN_POSITIVE{return Err("physical arc under-resolution")}
 Ok(Args{r,lon,heading,beta,arc,distance})
}
fn result(a:Args,sign:f64,p0:V,h0:V,w:V,v0:V,p:V,h:V,v:V,sb:f64,cb:f64,scale:f64)->Res<Geodesic>{
 let d=EmbeddingResiduals{position_norm:(dot(p,p,sign)-sign).abs(),tangent_norm:(dot(h,h,sign)-1.).abs(),transverse_norm:(dot(w,w,sign)-1.).abs(),position_tangent:dot(p,h,sign).abs(),position_transverse:dot(p,w,sign).abs(),tangent_transverse:dot(h,w,sign).abs(),transported_norm:(dot(v,v,sign)-1.).abs(),position_transported:dot(p,v,sign).abs(),transport_along:(dot(v,h,sign)-cb).abs(),transport_across:(dot(v,w,sign)-sb).abs()};
 let max_residual=[d.position_norm,d.tangent_norm,d.transverse_norm,d.position_tangent,d.position_transverse,d.tangent_transverse,d.transported_norm,d.position_transported,d.transport_along,d.transport_across].iter().copied().fold(0.,f64::max);
 if !max_residual.is_finite()||max_residual>1e-8{return Err("embedding residual unresolved")}
 let error_indicator=64.*f64::EPSILON*(1.+scale)*1f64.max(maxabs(p0)).max(maxabs(h0)).max(maxabs(w))*(if sign==1.{1.}else{a.arc.cosh()}).max(1.);
 let resolved=|x:V|x.map(|v|v.abs()>1024.*error_indicator);
 Ok(Geodesic{radius:a.r,curvature:sign/(a.r*a.r),signed_arc:a.arc,signed_distance:a.distance,metric:if sign==1.{"euclidean"}else{"lorentzian"},start_position:p0,start_tangent:h0,start_transport:v0,position:p,tangent:h,transverse:w,transport:v,residuals:d,max_residual,error_indicator,position_relative_resolved:resolved(p),tangent_relative_resolved:resolved(h),transport_relative_resolved:resolved(v)})
}
pub fn sphere_geodesic(r:f64,latitude:f64,longitude:f64,heading:f64,arc:f64,beta:f64)->Res<Geodesic>{
 let a=args(r,longitude,heading,beta,arc,2.*PI)?;let lat=real(latitude,-PI/2.,PI/2.)?;
 let(sl,cl)=sc(lat);let(sp,cp)=sc(a.lon);let(sh,ch)=sc(a.heading);let(sa,ca)=sc(a.arc);let(sb,cb)=sc(a.beta);
 let p0=[cl*cp,cl*sp,sl];let north=[-sl*cp,-sl*sp,cl];let east=[-sp,cp,0.];let h0=add(ch,north,sh,east);let w=add(-sh,north,ch,east);let v0=add(cb,h0,sb,w);
 let p=add(ca,p0,sa,h0);let h=add(-sa,p0,ca,h0);let v=add(cb,h,sb,w);let scale=lat.abs()+a.arc.abs();result(a,1.,p0,h0,w,v0,p,h,v,sb,cb,scale)
}
pub fn hyperbolic_geodesic(r:f64,rho:f64,longitude:f64,heading:f64,arc:f64,beta:f64)->Res<Geodesic>{
 let a=args(r,longitude,heading,beta,arc,4.)?;let rho=real(rho,0.,4.)?;let scale=rho+a.arc.abs();if scale>5.{return Err("hyperbolic combined rapidity cap")}
 let(sp,cp)=sc(a.lon);let(sh,ch)=sc(a.heading);let(sb,cb)=sc(a.beta);let(sr,cr)=(rho.sinh(),rho.cosh());let(sa,ca)=(a.arc.sinh(),a.arc.cosh());
 let p0=[cr,sr*cp,sr*sp];let radial=[sr,cr*cp,cr*sp];let east=[0.,-sp,cp];let h0=add(ch,radial,sh,east);let w=add(-sh,radial,ch,east);let v0=add(cb,h0,sb,w);
 if a.arc==0.{return result(a,-1.,p0,h0,w,v0,p0,h0,v0,sb,cb,rho)}
 let forward=if ch>=0.{1.}else{-1.};let delta=if ch==0.{1.}else if forward==1.{2.*(a.heading/2.).sin().powi(2)}else{2.*((PI-a.heading.abs())/2.).sin().powi(2)};
 let u=rho+forward*a.arc;let(cs,ss)=(u.cosh(),u.sinh());let correction=forward*delta;
 let pt=cs-correction*sr*sa;let pr=ss-correction*cr*sa;let pe=sh*sa;let ht=forward*ss-correction*sr*ca;let hr=forward*cs-correction*cr*ca;let he=sh*ca;
 let p=[pt,pr*cp-pe*sp,pr*sp+pe*cp];let h=[ht,hr*cp-he*sp,hr*sp+he*cp];let v=add(cb,h,sb,w);
 result(a,-1.,p0,h0,w,v0,p,h,v,sb,cb,scale)
}
#[cfg(test)]mod tests{
 use super::*;
 fn vals(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn independent_embeddings(){for row in include_str!("../tests/fixtures/constant-curvature-geodesics.tsv").lines(){
 let f:Vec<_>=row.split('|').collect();let a=vals(f[1]);let r=vals(f[2]);let v=if f[0]=="s"{sphere_geodesic(a[0],a[1],a[2],a[3],a[4],a[5])}else{hyperbolic_geodesic(a[0],a[1],a[2],a[3],a[4],a[5])}.unwrap();
 let actual=[v.start_position,v.start_tangent,v.start_transport,v.position,v.tangent,v.transverse,v.transport];
 for (x,y) in actual.iter().flatten().zip(r.iter()){assert!((x-y).abs()<=1e-12*y.abs().max(1.),"{}",row);assert!((x-y).abs()<=v.error_indicator,"{}",row);}
 assert!(v.max_residual<=1e-8);assert_eq!(v.signed_distance,a[0]*a[4]);
 for &(x,flags) in &[(v.position,v.position_relative_resolved),(v.tangent,v.tangent_relative_resolved),(v.transport,v.transport_relative_resolved)]{assert_eq!(flags,x.map(|q|q.abs()>1024.*v.error_indicator));}
 }}
 #[test]fn guards(){assert_eq!(sphere_geodesic(1.,0.,0.,0.,PI/2.,0.).unwrap().position,[0.,0.,1.]);assert_eq!(hyperbolic_geodesic(1.,2.,0.,0.,-2.,0.).unwrap().position,[1.,0.,0.]);
 for a in [3e-274,-3e-274]{assert!(sphere_geodesic(1e-50,0.,0.,0.,a,0.).is_err());}
 assert_eq!(sphere_geodesic(1.,0.,0.,0.,f64::MIN_POSITIVE,0.).unwrap().signed_distance,f64::MIN_POSITIVE);
 assert!(sphere_geodesic(1.,0.,0.,0.,f64::from_bits(f64::MIN_POSITIVE.to_bits()-1),0.).is_err());assert!(sphere_geodesic(0.,0.,0.,0.,0.,0.).is_err());assert!(sphere_geodesic(1.,PI,0.,0.,0.,0.).is_err());assert!(sphere_geodesic(f64::NAN,0.,0.,0.,0.,0.).is_err());assert!(hyperbolic_geodesic(1.,4.,0.,0.,2.,0.).is_err());}
}
