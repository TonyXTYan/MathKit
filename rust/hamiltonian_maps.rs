// Exact bounded integer reference; standalone Rust 2015 and 2021.
use std::collections::BTreeMap;
type Term=[i64;3];
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
fn poly(x:&[Term])->Result<BTreeMap<(i64,i64),i64>,&'static str>{
 if x.len()>15{return Err("polynomial size")}let mut r=BTreeMap::new();
 for &[q,p,c] in x{integer(q,0,4)?;integer(p,0,4)?;integer(c,-16,16)?;if q+p>4{return Err("degree")}*r.entry((q,p)).or_insert(0)+=c;}Ok(r)
}
pub fn planar_poisson_bracket(f:&[Term],g:&[Term])->Result<Vec<Term>,&'static str>{
 let a=poly(f)?;let b=poly(g)?;let mut h=BTreeMap::new();
 for (&(q,p),&c) in &a{for (&(u,v),&d) in &b{let z=c*d*(q*v-p*u);if z!=0{*h.entry((q+u-1,p+v-1)).or_insert(0)+=z;}}}
 Ok(h.into_iter().rev().filter(|&(_,c)|c!=0).map(|((q,p),c)|[q,p,c]).collect())
}
#[derive(Debug)]
pub struct ShearOrbit{pub rows:Vec<[i64;8]>,pub finite_time_log_stretch:Option<f64>}
pub fn canonical_shear_orbit(q:i64,p:i64,k:i64,steps:i64)->Result<ShearOrbit,&'static str>{
 let mut q=integer(q,-4,4)?;let mut p=integer(p,-4,4)?;integer(k,-2,2)?;integer(steps,0,8)?;
 let bounded=|x|integer(x,-1_000_000,1_000_000);
 let(mut a,mut b,mut c,mut d)=(1,0,0,1);let mut rows=vec![[q,p,a,b,c,d,2,1]];
 for _ in 0..steps{let t=2*k*q;let(oq,op)=(q,p);p=bounded(p+k*q*q)?;q=bounded(q+p)?;
  let na=bounded((1+t)*a+c)?;let nb=bounded((1+t)*b+d)?;let nc=bounded(t*a+c)?;let nd=bounded(t*b+d)?;
  a=na;b=nb;c=nc;d=nd;let det=a*d-b*c;let tr=a*a+b*b+c*c+d*d;
  if det!=1||q-p!=oq||p-k*(q-p)*(q-p)!=op{return Err("canonical certificate")}
  rows.push([q,p,a,b,c,d,tr,det]);
 }
 let tr=rows.last().unwrap()[6] as f64;let sigma=((tr+((tr-2.0)*(tr+2.0)).sqrt())/2.0).sqrt();
 Ok(ShearOrbit{rows,finite_time_log_stretch:if steps==0{None}else{Some(sigma.ln()/steps as f64)}})
}
#[derive(Debug)]
pub struct HarmonicCertificate{pub verlet:Vec<[i64;6]>,pub euler:Vec<[i64;6]>}
pub fn harmonic_step_certificate(q:i64,p:i64,steps:i64)->Result<HarmonicCertificate,&'static str>{
 integer(q,-4,4)?;integer(p,-4,4)?;integer(steps,0,4)?;
 let(mut vq,mut vp,mut vd,mut eq,mut ep,mut ed)=(q,p,1,q,p,1);
 let shadow=15*q*q+16*p*p;let energy=q*q+p*p;
 let row=|q,p,d|[q,p,d,q*q+p*p,2*d*d,15*q*q+16*p*p];let mut verlet=vec![row(q,p,1)];let mut euler=vec![row(q,p,1)];
 for i in 1..=steps{let(nq,np)=(28*vq+16*vp,-15*vq+28*vp);vq=nq;vp=np;vd*=32;
  let(nq,np)=(2*eq+ep,-eq+2*ep);eq=nq;ep=np;ed*=2;
  let v=row(vq,vp,vd);let e=row(eq,ep,ed);
  if v[5]!=shadow*vd*vd||e[3]!=energy*5_i64.pow(i as u32){return Err("energy certificate")}
  verlet.push(v);euler.push(e);
 }Ok(HarmonicCertificate{verlet,euler})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{if s=="-"{vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
 fn rows3(s:&str)->Vec<[i64;3]>{ints(s).chunks(3).map(|v|[v[0],v[1],v[2]]).collect()}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/hamiltonian-maps.txt").lines();assert_eq!(lines.clone().count(),210);
  for line in lines{let a:Vec<_>=line.split('|').collect();match a[0]{
   "B"=>assert_eq!(planar_poisson_bracket(&rows3(a[1]),&rows3(a[2])).unwrap(),rows3(a[3])),
   "R"=>{let v=ints(a[1]);assert!(canonical_shear_orbit(v[0],v[1],v[2],v[3]).is_err());},
   "S"=>{let v=ints(a[1]);let r=canonical_shear_orbit(v[0],v[1],v[2],v[3]).unwrap();assert_eq!(r.rows.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[2]));
    if a[3]=="-"{assert!(r.finite_time_log_stretch.is_none());}else{assert!((r.finite_time_log_stretch.unwrap()-a[3].parse::<f64>().unwrap()).abs()<1e-12);}},
   "H"=>{let v=ints(a[1]);let r=harmonic_step_certificate(v[0],v[1],v[2]).unwrap();assert_eq!(r.verlet.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[2]));assert_eq!(r.euler.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[3]));},
   _=>panic!("invalid fixture")
  }}
 }
 #[test]fn guards(){for [q,p,k,n] in [[5,0,0,1],[0,0,3,1],[0,0,0,9],[1,1,2,8],[i64::MIN,0,0,0],[0,i64::MAX,0,0]]{assert!(canonical_shear_orbit(q,p,k,n).is_err());}
  assert!(harmonic_step_certificate(0,0,5).is_err());assert!(harmonic_step_certificate(0,0,-1).is_err());assert!(planar_poisson_bracket(&[[i64::MIN,0,1]],&[]).is_err());assert!(planar_poisson_bracket(&[[3,2,1]],&[]).is_err());assert!(planar_poisson_bracket(&[[1,1,17]],&[]).is_err());
  assert!(planar_poisson_bracket(&[[0,0,1];16],&[]).is_err());assert_eq!(planar_poisson_bracket(&[[1,0,1],[1,0,-1]],&[[0,1,1]]).unwrap(),Vec::<Term>::new());assert_eq!(canonical_shear_orbit(0,0,0,8).unwrap().rows[8],[0,0,1,8,0,1,66,1]);
 }
}
