// Bounded exact real projective and transfer-matrix reference; Rust 2015 and 2021.
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
#[derive(Debug)]
pub struct Decimation{pub rows:Vec<[i64;10]>,pub fixed_points:[[i64;4];2]}
pub fn ising_decimation_certificate(n:i64,d:i64,steps:i64)->Result<Decimation,&'static str>{
 integer(d,1,8)?;integer(n,-d,d)?;integer(steps,0,3)?;
 let(mut u,mut v,mut b)=(n,d,1_i64);let mut rows=Vec::new();
 for i in 0..=steps{rows.push([b,u,v,v+u,v-u,2*v,2*u,v,b*n.pow((b-1) as u32),d.pow((b-1) as u32)]);
  if i==steps{break}let(diag,off,nu,nv)=(v+u,v-u,u*u,v*v);
  if diag*diag+off*off!=2*(nv+nu)||2*diag*off!=2*(nv-nu){return Err("transfer square certificate")}
  u=nu;v=nv;b*=2;
 }Ok(Decimation{rows,fixed_points:[[0,1,0,1],[1,1,2,1]]})
}
fn matrix(m:[i64;4])->Result<i64,&'static str>{for &x in &m{integer(x,-4,4)?;}let det=m[0]*m[3]-m[1]*m[2];if det==0{Err("singular projective matrix")}else{Ok(det)}}
fn point(p:[i64;2])->Result<(),&'static str>{for &x in &p{integer(x,-4,4)?;}if p==[0,0]{Err("zero homogeneous point")}else{Ok(())}}
fn wedge(p:[i64;2],q:[i64;2])->i64{p[0]*q[1]-p[1]*q[0]}
fn image(a:[i64;4],p:[i64;2])->[i64;2]{[a[0]*p[0]+a[1]*p[1],a[2]*p[0]+a[3]*p[1]]}
fn wedges(p:[[i64;2];4])->[i64;6]{[wedge(p[0],p[1]),wedge(p[0],p[2]),wedge(p[0],p[3]),wedge(p[1],p[2]),wedge(p[1],p[3]),wedge(p[2],p[3])]}
fn equal_ratio(a:[i64;2],b:[i64;2])->bool{a[0]*b[1]==b[0]*a[1]}
#[derive(Debug)]
pub struct CrossRatio{pub determinant:i64,pub transformed:[[i64;2];4],pub wedge_products:[i64;6],pub transformed_wedges:[i64;6],pub ratio:[i64;2],pub transformed_ratio:[i64;2]}
pub fn projective_cross_ratio_certificate(m:[i64;4],p:[[i64;2];4])->Result<CrossRatio,&'static str>{
 let det=matrix(m)?;for &q in &p{point(q)?;}let w=wedges(p);
 if w.iter().any(|&x|x==0){return Err("distinct projective points required")}
 let transformed=[image(m,p[0]),image(m,p[1]),image(m,p[2]),image(m,p[3])];let z=wedges(transformed);
 if z.iter().zip(w.iter()).any(|(&x,&y)|x!=det*y){return Err("wedge certificate")}
 let ratio=[w[1]*w[4],w[2]*w[3]];let tr=[z[1]*z[4],z[2]*z[3]];
 if !equal_ratio(ratio,tr){return Err("cross ratio certificate")}
 Ok(CrossRatio{determinant:det,transformed,wedge_products:w,transformed_wedges:z,ratio,transformed_ratio:tr})
}
#[derive(Debug)]
pub struct TwoPoint{pub determinant:i64,pub transformed:[[i64;2];2],pub correlator:[i64;2],pub transformed_correlator:[i64;2],pub derivatives:[[i64;2];2],pub weighted:[i64;2]}
pub fn two_point_weight_certificate(m:[i64;4],p:[i64;2],q:[i64;2])->Result<TwoPoint,&'static str>{
 let det=matrix(m)?;point(p)?;point(q)?;let w=wedge(p,q);let(u,v)=(image(m,p),image(m,q));let z=wedge(u,v);
 if w==0||p[1]==0||q[1]==0||u[1]==0||v[1]==0{return Err("distinct finite input and output chart points required")}
 if z!=det*w{return Err("wedge certificate")}
 let corr=[(p[1]*q[1]).pow(2),w*w];let tc=[(u[1]*v[1]).pow(2),z*z];let dx=[det*p[1].pow(2),u[1].pow(2)];let dy=[det*q[1].pow(2),v[1].pow(2)];
 let weighted=[tc[0]*dx[0]*dy[0],tc[1]*dx[1]*dy[1]];
 if !equal_ratio(corr,weighted){return Err("weight covariance certificate")}
 Ok(TwoPoint{determinant:det,transformed:[u,v],correlator:corr,transformed_correlator:tc,derivatives:[dx,dy],weighted})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn mat(s:&str)->[i64;4]{let a=ints(s);[a[0],a[1],a[2],a[3]]}
 fn points(s:&str)->Vec<[i64;2]>{ints(s).chunks(2).map(|x|[x[0],x[1]]).collect()}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/scale-conformal.txt").lines();assert_eq!(lines.clone().count(),264);
  for line in lines{let a:Vec<_>=line.split('|').collect();match a[0]{
   "R"=>{let v=ints(a[1]);let r=ising_decimation_certificate(v[0],v[1],v[2]).unwrap();assert_eq!(r.rows.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[2]));assert_eq!(r.fixed_points.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[3]));},
   "C"=>{let p=points(a[2]);let r=projective_cross_ratio_certificate(mat(a[1]),[p[0],p[1],p[2],p[3]]).unwrap();assert_eq!(r.transformed.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[3]));
    let mut v=vec![r.determinant];v.extend_from_slice(&r.wedge_products);v.extend_from_slice(&r.transformed_wedges);v.extend_from_slice(&r.ratio);v.extend_from_slice(&r.transformed_ratio);assert_eq!(v,ints(a[4]));},
   "T"=>{let p=points(a[2]);let r=two_point_weight_certificate(mat(a[1]),p[0],p[1]).unwrap();assert_eq!(r.transformed.iter().flatten().cloned().collect::<Vec<_>>(),ints(a[3]));let mut v=vec![r.determinant];v.extend_from_slice(&r.correlator);v.extend_from_slice(&r.transformed_correlator);v.extend_from_slice(&r.derivatives[0]);v.extend_from_slice(&r.derivatives[1]);v.extend_from_slice(&r.weighted);assert_eq!(v,ints(a[4]));},
   _=>panic!("unknown fixture")
  }}
 }
 #[test]fn guards(){
  for [n,d,k] in [[1,0,0],[1,9,0],[9,8,0],[-9,8,0],[1,1,4],[1,1,-1],[i64::MIN,1,0],[1,i64::MAX,0]]{assert!(ising_decimation_certificate(n,d,k).is_err());}
  let p=[[1,0],[0,1],[1,1],[2,1]];let m=[1,0,0,1];
  assert!(projective_cross_ratio_certificate([1,2,2,4],p).is_err());assert!(projective_cross_ratio_certificate([i64::MAX,0,0,1],p).is_err());assert!(projective_cross_ratio_certificate(m,[[0,0],p[1],p[2],p[3]]).is_err());assert!(projective_cross_ratio_certificate(m,[[1,0],[2,0],p[2],p[3]]).is_err());
  assert!(two_point_weight_certificate(m,[1,0],[1,1]).is_err());assert!(two_point_weight_certificate([0,1,1,0],[0,1],[1,1]).is_err());assert!(two_point_weight_certificate(m,[1,1],[2,2]).is_err());assert!(two_point_weight_certificate([1,1,1,1],[1,1],[2,1]).is_err());
  assert_eq!(projective_cross_ratio_certificate([0,1,1,0],p).unwrap().transformed[1],[1,0]);let r=ising_decimation_certificate(-1,2,3).unwrap();assert_eq!((r.rows[1][1],r.rows[3][8],r.rows[3][9]),(1,-8,128));
 }
}
