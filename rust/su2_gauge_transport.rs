//! Exact bounded rational SU(2) quaternion reference.
pub type Quaternion=[i64;5];pub type Edge=(usize,usize,Quaternion);type Res<T>=Result<T,&'static str>;
const CAP:i128=1<<26;
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Transport{pub transport:Quaternion,pub steps:usize,pub closed:bool,pub trace:Option<[i64;2]>,pub factors:Vec<Quaternion>}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct GaugeCertificate{pub original:Transport,pub transformed:Transport,pub transformed_edges:Vec<Edge>,pub expected:Quaternion,pub covariance:bool,pub trace_invariant:Option<bool>}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Cocycle{pub composed:Quaternion,pub direct:Quaternion,pub consistent:bool}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t}a}
fn canonical(q:[i128;5])->Res<Quaternion>{
 let g=q.iter().fold(0,|d,&x|gcd(d,x));if g==0{return Err("zero homogeneous tuple")}
 let mut r=[0i64;5];let mut n=0i128;for i in 0..5{let x=q[i]/g;if x.abs()>CAP||(i==4&&x<=0){return Err("quaternion primitive cap")}r[i]=x as i64;if i<4{n+=x*x}}
 if n!=(r[4] as i128).pow(2){return Err("not a unit quaternion")}Ok(r)
}
fn quat(q:Quaternion)->Res<Quaternion>{
 if q.iter().any(|&v|v as i128>CAP||(v as i128) < -CAP)||q[4]<=0{return Err("bounded integer")}
 canonical([q[0] as i128,q[1] as i128,q[2] as i128,q[3] as i128,q[4] as i128])
}
fn mul(p:Quaternion,q:Quaternion)->Res<Quaternion>{
 let [a,b,c,d,s]=p.map(|x|x as i128);let [e,f,g,h,t]=q.map(|x|x as i128);
 canonical([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e,s*t])
}
fn inv([a,b,c,d,s]:Quaternion)->Quaternion{[a,-b,-c,-d,s]}
fn trace(q:Quaternion)->[i64;2]{let a=2*q[0];let b=q[4];let g=gcd(a as i128,b as i128) as i64;[a/g,b/g]}
pub fn su2_multiply(p:Quaternion,q:Quaternion)->Res<Quaternion>{mul(quat(p)?,quat(q)?)}
pub fn su2_inverse(p:Quaternion)->Res<Quaternion>{Ok(inv(quat(p)?))}
type Lookup=[[Option<Quaternion>;16];16];
fn edges(es:&[Edge])->Res<(Lookup,Vec<Edge>)>{
 if es.len()>64{return Err("at most 64 edges")}let mut lookup=[[None;16];16];let mut out=Vec::new();
 for &(u,v,q) in es{if u>=16||v>=16||u==v||lookup[u][v].is_some(){return Err("bounded unique undirected edge")}let q=quat(q)?;lookup[u][v]=Some(q);lookup[v][u]=Some(inv(q));out.push((u,v,q));}
 Ok((lookup,out))
}
fn path(p:&[usize])->Res<()>{if !(1..=33).contains(&p.len())||p.iter().any(|&x|x>=16){Err("bounded path")}else{Ok(())}}
fn transport(lookup:&Lookup,path:&[usize])->Res<Transport>{
 let mut q=[1,0,0,0,1];let mut factors=Vec::new();
 for v in path.windows(2){let a=lookup[v[0]][v[1]].ok_or("missing oriented edge")?;q=mul(a,q)?;factors.push(a);}
 let closed=path[0]==*path.last().unwrap();Ok(Transport{transport:q,steps:path.len()-1,closed,trace:if closed{Some(trace(q))}else{None},factors})
}
pub fn su2_transport(es:&[Edge],p:&[usize])->Res<Transport>{let(l,_)=edges(es)?;path(p)?;transport(&l,p)}
pub fn su2_gauge_certificate(es:&[Edge],p:&[usize],gs:&[Quaternion])->Res<GaugeCertificate>{
 let (lookup,es)=edges(es)?;path(p)?;
 if !(1..=16).contains(&gs.len())||p.iter().any(|&x|x>=gs.len())||es.iter().any(|&(u,v,_)|u>=gs.len()||v>=gs.len()){return Err("missing site gauges")}
 let gs=gs.iter().map(|&q|quat(q)).collect::<Res<Vec<_>>>()?;
 let mut transformed_edges=Vec::new();for &(u,v,q) in &es{transformed_edges.push((u,v,mul(mul(gs[v],q)?,inv(gs[u]))?));}
 let original=transport(&lookup,p)?;let transformed=su2_transport(&transformed_edges,p)?;
 let expected=mul(mul(gs[*p.last().unwrap()],original.transport)?,inv(gs[p[0]]))?;
 let covariance=expected==transformed.transport;let trace_invariant=if original.closed{Some(original.trace==transformed.trace)}else{None};
 if !covariance||trace_invariant==Some(false){return Err("exact covariance invariant")}
 Ok(GaugeCertificate{original,transformed,transformed_edges,expected,covariance,trace_invariant})
}
pub fn su2_cocycle(qab:Quaternion,qbc:Quaternion,qac:Quaternion)->Res<Cocycle>{
 let composed=mul(quat(qbc)?,quat(qab)?)?;let direct=quat(qac)?;
 Ok(Cocycle{composed,direct,consistent:composed==direct})
}
#[cfg(test)]mod tests{
 use super::*;use std::convert::TryInto;
 fn ints(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn q(s:&str)->Quaternion{ints(s).try_into().unwrap()}
 fn qs(s:&str)->Vec<Quaternion>{if s=="-"{vec![]}else{s.split(';').map(q).collect()}}
 fn path(s:&str)->Vec<usize>{ints(s).iter().map(|&x|x as usize).collect()}
 fn es(s:&str)->Vec<Edge>{s.split(';').map(|r|{let mut z=r.split(':');(z.next().unwrap().parse().unwrap(),z.next().unwrap().parse().unwrap(),q(z.next().unwrap()))}).collect()}
 fn tr(s:&str)->Option<[i64;2]>{if s=="-"{None}else{Some(ints(s).try_into().unwrap())}}
 #[test]fn exact_fixtures(){for line in include_str!("../tests/fixtures/su2-gauge-transport.tsv").lines(){let f:Vec<_>=line.split('|').collect();match f[0]{
 "m"=>assert_eq!(su2_multiply(q(f[1]),q(f[2])).unwrap(),q(f[3]),"{}",line),
 "i"=>assert_eq!(su2_inverse(q(f[1])).unwrap(),q(f[2]),"{}",line),
 "c"=>{let v=su2_cocycle(q(f[1]),q(f[2]),q(f[3])).unwrap();assert_eq!(v.composed,q(f[4]));assert_eq!(v.consistent,f[5]=="1");}
 "t"=>{let v=su2_transport(&es(f[1]),&path(f[2])).unwrap();assert_eq!(v.transport,q(f[3]));assert_eq!(v.trace,tr(f[4]));assert_eq!(v.factors,qs(f[5]));}
 "g"=>{let v=su2_gauge_certificate(&es(f[1]),&path(f[2]),&qs(f[3])).unwrap();assert_eq!(v.original.transport,q(f[4]));assert_eq!(v.transformed.transport,q(f[5]));assert_eq!(v.expected,q(f[5]));assert_eq!(v.transformed_edges,es(f[6]));assert_eq!(v.transformed.trace,tr(f[7]));assert_eq!(v.transformed.factors,qs(f[8]));assert!(v.covariance);assert_eq!(v.trace_invariant,if v.original.closed{Some(true)}else{None});}
 _=>panic!("bad fixture"),
 }}}
 #[test]fn guards(){let id=[1,0,0,0,1];let mut p=id;let q=[3,4,0,0,5];for _ in 0..11{p=su2_multiply(q,p).unwrap()}assert_eq!(p[4],5i64.pow(11));assert!(su2_multiply(q,p).is_err());assert!(su2_inverse([i64::MIN,0,0,0,1]).is_err());assert!(su2_inverse([1,1,0,0,1]).is_err());assert!(su2_transport(&[(0,0,id)],&[0]).is_err());assert!(su2_transport(&[(0,1,id),(1,0,id)],&[0,1]).is_err());assert!(su2_transport(&[],&[0,1]).is_err());assert!(su2_transport(&[],&[usize::MAX]).is_err());assert!(su2_transport(&[],&[0;34]).is_err());assert!(su2_gauge_certificate(&[(0,1,id)],&[0],&[id]).is_err());assert_eq!(su2_transport(&[],&[15]).unwrap().trace,Some([2,1]));}
}
