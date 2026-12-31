#[path="complex_schmidt.rs"] mod complex_schmidt;
use self::complex_schmidt::complex_schmidt;
pub type Z=[i64;2];pub type Site=(usize,usize,Vec<Z>);type R<T>=Result<T,&'static str>;
fn add(a:Z,b:Z)->Z{[a[0]+b[0],a[1]+b[1]]}fn mul(a:Z,b:Z)->Z{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}fn conj(a:Z)->Z{[a[0],-a[1]]}fn norm2(a:Z)->i64{a[0]*a[0]+a[1]*a[1]}fn sum(xs:impl Iterator<Item=Z>)->Z{xs.fold([0,0],add)}
fn read(chain:&[Site],p:usize)->R<()>{if !(2..=4).contains(&chain.len()){return Err("chain length")}let mut prev=1;for(i,s)in chain.iter().enumerate(){if !(1..=2).contains(&s.0)||!(1..=2).contains(&s.1)||s.0!=prev||(i+1==chain.len()&&s.1!=1){return Err("open bond mismatch")}prev=s.1;if s.2.len()!=s.0*p*s.1||s.2.iter().flatten().any(|v|!(-2..=2).contains(v)){return Err("site entries shape or cap")}}Ok(())}
fn at(s:&Site,p:usize,l:usize,k:usize,r:usize)->Z{s.2[(l*p+k)*s.1+r]}
fn contract(chain:&[Site],p:usize,physical:&[usize])->Z{let mut v=vec![[1,0]];for(s,&k)in chain.iter().zip(physical){v=(0..s.1).map(|r|sum(v.iter().enumerate().map(|(l,&x)|mul(x,at(s,p,l,k,r))))).collect();}v[0]}
fn count(chain:&[Site])->usize{chain.iter().map(|s|s.0*s.1).sum()}
fn rational(n:i64,d:i64)->[i64;2]{let(mut a,mut b)=(n.abs(),d);while b!=0{(a,b)=(b,a%b)}[n/a,d/a]}
#[derive(Debug)]pub struct SchmidtSummary{pub rank:usize,pub norm_squared:i64,pub determinant_numerator:i64,pub probabilities:[f64;2]}
#[derive(Debug)]pub struct MpsMpoResult{pub sites:usize,pub dimension:usize,pub amplitudes:Vec<Z>,pub dense_operator:Vec<Vec<Z>>,pub applied_sites:Vec<Site>,pub applied_amplitudes:Vec<Z>,pub dense_applied:Vec<Z>,pub norm_squared:i64,pub expectation:Z,pub normalized_expectation:Option<[[i64;2];2]>,pub hermitian:bool,pub schmidt_status:&'static str,pub schmidt:Option<SchmidtSummary>,pub complex_product_counts:[usize;6]}
pub fn mps_mpo_exact(m:&[Site],o:&[Site])->R<MpsMpoResult>{
 read(m,2)?;read(o,4)?;let n=m.len();if o.len()!=n{return Err("chain lengths differ")}let d=1usize<<n;
 let basis:Vec<Vec<usize>>=(0..d).map(|a|(0..n).map(|i|(a>>(n-i-1))&1).collect()).collect();
 let psi:Vec<Z>=basis.iter().map(|p|contract(m,2,p)).collect();
 let dense:Vec<Vec<Z>>=basis.iter().map(|p|basis.iter().map(|q|contract(o,4,&p.iter().zip(q).map(|(&u,&v)|2*u+v).collect::<Vec<_>>())).collect()).collect();
 let mut applied=vec![];for(s,t)in m.iter().zip(o){let(l,r)=(s.0*t.0,s.1*t.1);let mut z=vec![];for a in 0..l{for p in 0..2{for b in 0..r{z.push(sum((0..2).map(|u|mul(at(t,4,a/s.0,2*p+u,b/s.1),at(s,2,a%s.0,u,b%s.1)))));}}}applied.push((l,r,z));}
 let result:Vec<_>=basis.iter().map(|p|contract(&applied,2,p)).collect();let dense_result:Vec<_>=dense.iter().map(|row|sum(row.iter().zip(&psi).map(|(&z,&x)|mul(z,x)))).collect();
 if result!=dense_result{return Err("exact product mismatch")}
 let ns:i64=psi.iter().copied().map(norm2).sum();let e=sum(psi.iter().zip(&result).map(|(&z,&v)|mul(conj(z),v)));
 let herm=(0..d).all(|i|(0..d).all(|j|dense[i][j]==conj(dense[j][i])));if herm&&e[1]!=0{return Err("Hermitian expectation mismatch")}
 let (status,schmidt)=if ns==0{("zero-state",None)}else if psi.iter().flatten().any(|v|v.abs()>16){("parent-component-cap",None)}else{let v=complex_schmidt(&[psi[..d/2].to_vec(),psi[d/2..].to_vec()])?;("available",Some(SchmidtSummary{rank:v.rank,norm_squared:v.norm_squared,determinant_numerator:v.determinant_numerator,probabilities:v.probabilities}))};
 let c=[d*count(m),d*d*count(o),4*count(&applied),d*count(&applied),d*d,d];
 Ok(MpsMpoResult{sites:n,dimension:d,amplitudes:psi,dense_operator:dense,applied_sites:applied,applied_amplitudes:result,dense_applied:dense_result,norm_squared:ns,expectation:e,normalized_expectation:if ns==0{None}else{Some([rational(e[0],ns),rational(e[1],ns)])},hermitian:herm,schmidt_status:status,schmidt,complex_product_counts:c})
}
#[cfg(test)]mod tests{
 use super::*;
 fn flat(v:&[i64])->String{v.iter().map(|v|v.to_string()).collect::<Vec<_>>().join(",")}
 fn zflat(z:&[Z])->String{flat(&z.iter().flatten().copied().collect::<Vec<_>>())}
 fn encode(c:&[Site])->String{c.iter().map(|s|format!("{},{},{}",s.0,s.1,zflat(&s.2))).collect::<Vec<_>>().join(";")}
 fn readsites(c:&str)->Vec<Site>{c.split(';').map(|t|{let v:Vec<i64>=t.split(',').map(|v|v.parse().unwrap()).collect();(v[0] as usize,v[1] as usize,v[2..].chunks(2).map(|z|[z[0],z[1]]).collect())}).collect()}
 #[test]fn fixtures(){for data in [include_str!("../tests/fixtures/mps-mpo-2.tsv"),include_str!("../tests/fixtures/mps-mpo-3.tsv"),include_str!("../tests/fixtures/mps-mpo-4.tsv")].iter(){for line in data.lines(){let s:Vec<_>=line.split('\t').collect();let z=mps_mpo_exact(&readsites(s[0]),&readsites(s[1])).unwrap();let sch=match &z.schmidt{None=>"null".into(),Some(v)=>{let t=v.norm_squared as f64;let det=v.determinant_numerator as f64;assert!((v.probabilities[1]-det/(t*(t+(t*t-4.*det).sqrt())/2.)).abs()<1e-14);flat(&[v.rank as i64,v.norm_squared,v.determinant_numerator])}};let fields=[zflat(&z.amplitudes),zflat(&z.dense_operator.iter().flatten().copied().collect::<Vec<_>>()),encode(&z.applied_sites),zflat(&z.applied_amplitudes),z.norm_squared.to_string(),flat(&z.expectation),z.normalized_expectation.map(|v|zflat(&v)).unwrap_or("null".into()),(z.hermitian as u8).to_string(),z.schmidt_status.into(),sch,flat(&z.complex_product_counts.iter().map(|&v|v as i64).collect::<Vec<_>>())];assert_eq!(fields,s[2..]);assert_eq!(z.applied_amplitudes,z.dense_applied);}}}
 #[test]fn guards(){let x=(1,1,vec![[1,0],[0,0]]);let i=(1,1,vec![[1,0],[0,0],[0,0],[1,0]]);let o=[i.clone(),i.clone()];for m in [vec![],vec![x.clone()],vec![x.clone();5],vec![(0,1,vec![]),x.clone()],vec![(1,2,vec![[1,0];4]),x.clone()],vec![x.clone(),(1,2,vec![])],vec![x.clone(),(1,1,vec![[3,0],[0,0]])],vec![x.clone(),(1,1,vec![[i64::MIN,0],[0,0]])]]{assert!(mps_mpo_exact(&m,&o).is_err())}assert!(mps_mpo_exact(&[x.clone(),x],&[i.clone(),i.clone(),i]).is_err());}
}
