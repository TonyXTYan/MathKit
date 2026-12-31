//! Exact bounded finite Radon–Nikodym decomposition and shrinking interval spikes.
pub type Rational=(i128,i128);
const MAX:i64=1_000_000;
#[derive(Debug,Clone)]
pub struct Decomposition{pub dimension:usize,pub mu_total:i128,pub nu_total:i128,pub ac_masses:Vec<i128>,pub singular_masses:Vec<i128>,pub ac_total:i128,pub singular_total:i128,pub density:Vec<Option<Rational>>,
 pub absolutely_continuous:bool,pub absolute_continuity_witness:Option<usize>,pub mutually_singular:bool,pub singular_support:Vec<usize>,pub mu_null_atoms:Vec<usize>,pub integral:i128,pub ac_integral:i128,pub singular_integral:i128,pub density_integral:i128,pub certificate_valid:bool}
#[derive(Debug,Clone)]
pub struct Chain{pub dimension:usize,pub status:&'static str,pub nu_not_dominated_by_mu:Option<usize>,pub rho_not_dominated_by_nu:Option<usize>,pub densities:Option<(Vec<Option<Rational>>,Vec<Option<Rational>>,Vec<Option<Rational>>,Vec<Option<Rational>>)>,pub zero_extended:Vec<usize>,pub certificate_valid:bool}
#[derive(Debug,Clone)]
pub struct Interval{pub order:i128,pub left:Rational,pub right:Rational,pub integral_lower_bound:Rational}
#[derive(Debug,Clone)]
pub struct Spike{pub order:i64,pub point:Rational,pub epsilon:Rational,pub value:i128,pub support_measure:Rational,pub strict_superlevel_measure:Rational,pub integral:Rational,pub l1_norm:Rational,pub l2_norm_squared:Rational,pub essential_supremum:i128,pub pointwise_zero_from:i128,pub pointwise_limit:i128,pub dyadic_intervals:Vec<Interval>,pub dominator_integral_lower_bound:Rational,pub certificate_valid:bool}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{let r=a%b;a=b;b=r}a}
fn q(a:i128,b:i128)->Rational{let g=gcd(a,b);(a/g,b/g)}
fn vec(v:&[i64],n:usize,signed:bool)->Result<Vec<i128>,&'static str>{
 if v.len()!=n||v.iter().any(|x|!(if signed{-MAX}else{0}..=MAX).contains(x)){return Err("bounded matching atom vector")}
 Ok(v.iter().map(|x|*x as i128).collect())
}
fn measure(v:&[i64])->Result<Vec<i128>,&'static str>{if !(1..=64).contains(&v.len()){return Err("1–64 atoms")}vec(v,v.len(),false)}
fn dot(a:&[i128],b:&[i128])->i128{a.iter().zip(b).map(|(x,y)|x*y).sum()}
fn witness(a:&[i128],b:&[i128])->Option<usize>{a.iter().zip(b).position(|(x,y)|*x==0&&*y>0)}
fn density(a:&[i128],b:&[i128])->Vec<Option<Rational>>{a.iter().zip(b).map(|(x,y)|if *x==0{None}else{Some(q(*y,*x))}).collect()}
pub fn finite_radon_nikodym(mu:&[i64],nu:&[i64],f:&[i64])->Result<Decomposition,&'static str>{
 let mu=measure(mu)?;let n=mu.len();let nu=vec(nu,n,false)?;let f=vec(f,n,true)?;
 let ac:Vec<_>=mu.iter().zip(&nu).map(|(x,y)|if *x>0{*y}else{0}).collect();let sing:Vec<_>=mu.iter().zip(&nu).map(|(x,y)|if *x==0{*y}else{0}).collect();
 let d=density(&mu,&nu);let w=witness(&mu,&nu);let(total,ai,si)=(dot(&nu,&f),dot(&ac,&f),dot(&sing,&f));let mut transfer=0;
 for(i,r)in d.iter().enumerate(){if let Some((a,b))=r{let v=a*mu[i]*f[i];if v%b!=0{return Err("density transfer unresolved")}transfer+=v/b}}
 if total!=ai+si||transfer!=ai||nu.iter().zip(&ac).zip(&sing).any(|((v,a),b)|*v!=a+b){return Err("decomposition certificate failure")}
 Ok(Decomposition{dimension:n,mu_total:mu.iter().sum(),nu_total:nu.iter().sum(),ac_total:ac.iter().sum(),singular_total:sing.iter().sum(),mutually_singular:ac.iter().all(|v|*v==0),
 singular_support:sing.iter().enumerate().filter_map(|(i,v)|if *v>0{Some(i)}else{None}).collect(),mu_null_atoms:mu.iter().enumerate().filter_map(|(i,v)|if *v==0{Some(i)}else{None}).collect(),
 ac_masses:ac,singular_masses:sing,density:d,absolutely_continuous:w.is_none(),absolute_continuity_witness:w,integral:total,ac_integral:ai,singular_integral:si,density_integral:transfer,certificate_valid:true})
}
pub fn finite_density_chain(mu:&[i64],nu:&[i64],rho:&[i64])->Result<Chain,&'static str>{
 let mu=measure(mu)?;let n=mu.len();let nu=vec(nu,n,false)?;let rho=vec(rho,n,false)?;let wn=witness(&mu,&nu);let wr=witness(&nu,&rho);
 if wn.is_some()||wr.is_some(){return Ok(Chain{dimension:n,status:"hypotheses-fail",nu_not_dominated_by_mu:wn,rho_not_dominated_by_nu:wr,densities:None,zero_extended:vec![],certificate_valid:false})}
 let(a,b,c)=(density(&mu,&nu),density(&nu,&rho),density(&mu,&rho));let mut z=Vec::new();let mut product=Vec::new();
 for i in 0..n{match(a[i],b[i]){(None,_)=>product.push(None),(Some(_),None)=>{z.push(i);product.push(Some(q(0,1)))},(Some((p,q1)),Some((r,s)))=>product.push(Some(q(p*r,q1*s)))}}
 if product!=c{return Err("chain certificate failure")}
 Ok(Chain{dimension:n,status:"verified",nu_not_dominated_by_mu:None,rho_not_dominated_by_nu:None,densities:Some((a,b,c,product)),zero_extended:z,certificate_valid:true})
}
pub fn shrinking_interval_spike(n:i64,xp:i64,xd:i64,ep:i64,ed:i64,blocks:i64)->Result<Spike,&'static str>{
 if !(1..=MAX).contains(&n)||!(0..=MAX).contains(&xp)||!(1..=MAX).contains(&xd)||!(1..=MAX).contains(&ep)||!(1..=MAX).contains(&ed)||!(1..=20).contains(&blocks)||xp>xd{return Err("bounded spike parameters")}
 let(nn,xp,xd,ep,ed)=(n as i128,xp as i128,xd as i128,ep as i128,ed as i128);
 let intervals=(0..blocks as usize).map(|j|Interval{order:1i128<<j,left:q(1,1i128<<(j+1)),right:q(1,1i128<<j),integral_lower_bound:q(1,2)}).collect();
 Ok(Spike{order:n,point:q(xp,xd),epsilon:q(ep,ed),value:if xp>0&&nn*xp<xd{nn}else{0},support_measure:q(1,nn),strict_superlevel_measure:if nn*ed>ep{q(1,nn)}else{q(0,1)},
 integral:q(1,1),l1_norm:q(1,1),l2_norm_squared:q(nn,1),essential_supremum:nn,pointwise_zero_from:if xp==0{1}else{(xd+xp-1)/xp},pointwise_limit:0,dyadic_intervals:intervals,dominator_integral_lower_bound:q(blocks as i128,2),certificate_valid:true})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{if s=="-"{vec![]}else{s.split(',').map(|v|v.parse().unwrap()).collect()}}
 fn wide(s:&str)->Vec<i128>{if s=="-"{vec![]}else{s.split(',').map(|v|v.parse().unwrap()).collect()}}
 fn rat(s:&str)->Rational{let mut i=s.split('/');(i.next().unwrap().parse().unwrap(),i.next().unwrap().parse().unwrap())}
 fn ds(s:&str)->Vec<Option<Rational>>{s.split(',').map(|v|if v=="-"{None}else{Some(rat(v))}).collect()}
 fn ix(s:&str)->Option<usize>{if s=="-"{None}else{Some(s.parse().unwrap())}}
 #[test]fn fixtures(){for file in [include_str!("../tests/radon-nikodym-1.txt"),include_str!("../tests/radon-nikodym-2.txt"),include_str!("../tests/radon-nikodym-3.txt")].iter(){for line in file.lines(){
 let a:Vec<_>=line.split('|').collect();match a[0]{
 "d"=>{let r=finite_radon_nikodym(&ints(a[1]),&ints(a[2]),&ints(a[3])).unwrap();assert_eq!(r.mu_total,a[4].parse().unwrap());assert_eq!(r.nu_total,a[5].parse().unwrap());assert_eq!(r.ac_masses,wide(a[6]));assert_eq!(r.singular_masses,wide(a[7]));assert_eq!(r.ac_total,a[8].parse().unwrap());assert_eq!(r.singular_total,a[9].parse().unwrap());assert_eq!(r.density,ds(a[10]));assert_eq!(r.absolute_continuity_witness,ix(a[11]));assert_eq!(r.absolutely_continuous,a[11]=="-");assert_eq!(r.mutually_singular,a[12]=="1");assert_eq!(r.singular_support,ints(a[13]).iter().map(|v|*v as usize).collect::<Vec<_>>());assert_eq!(r.mu_null_atoms,ints(a[14]).iter().map(|v|*v as usize).collect::<Vec<_>>());assert_eq!(r.integral,a[15].parse().unwrap());assert_eq!(r.ac_integral,a[16].parse().unwrap());assert_eq!(r.singular_integral,a[17].parse().unwrap());assert_eq!(r.density_integral,r.ac_integral);assert!(r.certificate_valid);}
 "c"=>{let r=finite_density_chain(&ints(a[1]),&ints(a[2]),&ints(a[3])).unwrap();assert_eq!(r.nu_not_dominated_by_mu,ix(a[4]));assert_eq!(r.rho_not_dominated_by_nu,ix(a[5]));assert_eq!(r.certificate_valid,a[6]=="ok");if a[6]=="ok"{assert_eq!(r.densities,Some((ds(a[7]),ds(a[8]),ds(a[9]),ds(a[10]))));assert_eq!(r.zero_extended,ints(a[11]).iter().map(|v|*v as usize).collect::<Vec<_>>());}else{assert!(r.densities.is_none());assert_eq!(r.status,"hypotheses-fail");}}
 _=>{let v:Vec<i64>=a[1..7].iter().map(|v|v.parse().unwrap()).collect();let r=shrinking_interval_spike(v[0],v[1],v[2],v[3],v[4],v[5]).unwrap();assert_eq!(r.point,rat(a[7]));assert_eq!(r.epsilon,rat(a[8]));assert_eq!(r.value,a[9].parse().unwrap());assert_eq!(r.support_measure,rat(a[10]));assert_eq!(r.strict_superlevel_measure,rat(a[11]));assert_eq!(r.integral,rat(a[12]));assert_eq!(r.l1_norm,r.integral);assert_eq!(r.l2_norm_squared,rat(a[13]));assert_eq!(r.pointwise_zero_from,a[14].parse().unwrap());assert_eq!(r.dominator_integral_lower_bound,rat(a[15]));assert_eq!(r.dyadic_intervals.len(),v[5] as usize);for(j,b)in r.dyadic_intervals.iter().enumerate(){assert_eq!(b.order,1i128<<j);assert_eq!(b.left,(1,1i128<<(j+1)));assert_eq!(b.right,(1,1i128<<j));assert_eq!(b.integral_lower_bound,(1,2));}}
 }}}}
 #[test]fn guards(){assert!(finite_radon_nikodym(&[],&[],&[]).is_err());assert!(finite_radon_nikodym(&[0],&[1],&[1,2]).is_err());assert!(finite_radon_nikodym(&[0],&[-1],&[1]).is_err());assert!(finite_radon_nikodym(&[i64::MIN],&[0],&[0]).is_err());assert!(shrinking_interval_spike(0,0,1,1,1,1).is_err());assert!(shrinking_interval_spike(1,2,1,1,1,1).is_err());assert!(shrinking_interval_spike(1,0,1,0,1,1).is_err());assert!(shrinking_interval_spike(1,0,1,1,1,21).is_err());assert_eq!(finite_density_chain(&[1],&[0],&[0]).unwrap().zero_extended,vec![0]);}
}
