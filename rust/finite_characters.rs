//! Exact finite complex representation certificates on #108's group checker.
#[path="finite_algebra.rs"] mod finite_algebra;
type Z=[i64;2];type Matrix=Vec<Vec<Z>>;type Rep=Vec<Matrix>;type R<T>=Result<T,&'static str>;
fn add(a:Z,b:Z)->Z{[a[0]+b[0],a[1]+b[1]]}fn mul(a:Z,b:Z)->Z{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}fn conj(a:Z)->Z{[a[0],-a[1]]}
fn sum(x:impl Iterator<Item=Z>)->Z{x.fold([0,0],add)}fn inner(a:&[Z],b:&[Z])->Z{sum(a.iter().zip(b).map(|(&x,&y)|mul(conj(x),y)))}
fn scale(a:Z,k:i64)->Z{[a[0]*k,a[1]*k]}
fn gcd(mut a:i64,mut b:i64)->i64{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t;}a}
fn q(a:i64,b:i64)->String{let g=gcd(a,b);if b/g==1{(a/g).to_string()}else{format!("{}/{}",a/g,b/g)}}
struct Group<'a>{t:&'a[Vec<usize>],e:usize,inv:&'a[usize],n:usize,classes:Vec<Vec<usize>>}
fn group<'a>(t:&'a[Vec<usize>],e:usize,inv:&'a[usize])->R<Group<'a>>{
 let n=t.len();if !(1..=24).contains(&n){return Err("group order")}if !finite_algebra::check_finite_group_table(t,e,inv)?{return Err("not a group")}
 let mut seen=vec![false;n];let mut classes=vec![];for i in 0..n{if seen[i]{continue}let mut c:Vec<usize>=(0..n).map(|g|t[t[g][i]][inv[g]]).collect();c.sort_unstable();c.dedup();for &j in &c{seen[j]=true;}classes.push(c)}
 Ok(Group{t,e,inv,n,classes})
}
#[derive(Debug,PartialEq,Eq)]pub struct Representation{pub dimension:usize,pub character:Vec<Z>,pub class_character:Vec<Z>,pub kernel:Vec<usize>,pub faithful:bool,pub character_norm:i64,pub irreducible:bool,pub product_entries_checked:usize,pub scalar_products:usize,pub certificate_valid:bool}
fn certify(g:&Group,m:&[Matrix])->R<Representation>{
 let n=g.n;if m.len()!=n{return Err("matrix count")}let d=m[0].len();if !(1..=8).contains(&d)||m.iter().any(|a|a.len()!=d||a.iter().any(|r|r.len()!=d||r.iter().any(|z|z.iter().any(|x|!(-16..=16).contains(x))))){return Err("matrix shape/component")}
 let isid=|a:&Matrix|(0..d).all(|i|(0..d).all(|j|a[i][j]==[if i==j{1}else{0},0]));
 if !isid(&m[g.e]){return Err("representation identity failed")}
 for a in 0..n{for b in 0..n{for i in 0..d{for j in 0..d{if sum((0..d).map(|k|mul(m[a][i][k],m[b][k][j])))!=m[g.t[a][b]][i][j]{return Err("representation product failed")}}}}}
 let ch:Vec<Z>=m.iter().map(|a|sum((0..d).map(|i|a[i][i]))).collect();let cc:Vec<Z>=g.classes.iter().map(|c|ch[c[0]]).collect();
 if !g.classes.iter().enumerate().all(|(i,c)|c.iter().all(|&j|ch[j]==cc[i]))||!(0..n).all(|i|conj(ch[i])==ch[g.inv[i]]){return Err("character conjugacy certificate failed")}
 let kernel:Vec<usize>=(0..n).filter(|&i|isid(&m[i])).collect();let self_norm=inner(&ch,&ch);let nn=n as i64;
 if self_norm[1]!=0||self_norm[0]%nn!=0||self_norm[0]<nn{return Err("integer norm certificate failed")}
 let faithful=kernel.len()==1;
 Ok(Representation{dimension:d,character:ch,class_character:cc,kernel,faithful,character_norm:self_norm[0]/nn,irreducible:self_norm[0]==nn,product_entries_checked:n*n*d*d,scalar_products:n*n*d*d*d,certificate_valid:true})
}
#[derive(Debug,PartialEq,Eq)]pub struct RepresentationCertificate{pub representation:Representation,pub conjugacy_classes:Vec<Vec<usize>>}
pub fn finite_representation(t:&[Vec<usize>],e:usize,inv:&[usize],m:&[Matrix])->R<RepresentationCertificate>{
 let g=group(t,e,inv)?;Ok(RepresentationCertificate{representation:certify(&g,m)?,conjugacy_classes:g.classes})
}
#[derive(Debug,PartialEq,Eq)]pub struct Decomposition{
 pub order:usize,pub conjugacy_classes:Vec<Vec<usize>>,pub representations:Vec<Representation>,pub inner_products:Vec<Vec<[String;2]>>,pub orthonormal:bool,pub sum_squared_dimensions:usize,pub complete:bool,pub regular_character:Vec<Z>,pub regular_multiplicities:Option<Vec<i64>>,pub regular_reconstruction:Option<Vec<Z>>,pub target:Option<Representation>,pub target_multiplicities:Option<Vec<i64>>,pub target_reconstruction:Option<Vec<Z>>,pub certificate_valid:bool
}
pub fn finite_character_decomposition(t:&[Vec<usize>],e:usize,inv:&[usize],representations:&[Rep],target:Option<&[Matrix]>)->R<Decomposition>{
 let g=group(t,e,inv)?;let n=g.n;let nn=n as i64;if representations.is_empty()||representations.len()>n{return Err("candidate count")}
 let reps:Vec<Representation>=representations.iter().map(|m|certify(&g,m)).collect::<R<_>>()?;let target_rep=target.map(|m|certify(&g,m)).transpose()?;
 let chars:Vec<&[Z]>=reps.iter().map(|r|r.character.as_slice()).collect();let nums:Vec<Vec<Z>>=chars.iter().map(|a|chars.iter().map(|b|inner(a,b)).collect()).collect();
 let ortho=nums.iter().enumerate().all(|(i,r)|r.iter().enumerate().all(|(j,&z)|z==[if i==j{nn}else{0},0]));
 let sd=reps.iter().map(|r|r.dimension*r.dimension).sum::<usize>();let complete=ortho&&sd==n&&reps.len()==g.classes.len();let regular:Vec<Z>=(0..n).map(|i|[if i==e{nn}else{0},0]).collect();
 let reconstruct=|m:&[i64]|(0..n).map(|i|sum(chars.iter().zip(m).map(|(c,&x)|scale(c[i],x)))).collect::<Vec<_>>();
 let multiplicities=|c:&[Z]|->R<Vec<i64>>{chars.iter().map(|a|{let z=inner(a,c);if z[1]!=0||z[0]<0||z[0]%nn!=0{return Err("multiplicity certificate failed")}Ok(z[0]/nn)}).collect()};
 let(mut rm,mut rr,mut tm,mut tr)=(None,None,None,None);
 if complete{let x=multiplicities(&regular)?;let y=reconstruct(&x);if !x.iter().zip(&reps).all(|(&k,r)|k==r.dimension as i64)||y!=regular{return Err("regular certificate failed")}rm=Some(x);rr=Some(y);
  if let Some(ref r)=target_rep{let x=multiplicities(&r.character)?;let y=reconstruct(&x);if y!=r.character||x.iter().zip(&reps).map(|(&k,a)|k*a.dimension as i64).sum::<i64>()!=r.dimension as i64{return Err("target certificate failed")}tm=Some(x);tr=Some(y);}
 }
 Ok(Decomposition{order:n,conjugacy_classes:g.classes,representations:reps,inner_products:nums.iter().map(|r|r.iter().map(|z|[q(z[0],nn),q(z[1],nn)]).collect()).collect(),orthonormal:ortho,sum_squared_dimensions:sd,complete,regular_character:regular,regular_multiplicities:rm,regular_reconstruction:rr,target:target_rep,target_multiplicities:tm,target_reconstruction:tr,certificate_valid:true})
}
#[cfg(test)]mod tests{use super::*;#[test]fn cyclic(){let t=(0..4).map(|i|(0..4).map(|j|(i+j)%4).collect()).collect::<Vec<_>>();let z=[[1,0],[0,1],[-1,0],[0,-1]];let reps:Vec<Rep>=(0..4).map(|k|(0..4).map(|g|vec![vec![z[k*g%4]]]).collect()).collect();let x=finite_character_decomposition(&t,0,&[0,3,2,1],&reps,Some(&reps[1])).unwrap();assert!(x.complete);assert_eq!(x.target_multiplicities,Some(vec![0,1,0,0]));}}
