//! Exact 0–2D oriented simplicial complex and F2 certificate reference.
use std::collections::{BTreeSet,BTreeMap};
type Mask=u128;
pub type Chains=Vec<Vec<usize>>;
pub type Groups=Vec<Chains>;
pub type SparseMatrix=Vec<Vec<(usize,i32)>>;
type Err=String;
fn closure(facets:&[Vec<i64>])->Result<Groups,Err>{
 if facets.len()>32{return Err("facets".into())}
 let mut sets:Vec<BTreeSet<Vec<usize>>>=vec![BTreeSet::new();3];
 for raw in facets{
  if raw.is_empty()||raw.len()>3||raw.iter().any(|x|*x<0||*x>31){return Err("bounded simplex".into())}
  let mut f:Vec<_>=raw.iter().map(|&x|x as usize).collect();f.sort_unstable();if f.windows(2).any(|v|v[0]==v[1]){return Err("duplicate vertex in simplex".into())}
  for m in 1..(1usize<<f.len()){let v:Vec<_>=f.iter().enumerate().filter_map(|(i,&x)|if m&(1<<i)!=0{Some(x)}else{None}).collect();sets[v.len()-1].insert(v);}
 }
 Ok(sets.into_iter().map(|s|s.into_iter().collect()).collect())
}
fn boundary(domain:&Chains,range:&Chains)->SparseMatrix{
 let index:BTreeMap<_,_>=range.iter().enumerate().map(|(i,v)|(v.clone(),i)).collect();
 domain.iter().map(|v|{
  let mut col:Vec<_>=(0..v.len()).map(|i|{let mut face=v.clone();face.remove(i);(index[&face],if i%2==0{1}else{-1})}).collect();col.sort_unstable();col
 }).collect()
}
fn check_chain(b1:&SparseMatrix,b2:&SparseMatrix,n:usize)->Result<(),Err>{
 for col in b2{let mut v=vec![0;n];for &(i,s) in col{for &(j,t) in &b1[i]{v[j]+=s*t;}}if v.iter().any(|&x|x!=0){return Err("integer boundary squared certificate".into())}}
 Ok(())
}
fn mask(col:&Vec<(usize,i32)>)->Mask{col.iter().fold(0,|m,&(i,_)|m^(1u128<<i))}
fn support(m:Mask,n:usize)->Vec<usize>{(0..n).filter(|&i|m&(1u128<<i)!=0).collect()}
fn insert(mut v:Mask,basis:&mut [Option<(Mask,Mask)>],mut combo:Mask)->(bool,Mask){
 for p in (0..basis.len()).rev(){if v&(1u128<<p)!=0{if let Some((w,c))=basis[p]{v^=w;combo^=c;}else{basis[p]=Some((v,combo));return (true,combo)}}}
 (false,combo)
}
fn reduction(columns:&[Mask],n:usize)->(Vec<Mask>,Vec<Mask>){
 let mut basis=vec![None;n];let(mut image,mut kernel)=(Vec::new(),Vec::new());
 for (j,&v) in columns.iter().enumerate(){let (ok,combo)=insert(v,&mut basis,1u128<<j);if ok{image.push(v)}else{kernel.push(combo)}}
 (image,kernel)
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct SimplicialHomology{
 pub simplices:Groups,pub boundary_matrices:Vec<SparseMatrix>,pub ranks:[usize;2],pub betti:[usize;3],pub euler:i64,
 pub cycle_basis:Groups,pub boundary_basis:Groups,pub homology_representatives:Groups,
}
pub fn simplicial_homology(facets:&[Vec<i64>])->Result<SimplicialHomology,Err>{
 let simplices=closure(facets)?;let n=[simplices[0].len(),simplices[1].len(),simplices[2].len()];
 let b1=boundary(&simplices[1],&simplices[0]);let b2=boundary(&simplices[2],&simplices[1]);check_chain(&b1,&b2,n[0])?;
 let red=[reduction(&vec![0;n[0]],0),reduction(&b1.iter().map(mask).collect::<Vec<_>>(),n[0]),reduction(&b2.iter().map(mask).collect::<Vec<_>>(),n[1]),reduction(&[],n[2])];
 let(mut h,mut c,mut b)=(Vec::new(),Vec::new(),Vec::new());let mut betti=[0;3];
 for k in 0..3{
  let mut piv=vec![None;n[k]];let image=&red[k+1].0;let kernel=&red[k].1;let mut rep=Vec::new();
  for &m in image{if !insert(m,&mut piv,0).0{return Err("boundary basis certificate".into())}}
  for &m in kernel{if insert(m,&mut piv,0).0{rep.push(m)}}
  if n[k].checked_sub(red[k].0.len()+image.len())!=Some(rep.len()){return Err("rank/nullity certificate".into())}
  h.push(rep.iter().map(|&m|support(m,n[k])).collect());c.push(kernel.iter().map(|&m|support(m,n[k])).collect());b.push(image.iter().map(|&m|support(m,n[k])).collect());betti[k]=rep.len();
 }
 let euler=n[0] as i64-n[1] as i64+n[2] as i64;if euler!=betti[0] as i64-betti[1] as i64+betti[2] as i64{return Err("Euler certificate".into())}
 Ok(SimplicialHomology{simplices,boundary_matrices:vec![b1,b2],ranks:[red[1].0.len(),red[2].0.len()],betti,euler,cycle_basis:c,boundary_basis:b,homology_representatives:h})
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct CircleDegree{pub steps:Vec<i64>,pub edge_coefficients:Vec<i64>,pub degree:i64,pub collapsed_edges:usize,pub net_steps:i64}
pub fn simplicial_circle_degree(size:i64,path:&[i64])->Result<CircleDegree,Err>{
 if !(3..=32).contains(&size)||!(2..=257).contains(&path.len())||path.iter().any(|&x|x<0||x>=size){return Err("bounded path".into())}
 if path.first()!=path.last(){return Err("path must be explicitly closed".into())}
 let mut steps=Vec::new();let mut coeff=vec![0;size as usize];
 for edge in path.windows(2){let(a,b)=(edge[0],edge[1]);if a==b{steps.push(0)}else if (a+1)%size==b{steps.push(1);coeff[a as usize]+=1}else if (b+1)%size==a{steps.push(-1);coeff[b as usize]-=1}else{return Err("not a target edge".into())}}
 let net:i64=steps.iter().sum();let degree=net/size;if net%size!=0||coeff.iter().any(|&c|c!=degree){return Err("degree certificate".into())}
 let collapsed_edges=steps.iter().filter(|&&x|x==0).count();Ok(CircleDegree{steps,edge_coefficients:coeff,degree,collapsed_edges,net_steps:net})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn csv<T:ToString>(v:&[T])->String{v.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
 fn chains(v:&Chains)->String{if v.is_empty(){"-".into()}else{v.iter().map(|a|csv(a)).collect::<Vec<_>>().join(";")}}
 fn groups(v:&Groups)->String{v.iter().map(chains).collect::<Vec<_>>().join("/")}
 fn matrix(v:&SparseMatrix)->String{if v.is_empty(){"-".into()}else{v.iter().map(|c|c.iter().map(|&(i,s)|format!("{},{}",i,s)).collect::<Vec<_>>().join(";")).collect::<Vec<_>>().join("~")}}
 fn ints(v:&str)->Vec<i64>{v.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/simplicial-homology.txt").lines(){
 let f:Vec<_>=line.split('|').collect();let (actual,expected)=if f[0]=="H"{
  let input=if f[1]=="-"{Vec::new()}else{f[1].split(';').map(ints).collect()};
  let r=simplicial_homology(&input).unwrap();
  (vec![groups(&r.simplices),r.boundary_matrices.iter().map(matrix).collect::<Vec<_>>().join("/"),csv(&r.ranks),csv(&r.betti),r.euler.to_string(),groups(&r.cycle_basis),groups(&r.boundary_basis),groups(&r.homology_representatives)],&f[2..])
 }else{let r=simplicial_circle_degree(f[1].parse().unwrap(),&ints(f[2])).unwrap();(vec![csv(&r.steps),csv(&r.edge_coefficients),r.degree.to_string(),r.collapsed_edges.to_string(),r.net_steps.to_string()],&f[3..])};
 assert_eq!(actual,expected,"fixture {}",count);count+=1;}assert_eq!(count,120)}
 #[test]fn guards(){
 assert!(simplicial_homology(&[vec![1,1]]).is_err());assert!(simplicial_homology(&[vec![i64::MIN]]).is_err());assert!(simplicial_homology(&[vec![]]).is_err());
 assert!(simplicial_homology(&vec![vec![0];33]).is_err());assert!(simplicial_circle_degree(3,&[0,1]).is_err());
 assert!(simplicial_circle_degree(4,&[0,2,0]).is_err());assert!(simplicial_circle_degree(i64::MIN,&[0,0]).is_err());
 assert!(simplicial_circle_degree(3,&vec![0;258]).is_err());
 }
}
