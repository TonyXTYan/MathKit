//! Exact bounded filtered GF(2) chain reduction.
#[path="simplicial_homology.rs"] mod parent;
use std::collections::BTreeMap;
type Mask=u128;
fn top(m:Mask)->usize{127-m.leading_zeros() as usize}
fn support(m:Mask,n:usize)->Vec<usize>{(0..n).filter(|&i|m&(1u128<<i)!=0).collect()}
fn apply(cols:&[Mask],mut m:Mask)->Mask{let mut r=0;while m!=0{let i=top(m);r^=cols[i];m^=1u128<<i;}r}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Simplex {pub simplex:Vec<usize>,pub dimension:usize,pub level:i64}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Interval {pub dimension:usize,pub birth_index:usize,pub birth_level:i64,pub death_index:Option<usize>,pub death_level:Option<i64>,pub status:&'static str,pub representative:Vec<usize>,pub bounding_witness:Option<Vec<usize>>}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Persistence {pub simplices:Vec<Simplex>,pub boundary_columns:Vec<Vec<usize>>,pub reduced_columns:Vec<Vec<usize>>,pub companion_columns:Vec<Vec<usize>>,pub intervals:Vec<Interval>,pub betti_at_levels:Vec<(i64,[usize;3])>}
pub fn persistent_simplicial_homology(facets:&[(Vec<i64>,i64)])->Result<Persistence,String>{
 if facets.iter().any(|(_,l)|!(-1000..=1000).contains(l)){return Err("level".into())}
 let p=parent::simplicial_homology(&facets.iter().map(|(s,_)|s.clone()).collect::<Vec<_>>())?;
 let mut ss=Vec::new();for (d,grade) in p.simplices.iter().enumerate(){for (k,s) in grade.iter().enumerate(){
 let l=facets.iter().filter(|(f,_)|s.iter().all(|&v|f.contains(&(v as i64)))).map(|(_,l)|*l).min().ok_or("birth")?;
 ss.push((l,d,s.clone(),k));}}
 if ss.len()>120{return Err("global simplex cap".into())}ss.sort();let n=ss.len();
 let index:BTreeMap<_,_>=ss.iter().enumerate().map(|(i,s)|(s.2.clone(),i)).collect();
 let mut cols=Vec::new();for (j,&(_,d,_,k)) in ss.iter().enumerate(){let mut m=0;
 if d>0{for &(i,_) in &p.boundary_matrices[d-1][k]{let q=index[&p.simplices[d-1][i]];if q>=j{return Err("filtration order".into())}m^=1u128<<q;}}cols.push(m);}
 let(mut red,mut comp)=(Vec::new(),Vec::new());let mut piv=vec![None;n];
 for (j,&orig) in cols.iter().enumerate(){let(mut r,mut v,mut steps)=(orig,1u128<<j,0);
 if apply(&cols,r)!=0{return Err("chain condition".into())}
 while r!=0{let p=top(r);if let Some(k)=piv[p]{r^=red[k];v^=comp[k];steps+=1;if (r!=0&&top(r)>=p)||steps>n{return Err("pivot descent".into())}}else{break}}
 if apply(&cols,v)!=r||top(v)!=j{return Err("companion certificate".into())}
 if r!=0{let i=top(r);if i>=j||red[i]!=0||ss[i].1+1!=ss[j].1{return Err("pair certificate".into())}piv[i]=Some(j);}
 red.push(r);comp.push(v);}
 let mut intervals=Vec::new();
 for i in 0..n{if red[i]!=0{continue}let j=piv[i];let rep=j.map_or(comp[i],|k|red[k]);
 if top(rep)!=i||apply(&cols,rep)!=0{return Err("cycle certificate".into())}
 if j.is_none(){let mut r=rep;while r!=0{if let Some(k)=piv[top(r)]{r^=red[k]}else{break}}if r==0{return Err("nonboundary certificate".into())}}
 let death=j.map(|k|ss[k].0);intervals.push(Interval{dimension:ss[i].1,birth_index:i,birth_level:ss[i].0,death_index:j,death_level:death,status:if death.is_none(){"infinite"}else if death==Some(ss[i].0){"ephemeral"}else{"finite"},representative:support(rep,n),bounding_witness:j.map(|k|support(comp[k],n))});}
 let mut levels=Vec::new();for &(l,_,_,_) in &ss{if levels.last().map(|x:&(i64,[usize;3])|x.0)==Some(l){continue}
 let mut betti=[0;3];for b in &intervals{if b.birth_level<=l&&b.death_level.map_or(true,|t|l<t){betti[b.dimension]+=1}}
 if betti!=parent::simplicial_homology(&facets.iter().filter(|(_,t)|*t<=l).map(|(s,_)|s.clone()).collect::<Vec<_>>())?.betti{return Err("level Betti certificate".into())}
 levels.push((l,betti));}
 Ok(Persistence{simplices:ss.into_iter().map(|(level,dimension,simplex,_)|Simplex{simplex,dimension,level}).collect(),boundary_columns:cols.into_iter().map(|m|support(m,n)).collect(),reduced_columns:red.into_iter().map(|m|support(m,n)).collect(),companion_columns:comp.into_iter().map(|m|support(m,n)).collect(),intervals,betti_at_levels:levels})
}
#[cfg(test)] mod tests{
 use super::*;
 fn sig(r:&Persistence)->String{
 let join=|v:&[usize]|v.iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",");
 if r.intervals.is_empty(){return "-".into()}
 r.intervals.iter().map(|z|format!("{},{},{},{},{}:{}:{}",z.dimension,z.birth_index,z.birth_level,z.death_index.map_or(-1,|x|x as i64),z.death_level.unwrap_or(-1001),join(&z.representative),z.bounding_witness.as_ref().map_or("-".into(),|v|join(v)))).collect::<Vec<_>>().join(";")
 }
 #[test]fn fixtures(){for line in include_str!("../tests/fixtures/persistent-homology.txt").lines(){
 let x:Vec<_>=line.split('|').collect();let mut f=if x[0]=="-"{vec![]}else{x[0].split(';').map(|v|{let y:Vec<_>=v.split(':').collect();(y[0].split(',').map(|z|z.parse().unwrap()).collect(),y[1].parse().unwrap())}).collect()};
 let r=persistent_simplicial_homology(&f).unwrap();assert_eq!(sig(&r),x[1]);f.reverse();assert_eq!(persistent_simplicial_homology(&f).unwrap(),r);
 }}
 #[test]fn guards(){for bad in [vec![(vec![],0)],vec![(vec![1,1],0)],vec![(vec![0],1001)],vec![(vec![32],0)]]{assert!(persistent_simplicial_homology(&bad).is_err())}let large=(0..32).map(|i|(vec![i,(i+1)%32,(i+4)%32],0)).collect::<Vec<_>>();assert_eq!(persistent_simplicial_homology(&large).unwrap_err(),"global simplex cap");}
}
