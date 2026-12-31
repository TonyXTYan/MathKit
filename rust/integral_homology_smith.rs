//! Exact bounded Smith normal form and integral chain homology.
type Res<T>=Result<T,&'static str>;const CAP:i128=1<<20;const FUEL:usize=512;
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Matrix{pub rows:usize,pub cols:usize,pub data:Vec<i128>}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Operation{pub kind:&'static str,pub target:usize,pub source:usize,pub multiple:i128}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Smith{pub diagonal_matrix:Matrix,pub diagonal:Vec<i128>,pub rank:usize,pub row_transform:Matrix,pub row_inverse:Matrix,pub column_transform:Matrix,pub column_inverse:Matrix,pub operations:Vec<Operation>,pub certificate_valid:bool}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Relation{pub index:usize,pub order:i128,pub generator:Vec<i128>,pub witness:Vec<i128>}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Homology{pub lower_smith:Smith,pub quotient_smith:Smith,pub kernel_basis:Matrix,pub image_coordinates:Matrix,pub coordinate_image:Matrix,pub quotient_generators:Matrix,pub rank_lower:usize,pub rank_upper:usize,pub free_rank:usize,pub torsion:Vec<i128>,pub relations:Vec<Relation>,pub torsion_generators:Vec<Relation>,pub free_generators:Vec<Vec<i128>>,pub certificate_valid:bool}
fn input(rows:usize,cols:usize,data:&[i64])->Res<Matrix>{if rows>5||cols>5||data.len()!=rows*cols||data.iter().any(|x|!(-32..=32).contains(x)){return Err("bounded flat row-major shape")};Ok(Matrix{rows,cols,data:data.iter().map(|&x|x as i128).collect()})}
fn get(a:&Matrix,i:usize,j:usize)->i128{a.data[i*a.cols+j]}
fn set(a:&mut Matrix,i:usize,j:usize,x:i128){a.data[i*a.cols+j]=x}
fn eye(n:usize)->Matrix{let mut a=Matrix{rows:n,cols:n,data:vec![0;n*n]};for i in 0..n{set(&mut a,i,i,1)}a}
fn bound(a:&Matrix)->Res<()>{if a.data.iter().any(|x|x.abs()>CAP){Err("Smith intermediate cap exceeded")}else{Ok(())}}
fn mm(a:&Matrix,b:&Matrix)->Res<Matrix>{if a.cols!=b.rows{return Err("matrix shape invariant")}let mut data=Vec::new();for i in 0..a.rows{for j in 0..b.cols{let mut x=0;for k in 0..a.cols{x+=get(a,i,k)*get(b,k,j)}data.push(x)}}Ok(Matrix{rows:a.rows,cols:b.cols,data})}
fn rs(a:&mut Matrix,i:usize,j:usize){for k in 0..a.cols{a.data.swap(i*a.cols+k,j*a.cols+k)}}
fn cs(a:&mut Matrix,i:usize,j:usize){for k in 0..a.rows{a.data.swap(k*a.cols+i,k*a.cols+j)}}
fn ra(a:&mut Matrix,i:usize,j:usize,q:i128){for k in 0..a.cols{let x=get(a,i,k)+q*get(a,j,k);set(a,i,k,x)}}
fn ca(a:&mut Matrix,i:usize,j:usize,q:i128){for k in 0..a.rows{let x=get(a,k,i)+q*get(a,k,j);set(a,k,i,x)}}
fn rn(a:&mut Matrix,i:usize){for k in 0..a.cols{let x=-get(a,i,k);set(a,i,k,x)}}
fn cn(a:&mut Matrix,j:usize){for k in 0..a.rows{let x=-get(a,k,j);set(a,k,j,x)}}
struct Work{a:Matrix,u:Matrix,ui:Matrix,v:Matrix,vi:Matrix,ops:Vec<Operation>}
impl Work{
 fn record(&mut self,kind:&'static str,target:usize,source:usize,multiple:i128)->Res<()>{if self.ops.len()>=FUEL{return Err("Smith operation fuel exceeded")}for m in [&self.a,&self.u,&self.ui,&self.v,&self.vi].iter(){bound(m)?;}self.ops.push(Operation{kind,target,source,multiple});Ok(())}
 fn rs(&mut self,i:usize,j:usize)->Res<()>{if i==j{return Ok(())}rs(&mut self.a,i,j);rs(&mut self.u,i,j);cs(&mut self.ui,i,j);self.record("row-swap",i,j,0)}
 fn cs(&mut self,i:usize,j:usize)->Res<()>{if i==j{return Ok(())}cs(&mut self.a,i,j);cs(&mut self.v,i,j);rs(&mut self.vi,i,j);self.record("column-swap",i,j,0)}
 fn ra(&mut self,i:usize,j:usize,q:i128)->Res<()>{if q==0{return Ok(())}ra(&mut self.a,i,j,q);ra(&mut self.u,i,j,q);ca(&mut self.ui,j,i,-q);self.record("row-add",i,j,q)}
 fn ca(&mut self,i:usize,j:usize,q:i128)->Res<()>{if q==0{return Ok(())}ca(&mut self.a,i,j,q);ca(&mut self.v,i,j,q);ra(&mut self.vi,j,i,-q);self.record("column-add",i,j,q)}
 fn rn(&mut self,i:usize)->Res<()>{rn(&mut self.a,i);rn(&mut self.u,i);cn(&mut self.ui,i);self.record("row-negate",i,i,-1)}
}
fn smith(original:&Matrix)->Res<Smith>{
 bound(original)?;let mut w=Work{a:original.clone(),u:eye(original.rows),ui:eye(original.rows),v:eye(original.cols),vi:eye(original.cols),ops:Vec::new()};
 let limit=w.a.rows.min(w.a.cols);let mut rank=0;
 for k in 0..limit{
  let mut pivot:Option<(i128,usize,usize)>=None;for i in k..w.a.rows{for j in k..w.a.cols{let x=get(&w.a,i,j);if x!=0&&pivot.map_or(true,|p|x.abs()<p.0){pivot=Some((x.abs(),i,j));}}}
  let(_,i,j)=match pivot{Some(p)=>p,None=>break};w.rs(k,i)?;w.cs(k,j)?;
  loop{
   let p=get(&w.a,k,k);if p==0{return Err("zero pivot invariant")}
   if let Some(i)=(k+1..w.a.rows).find(|&i|get(&w.a,i,k)!=0){let q=-(get(&w.a,i,k)/p);w.ra(i,k,q)?;if get(&w.a,i,k)!=0{w.rs(i,k)?}continue}
   if let Some(j)=(k+1..w.a.cols).find(|&j|get(&w.a,k,j)!=0){let q=-(get(&w.a,k,j)/p);w.ca(j,k,q)?;if get(&w.a,k,j)!=0{w.cs(j,k)?}continue}
   let bad=(k+1..w.a.rows).find(|&r|(k+1..w.a.cols).any(|c|get(&w.a,r,c)%p!=0));
   if let Some(r)=bad{w.ra(k,r,1)?;continue}
   if p<0{w.rn(k)?}rank+=1;break
  }
 }
 let diagonal=(0..limit).map(|i|get(&w.a,i,i)).collect::<Vec<_>>();
 if mm(&mm(&w.u,original)?,&w.v)?!=w.a||mm(&w.u,&w.ui)?!=eye(w.a.rows)||mm(&w.ui,&w.u)?!=eye(w.a.rows)||mm(&w.v,&w.vi)?!=eye(w.a.cols)||mm(&w.vi,&w.v)?!=eye(w.a.cols){return Err("unimodular transform certificate")}
 for i in 0..w.a.rows{for j in 0..w.a.cols{if i!=j&&get(&w.a,i,j)!=0{return Err("non diagonal result")}}}
 for(i,&x)in diagonal.iter().enumerate(){if if i<rank{x<=0||(i>0&&x%diagonal[i-1]!=0)}else{x!=0}{return Err("Smith divisibility certificate")}}
 Ok(Smith{diagonal_matrix:w.a,diagonal,rank,row_transform:w.u,row_inverse:w.ui,column_transform:w.v,column_inverse:w.vi,operations:w.ops,certificate_valid:true})
}
pub fn smith_normal_form(rows:usize,cols:usize,data:&[i64])->Res<Smith>{smith(&input(rows,cols,data)?)}
fn sub(a:&Matrix,r0:usize,r1:usize,c0:usize,c1:usize)->Matrix{let mut data=Vec::new();for i in r0..r1{for j in c0..c1{data.push(get(a,i,j))}}Matrix{rows:r1-r0,cols:c1-c0,data}}
fn col(a:&Matrix,j:usize)->Matrix{sub(a,0,a.rows,j,j+1)}
pub fn integral_chain_homology(p:usize,n:usize,q:usize,lower_data:&[i64],upper_data:&[i64])->Res<Homology>{
 let lower=input(p,n,lower_data)?;let upper=input(n,q,upper_data)?;
 if mm(&lower,&upper)?.data.iter().any(|&x|x!=0){return Err("not a chain complex")}
 let s=smith(&lower)?;let r=s.rank;let k=n-r;let kernel_basis=sub(&s.column_transform,0,n,r,n);let coordinate_image=mm(&s.column_inverse,&upper)?;bound(&coordinate_image)?;
 if sub(&coordinate_image,0,r,0,q).data.iter().any(|&x|x!=0){return Err("image outside kernel")}
 let image_coordinates=sub(&coordinate_image,r,n,0,q);bound(&image_coordinates)?;let z=smith(&image_coordinates)?;let quotient_generators=mm(&kernel_basis,&z.row_inverse)?;bound(&quotient_generators)?;
 if mm(&lower,&quotient_generators)?.data.iter().any(|&x|x!=0){return Err("generator cycle certificate")}
 let mut relations=Vec::new();for j in 0..z.rank{let order=z.diagonal[j];let generator=col(&quotient_generators,j);let witness=col(&z.column_transform,j);let lhs=Matrix{rows:n,cols:1,data:generator.data.iter().map(|x|x*order).collect()};if lhs!=mm(&upper,&witness)?{return Err("torsion relation certificate")}relations.push(Relation{index:j,order,generator:generator.data,witness:witness.data});}
 let free_generators=(z.rank..k).map(|j|col(&quotient_generators,j).data).collect();let torsion_generators=relations.iter().filter(|x|x.order>1).cloned().collect::<Vec<_>>();let torsion=torsion_generators.iter().map(|x|x.order).collect();let rank_upper=z.rank;
 Ok(Homology{lower_smith:s,quotient_smith:z,kernel_basis,image_coordinates,coordinate_image,quotient_generators,rank_lower:r,rank_upper,free_rank:k-rank_upper,torsion,relations,torsion_generators,free_generators,certificate_valid:true})
}
#[cfg(test)]mod tests{
 use super::*;
 fn vals(s:&str)->Vec<i64>{if s=="-"{vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
 fn ints(s:&str)->Vec<i128>{vals(s).iter().map(|&x|x as i128).collect()}
 fn verify(s:&Smith,a:&Matrix){assert_eq!(mm(&mm(&s.row_transform,a).unwrap(),&s.column_transform).unwrap(),s.diagonal_matrix);assert_eq!(mm(&s.row_transform,&s.row_inverse).unwrap(),eye(a.rows));assert_eq!(mm(&s.row_inverse,&s.row_transform).unwrap(),eye(a.rows));assert_eq!(mm(&s.column_transform,&s.column_inverse).unwrap(),eye(a.cols));assert_eq!(mm(&s.column_inverse,&s.column_transform).unwrap(),eye(a.cols));
 let mut b=a.clone();for op in &s.operations{match op.kind{"row-swap"=>rs(&mut b,op.target,op.source),"column-swap"=>cs(&mut b,op.target,op.source),"row-add"=>ra(&mut b,op.target,op.source,op.multiple),"column-add"=>ca(&mut b,op.target,op.source,op.multiple),"row-negate"=>rn(&mut b,op.target),_=>panic!("bad operation")}}assert_eq!(b,s.diagonal_matrix);}
 #[test]fn exact_fixtures(){for l in include_str!("../tests/fixtures/integral-homology-smith.tsv").lines(){let f:Vec<_>=l.split('|').collect();match f[0]{
 "s"=>{let r=f[1].parse().unwrap();let c=f[2].parse().unwrap();let a=vals(f[3]);let v=smith_normal_form(r,c,&a).unwrap();assert_eq!(v.diagonal,ints(f[4]),"{}",l);verify(&v,&input(r,c,&a).unwrap());}
 "x"=>assert!(smith_normal_form(f[1].parse().unwrap(),f[2].parse().unwrap(),&vals(f[3])).is_err()),
 "h"=>{let p=f[1].parse().unwrap();let n=f[2].parse().unwrap();let q=f[3].parse().unwrap();let a=vals(f[4]);let b=vals(f[5]);let v=integral_chain_homology(p,n,q,&a,&b).unwrap();let lo=input(p,n,&a).unwrap();let up=input(n,q,&b).unwrap();
 assert_eq!([v.rank_lower,v.rank_upper,v.free_rank],[f[6].parse().unwrap(),f[7].parse().unwrap(),f[8].parse().unwrap()]);assert_eq!(v.torsion,ints(f[9]));verify(&v.lower_smith,&lo);verify(&v.quotient_smith,&v.image_coordinates);
 assert!(mm(&lo,&v.kernel_basis).unwrap().data.iter().all(|&x|x==0));assert!(mm(&lo,&v.quotient_generators).unwrap().data.iter().all(|&x|x==0));for z in &v.relations{assert_eq!(mm(&up,&Matrix{rows:q,cols:1,data:z.witness.clone()}).unwrap().data,z.generator.iter().map(|x|x*z.order).collect::<Vec<_>>());}
 }
 _=>panic!("bad fixture")
 }}}
 #[test]fn guards(){assert_eq!(smith_normal_form(2,2,&[2,0,0,3]).unwrap().diagonal,vec![1,6]);assert_eq!(integral_chain_homology(0,1,1,&[],&[2]).unwrap().torsion,vec![2]);assert_eq!(integral_chain_homology(0,3,0,&[],&[]).unwrap().free_rank,3);assert!(smith_normal_form(usize::MAX,1,&[]).is_err());assert!(smith_normal_form(2,2,&[1]).is_err());assert!(smith_normal_form(1,1,&[i64::MIN]).is_err());assert!(integral_chain_homology(1,1,1,&[1],&[1]).is_err());}
}
