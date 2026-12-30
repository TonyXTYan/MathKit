//! Exact bounded exterior algebra and rational Koszul chain complex reference.
type I=i64;
type Err=String;
pub type SparseColumn=Vec<(usize,I)>;
pub type GradedColumns=Vec<Vec<SparseColumn>>;
pub type GeneratorMap=Vec<(usize,I)>;
fn check(a:&[I],n:usize,lo:I,hi:I)->Result<(),Err>{if a.len()!=n||a.iter().any(|&x|x<lo||x>hi){Err("shape or bounded integer".into())}else{Ok(())}}
fn cov(v:&[I])->Result<(),Err>{if !(1..=4).contains(&v.len()){return Err("dimension".into())}check(v,v.len(),-16,16)}
fn sign(a:usize,b:usize)->I{let mut z=1;for i in 0..4{if a&(1<<i)!=0&&(b&((1<<i)-1)).count_ones()%2!=0{z=-z}}z}
fn unit(n:usize,k:usize)->Vec<I>{let mut a=vec![0;n];a[k]=1;a}
fn add(a:&[I],b:&[I])->Vec<I>{a.iter().zip(b).map(|(x,y)|x+y).collect()}
fn sub(a:&[I],b:&[I])->Vec<I>{a.iter().zip(b).map(|(x,y)|x-y).collect()}
fn scale(a:&[I],c:I)->Vec<I>{a.iter().map(|x|x*c).collect()}
fn sparse(a:&[I])->SparseColumn{a.iter().enumerate().filter_map(|(i,&v)|if v==0{None}else{Some((i,v))}).collect()}
fn wedge(a:&[I],b:&[I])->Vec<I>{let mut r=vec![0;a.len()];for(i,&x)in a.iter().enumerate(){for(j,&y)in b.iter().enumerate(){if i&j==0{r[i|j]+=sign(i,j)*x*y;}}}r}
fn graded_swap(a:&[I],b:&[I])->Vec<I>{let mut r=vec![0;a.len()];for(i,&x)in a.iter().enumerate(){for(j,&y)in b.iter().enumerate(){if i&j==0{let z=if i.count_ones()*j.count_ones()%2==0{1}else{-1};r[i|j]+=z*sign(j,i)*x*y;}}}r}
fn delta(a:&[I],v:&[I])->Vec<I>{let mut r=vec![0;a.len()];for(m,&x)in a.iter().enumerate(){for(i,&c)in v.iter().enumerate(){if m&(1<<i)!=0{let z=if (m&((1<<i)-1)).count_ones()%2==0{1}else{-1};r[m^(1<<i)]+=z*c*x;}}}r}
fn parity(a:&[I])->Vec<I>{a.iter().enumerate().map(|(i,&x)|if i.count_ones()%2==0{x}else{-x}).collect()}
fn choose(n:usize,k:usize)->usize{if k>n{0}else{(1..=k).fold(1,|r,i|r*(n-i+1)/i)}}
fn any(a:&[I])->bool{a.iter().any(|&x|x!=0)}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct GrassmannAlgebra{pub product:Vec<I>,pub graded_swapped:Vec<I>,pub graded_commutator:Vec<I>,pub d_left:Vec<I>,pub d_right:Vec<I>,pub d_product:Vec<I>,pub leibniz_rhs:Vec<I>,pub d_squared_left:Vec<I>,pub d_squared_right:Vec<I>,pub berezin:[I;5]}
pub fn grassmann_algebra(covector:&[I],a:&[I],b:&[I])->Result<GrassmannAlgebra,Err>{
 cov(covector)?;let d=1usize<<covector.len();check(a,d,-16,16)?;check(b,d,-16,16)?;
 let p=wedge(a,b);let s=graded_swap(a,b);let g=sub(&p,&s);let da=delta(a,covector);let db=delta(b,covector);let dp=delta(&p,covector);
 let rhs=add(&wedge(&da,b),&wedge(&parity(a),&db));let dda=delta(&da,covector);let ddb=delta(&db,covector);
 if any(&g)||dp!=rhs||any(&dda)||any(&ddb){return Err("graded differential certificate".into())}
 let berezin=[a[d-1],b[d-1],p[d-1],da[d-1],db[d-1]];
 Ok(GrassmannAlgebra{product:p,graded_swapped:s,graded_commutator:g,d_left:da,d_right:db,d_product:dp,leibniz_rhs:rhs,d_squared_left:dda,d_squared_right:ddb,berezin})
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct KoszulComplex{pub grades:Vec<Vec<usize>>,pub dimensions:Vec<usize>,pub differential:GradedColumns,pub ranks:Vec<usize>,pub betti:Vec<usize>,pub exact:bool,pub euler:I,pub pivot:Option<usize>,pub homotopy_scale:Option<I>,pub homotopy_numerators:Option<GradedColumns>}
pub fn koszul_complex(v:&[I])->Result<KoszulComplex,Err>{
 cov(v)?;let d=v.len();let size=1usize<<d;let pivot=v.iter().position(|&x|x!=0);
 let grades:Vec<Vec<usize>>=(0..=d).map(|k|(0..size).filter(|m|m.count_ones() as usize==k).collect()).collect();
 let differential=grades.iter().map(|g|g.iter().map(|&m|sparse(&delta(&unit(size,m),v))).collect()).collect();
 for m in 0..size{if any(&delta(&delta(&unit(size,m),v),v)){return Err("chain condition".into())}}
 let (homotopy_scale,homotopy_numerators)=if let Some(p)=pivot{
  let e=unit(size,1<<p);let h=grades.iter().map(|g|g.iter().map(|&m|sparse(&wedge(&e,&unit(size,m)))).collect()).collect();
  for m in 0..size{let a=unit(size,m);if add(&delta(&wedge(&e,&a),v),&wedge(&e,&delta(&a,v)))!=scale(&a,v[p]){return Err("contracting homotopy certificate".into())}}
  (Some(v[p]),Some(h))
 }else{(None,None)};
 let dimensions:Vec<_>=grades.iter().map(Vec::len).collect();let ranks:Vec<_>=(0..=d).map(|k|if pivot.is_none()||k==0{0}else{choose(d-1,k-1)}).collect();
 let betti:Vec<_>=(0..=d).map(|k|dimensions[k]-ranks[k]-ranks.get(k+1).copied().unwrap_or(0)).collect();
 let exact=betti.iter().all(|&x|x==0);let euler=dimensions.iter().enumerate().map(|(k,&x)|if k%2==0{x as I}else{-(x as I)}).sum();
 Ok(KoszulComplex{grades,dimensions,differential,ranks,betti,exact,euler,pivot,homotopy_scale,homotopy_numerators})
}
fn arrow(a:&[[I;2]],d:usize)->Result<GeneratorMap,Err>{
 if a.len()!=d||a.iter().any(|&[j,c]|j<0||j>=d as I||c< -4||c>4){return Err("generator map".into())}
 Ok(a.iter().map(|&[j,c]|(j as usize,c)).collect())
}
fn blade_map(g:&GeneratorMap,m:usize)->(usize,I){
 let(mut mask,mut c)=(0,1);for(i,&(j,f))in g.iter().enumerate(){if m&(1<<i)!=0{let b=1<<j;if f==0||mask&b!=0{return(0,0)}c*=f*sign(mask,b);mask|=b;}}(mask,c)
}
fn apply(a:&[I],g:&GeneratorMap)->Vec<I>{let mut r=vec![0;a.len()];for(m,&x)in a.iter().enumerate(){let(k,c)=blade_map(g,m);r[k]+=x*c;}r}
fn compatible(v:&[I],w:&[I],g:&GeneratorMap)->bool{v.iter().enumerate().all(|(i,&x)|x==g[i].1*w[g[i].0])}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct KoszulChainComposition{pub first_blade_map:GeneratorMap,pub second_blade_map:GeneratorMap,pub composite_generators:GeneratorMap,pub composite_blade_map:GeneratorMap,pub sequential_blade_map:GeneratorMap,pub commuting:bool}
pub fn koszul_chain_composition(v:&[I],w:&[I],u:&[I],first:&[[I;2]],second:&[[I;2]])->Result<KoszulChainComposition,Err>{
 cov(v)?;let d=v.len();let size=1usize<<d;check(w,d,-16,16)?;check(u,d,-16,16)?;let a=arrow(first,d)?;let b=arrow(second,d)?;
 if !compatible(v,w,&a)||!compatible(w,u,&b){return Err("incompatible differential".into())}
 let g:GeneratorMap=a.iter().map(|&(j,c)|(b[j].0,c*b[j].1)).collect();
 let amap:GeneratorMap=(0..size).map(|m|blade_map(&a,m)).collect();let bmap:GeneratorMap=(0..size).map(|m|blade_map(&b,m)).collect();let gmap:GeneratorMap=(0..size).map(|m|blade_map(&g,m)).collect();
 let qmap:GeneratorMap=amap.iter().map(|&(m,c)|{let(k,f)=bmap[m];if c*f==0{(0,0)}else{(k,c*f)}}).collect();
 for m in 0..size{let x=unit(size,m);
  if delta(&apply(&x,&a),w)!=apply(&delta(&x,v),&a)||delta(&apply(&x,&b),u)!=apply(&delta(&x,w),&b)||
     delta(&apply(&x,&g),u)!=apply(&delta(&x,v),&g)||gmap[m]!=qmap[m]{return Err("chain map/composition certificate".into())}
 }
 Ok(KoszulChainComposition{first_blade_map:amap,second_blade_map:bmap,composite_generators:g,composite_blade_map:gmap,sequential_blade_map:qmap,commuting:true})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn csv<T:ToString>(a:&[T])->String{a.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
 fn ints(a:&str)->Vec<I>{a.split(',').map(|s|s.parse().unwrap()).collect()}
 fn pairs(a:&[(usize,I)])->String{if a.is_empty(){"-".into()}else{a.iter().map(|&(m,c)|format!("{},{}",m,c)).collect::<Vec<_>>().join(";")}}
 fn grades(a:&[Vec<usize>])->String{a.iter().map(|v|csv(v)).collect::<Vec<_>>().join("/")}
 fn cols(a:&GradedColumns)->String{a.iter().map(|g|g.iter().map(|c|pairs(c)).collect::<Vec<_>>().join("~")).collect::<Vec<_>>().join("/")}
 fn opt<T:ToString>(a:Option<T>)->String{a.map(|x|x.to_string()).unwrap_or("null".into())}
 fn arrows(a:&str)->Vec<[I;2]>{a.split(';').map(|s|{let v=ints(s);[v[0],v[1]]}).collect()}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/grassmann-koszul.txt").lines(){let f:Vec<_>=line.split('|').collect();let(actual,expected)=match f[0]{
 "G"=>{let r=grassmann_algebra(&ints(f[1]),&ints(f[2]),&ints(f[3])).unwrap();(vec![csv(&r.product),csv(&r.graded_swapped),csv(&r.graded_commutator),csv(&r.d_left),csv(&r.d_right),csv(&r.d_product),csv(&r.leibniz_rhs),csv(&r.d_squared_left),csv(&r.d_squared_right),csv(&r.berezin)],&f[4..])},
 "K"=>{let r=koszul_complex(&ints(f[1])).unwrap();(vec![grades(&r.grades),csv(&r.dimensions),cols(&r.differential),csv(&r.ranks),csv(&r.betti),if r.exact{"1".into()}else{"0".into()},r.euler.to_string(),opt(r.pivot),opt(r.homotopy_scale),r.homotopy_numerators.as_ref().map(cols).unwrap_or("null".into())],&f[2..])},
 "M"=>{let r=koszul_chain_composition(&ints(f[1]),&ints(f[2]),&ints(f[3]),&arrows(f[4]),&arrows(f[5])).unwrap();(vec![pairs(&r.first_blade_map),pairs(&r.second_blade_map),pairs(&r.composite_generators),pairs(&r.composite_blade_map),pairs(&r.sequential_blade_map),if r.commuting{"1".into()}else{"0".into()}],&f[6..])},
 _=>panic!("invalid fixture")};assert_eq!(actual,expected,"fixture {}",count);count+=1;}assert_eq!(count,120)}
 #[test]fn guards(){
 assert!(koszul_complex(&[]).is_err());assert!(koszul_complex(&[I::MIN]).is_err());assert!(koszul_complex(&[0;5]).is_err());
 assert!(grassmann_algebra(&[1],&[0],&[0,0]).is_err());assert!(grassmann_algebra(&[1],&[0,I::MAX],&[0,0]).is_err());
 assert!(koszul_chain_composition(&[1],&[0],&[0],&[[0,1]],&[[0,1]]).is_err());assert!(koszul_chain_composition(&[0],&[0],&[0],&[[I::MIN,1]],&[[0,1]]).is_err());
 }
}
