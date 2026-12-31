//! Exact bounded polynomial sl2 and Clifford algebra reference.
type I=i64;
type Err=String;
fn integer(x:I,lo:I,hi:I)->Result<I,Err>{if x<lo||x>hi{Err("bounded integer".into())}else{Ok(x)}}
fn check(a:&[I],n:usize,lo:I,hi:I)->Result<(),Err>{if a.len()!=n||a.iter().any(|&x|x<lo||x>hi){Err("shape or bounded integer".into())}else{Ok(())}}
fn choose(n:usize,k:usize)->I{(1..=k).fold(1,|r,i|r*(n-i+1) as I/i as I)}
fn rational(n:I)->String{if n==1{"1".into()}else{format!("1/{}",n)}}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Sl2Representation{pub highest_weight:usize,pub dimension:usize,pub weights:Vec<I>,pub raising:Vec<I>,pub lowering:Vec<I>,pub metric_diagonal:Vec<String>,pub commutator_diagonal:Vec<I>,pub casimir_diagonal:Vec<I>}
pub fn sl2_representation(highest_weight:I)->Result<Sl2Representation,Err>{
 let m=integer(highest_weight,0,12)? as usize;
 let(mut w,mut e,mut f,mut g,mut c,mut q)=(Vec::new(),Vec::new(),Vec::new(),Vec::new(),Vec::new(),Vec::new());
 for k in 0..=m{
  let h=m as I-2*k as I;let ef=((m-k)*(k+1)) as I;let fe=(k*(m-k+1)) as I;
  w.push(h);e.push(k as I);f.push((m-k) as I);g.push(rational(choose(m,k)));c.push(ef-fe);q.push(h*h+2*(ef+fe));
 }
 if c!=w||q.iter().any(|&x|x!=(m*(m+2)) as I){return Err("sl2 certificate".into())}
 Ok(Sl2Representation{highest_weight:m,dimension:m+1,weights:w,raising:e,lowering:f,metric_diagonal:g,commutator_diagonal:c,casimir_diagonal:q})
}
fn tensor_apply(v:&[I],m:usize,n:usize,raising:bool)->Vec<I>{
 let mut r=vec![0;v.len()];let d=n+1;
 for i in 0..=m{for j in 0..=n{let k=i*d+j;let c=v[k];
 if raising{if i>0{r[k-d]+=i as I*c}if j>0{r[k-1]+=j as I*c}}
 else{if i<m{r[k+d]+=(m-i) as I*c}if j<n{r[k+1]+=(n-j) as I*c}}
 }}
 r
}
type SparseVector=Vec<(usize,I)>;
fn sparse(v:&[I])->SparseVector{v.iter().enumerate().filter_map(|(i,&x)|if x!=0{Some((i,x))}else{None}).collect()}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Summand{pub highest_weight:usize,pub casimir:usize,pub tower:Vec<SparseVector>}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct Sl2TensorDecomposition{pub dimension:usize,pub summands:Vec<Summand>}
pub fn sl2_tensor_decomposition(first:I,second:I)->Result<Sl2TensorDecomposition,Err>{
 let m=integer(first,0,6)? as usize;let n=integer(second,0,6)? as usize;let dimension=(m+1)*(n+1);let mut summands=Vec::new();
 for k in 0..=m.min(n){
  let h=m+n-2*k;let mut w=vec![0;dimension];
  for i in 0..=k{w[i*(n+1)+k-i]=if i%2==0{choose(k,i)}else{-choose(k,i)};}
  let mut previous=vec![0;dimension];let mut tower=Vec::new();
  for r in 0..=h{
   let factor=(r*(h-r+1)) as I;let expected:Vec<_>=previous.iter().map(|x|x*factor).collect();
   if w.iter().all(|&x|x==0)||tensor_apply(&w,m,n,true)!=expected||
    w.iter().enumerate().any(|(i,&x)|x!=0&&(m+n) as I-2*(i/(n+1)+i%(n+1)) as I!=h as I-2*r as I){return Err("ladder certificate".into())}
   tower.push(sparse(&w));let next=tensor_apply(&w,m,n,false);previous=w;w=next;
  }
  if w.iter().any(|&x|x!=0){return Err("lowest weight certificate".into())}
  summands.push(Summand{highest_weight:h,casimir:h*(h+2),tower});
 }
 if summands.iter().map(|s|s.tower.len()).sum::<usize>()!=dimension{return Err("dimension certificate".into())}
 Ok(Sl2TensorDecomposition{dimension,summands})
}
fn sign(a:usize,b:usize,sig:&[I])->I{
 let mut z=1;
 for (i,&s) in sig.iter().enumerate(){if a&(1<<i)!=0{
  if (b&((1<<i)-1)).count_ones()%2!=0{z=-z}
  if b&(1<<i)!=0{z*=s}
 }}
 z
}
fn gp(a:&[I],b:&[I],sig:&[I])->Vec<I>{
 let mut r=vec![0;a.len()];
 for (i,&x) in a.iter().enumerate(){for(j,&y)in b.iter().enumerate(){r[i^j]+=sign(i,j,sig)*x*y;}}r
}
fn reverse(a:&[I])->Vec<I>{a.iter().enumerate().map(|(i,&x)|{let g=i.count_ones();if g*(g.saturating_sub(1))/2%2!=0{-x}else{x}}).collect()}
pub type ComplexPair=[I;2];
pub type ComplexMatrix=[ComplexPair;4];
fn cmul(a:ComplexPair,b:ComplexPair)->ComplexPair{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
fn cadd(a:ComplexPair,b:ComplexPair)->ComplexPair{[a[0]+b[0],a[1]+b[1]]}
fn mm(a:ComplexMatrix,b:ComplexMatrix)->ComplexMatrix{std::array::from_fn(|k|{let i=k/2;let j=k%2;cadd(cmul(a[2*i],b[j]),cmul(a[2*i+1],b[j+2]))})}
fn pauli_map(a:&[I])->ComplexMatrix{
 let sigmas=[[[0,0],[1,0],[1,0],[0,0]],[[0,0],[0,-1],[0,1],[0,0]],[[1,0],[0,0],[0,0],[-1,0]]];
 let mut out=[[0,0];4];
 for (i,&x) in a.iter().enumerate(){
  let mut p=[[1,0],[0,0],[0,0],[1,0]];
  for(j,&s)in sigmas.iter().enumerate(){if i&(1<<j)!=0{p=mm(p,s)}}
  for j in 0..4{out[j]=cadd(out[j],[x*p[j][0],x*p[j][1]]);}
 }
 out
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct PauliRepresentation{pub left:ComplexMatrix,pub right:ComplexMatrix,pub product:ComplexMatrix,pub matrix_product:ComplexMatrix}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct CliffordProduct{pub product:Vec<I>,pub reverse_a:Vec<I>,pub reverse_b:Vec<I>,pub reverse_product:Vec<I>,pub norm_a:Vec<I>,pub norm_b:Vec<I>,pub pauli_representation:Option<PauliRepresentation>}
pub fn clifford_product(signature:&[I],left:&[I],right:&[I])->Result<CliffordProduct,Err>{
 if !(1..=4).contains(&signature.len())||signature.iter().any(|&s|s!=1&&s!=-1){return Err("nondegenerate signature".into())}
 let d=1usize<<signature.len();check(left,d,-16,16)?;check(right,d,-16,16)?;
 let p=gp(left,right,signature);let a=reverse(left);let b=reverse(right);let rev=reverse(&p);
 if rev!=gp(&b,&a,signature){return Err("reversion certificate".into())}
 let pauli_representation=if signature==[1,1,1]{
  let x=pauli_map(left);let y=pauli_map(right);let z=pauli_map(&p);let q=mm(x,y);
  if z!=q{return Err("Pauli certificate".into())}
  Some(PauliRepresentation{left:x,right:y,product:z,matrix_product:q})
 }else{None};
 Ok(CliffordProduct{product:p,reverse_a:a.clone(),reverse_b:b.clone(),reverse_product:rev,norm_a:gp(left,&a,signature),norm_b:gp(right,&b,signature),pauli_representation})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn csv<T:ToString>(a:&[T])->String{a.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
 fn ints(text:&str)->Vec<I>{text.split(',').map(|x|x.parse().unwrap()).collect()}
 fn matrix(a:&ComplexMatrix)->String{a.iter().map(|v|csv(v)).collect::<Vec<_>>().join(";")}
 fn towers(s:&[Summand])->String{s.iter().map(|v|format!("{},{}:{}",v.highest_weight,v.casimir,v.tower.iter().map(|t|t.iter().map(|&(i,c)|format!("{},{}",i,c)).collect::<Vec<_>>().join(";")).collect::<Vec<_>>().join("~"))).collect::<Vec<_>>().join("/")}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/sl2-clifford.txt").lines(){
 let f:Vec<_>=line.split('|').collect();let(actual,expected)=match f[0]{
 "R"=>{let r=sl2_representation(f[1].parse().unwrap()).unwrap();(vec![r.highest_weight.to_string(),r.dimension.to_string(),csv(&r.weights),csv(&r.raising),csv(&r.lowering),csv(&r.metric_diagonal),csv(&r.commutator_diagonal),csv(&r.casimir_diagonal)],&f[2..])},
 "T"=>{let r=sl2_tensor_decomposition(f[1].parse().unwrap(),f[2].parse().unwrap()).unwrap();(vec![r.dimension.to_string(),towers(&r.summands)],&f[3..])},
 "C"=>{let r=clifford_product(&ints(f[1]),&ints(f[2]),&ints(f[3])).unwrap();let p=match r.pauli_representation{None=>"null".to_string(),Some(x)=>[matrix(&x.left),matrix(&x.right),matrix(&x.product),matrix(&x.matrix_product)].join("/")};
 (vec![csv(&r.product),csv(&r.reverse_a),csv(&r.reverse_b),csv(&r.reverse_product),csv(&r.norm_a),csv(&r.norm_b),p],&f[4..])},_=>panic!("invalid fixture")};assert_eq!(actual,expected,"fixture {}",count);count+=1;
 }assert_eq!(count,122)}
 #[test]fn guards(){
 assert!(sl2_representation(I::MIN).is_err());assert!(sl2_representation(13).is_err());assert!(sl2_tensor_decomposition(7,1).is_err());assert!(sl2_tensor_decomposition(1,I::MAX).is_err());
 assert!(clifford_product(&[0],&[0,0],&[0,0]).is_err());assert!(clifford_product(&[1],&[0,I::MIN],&[0,0]).is_err());assert!(clifford_product(&[1,1],&[0,0],&[0,0]).is_err());
 }
}

#[derive(Debug,Clone,PartialEq)]
pub struct RotorAction{pub raw:[I;4],pub denominator:I,pub matrix_numerator:[[I;3];3],pub action_numerator:[I;3],pub inverse_raw:[I;4],pub inverse_matrix_numerator:[[I;3];3]}
#[derive(Debug,Clone,PartialEq)]
pub struct RotorCertificate{pub first:RotorAction,pub composition:Option<(RotorAction,RotorAction)>}
fn rotor_embed(q:&[I])->Vec<I>{vec![q[0],0,0,-q[3],0,q[2],-q[1],0]}
fn rotor_extract(r:&[I])->[I;4]{[r[0],-r[6],r[5],-r[3]]}
fn rotor_trans(a:[[I;3];3])->[[I;3];3]{let mut t=[[0;3];3];for i in 0..3{for j in 0..3{t[i][j]=a[j][i];}}t}
fn rotor_mm(a:[[I;3];3],b:[[I;3];3])->[[I;3];3]{let mut c=[[0;3];3];for i in 0..3{for j in 0..3{c[i][j]=(0..3).map(|k|a[i][k]*b[k][j]).sum();}}c}
fn rotor_ck(ok:bool)->Result<(),Err>{if ok{Ok(())}else{Err("rotor certificate".into())}}
fn rotor_act(r:&[I],rr:&[I],v:&[I])->Result<[I;3],Err>{
 let u=gp(&gp(r,&[0,v[0],v[1],0,v[2],0,0,0],&[1,1,1]),rr,&[1,1,1]);
 rotor_ck([0,3,5,6,7].iter().all(|&i|u[i]==0))?;Ok([u[1],u[2],u[4]])
}
fn rotor_eval(r:&[I],v:&[I])->Result<RotorAction,Err>{
 let s:I=r.iter().map(|x|x*x).sum();if s==0{return Err("zero rotor".into())}
 let rr=reverse(r);rotor_ck(s<=1048576&&gp(r,&rr,&[1,1,1])==vec![s,0,0,0,0,0,0,0])?;
 let basis=[[1,0,0],[0,1,0],[0,0,1]];let mut cols=[[0;3];3];let mut inv=[[0;3];3];
 for i in 0..3{cols[i]=rotor_act(r,&rr,&basis[i])?;inv[i]=rotor_act(&rr,r,&basis[i])?;}
 let m=rotor_trans(cols);let mt=rotor_trans(m);let ss=s*s;
 rotor_ck(rotor_mm(mt,m)==[[ss,0,0],[0,ss,0],[0,0,ss]]&&rotor_trans(inv)==mt)?;
 let a=m[0].map(|x|x as i128);let b=m[1].map(|x|x as i128);let c=m[2].map(|x|x as i128);
 let det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
 rotor_ck(det==(s as i128).pow(3))?;
 let action=rotor_act(r,&rr,v)?;rotor_ck((0..3).all(|i|action[i]==(0..3).map(|j|m[i][j]*v[j]).sum::<I>()))?;
 Ok(RotorAction{raw:rotor_extract(r),denominator:s,matrix_numerator:m,action_numerator:action,inverse_raw:rotor_extract(&rr),inverse_matrix_numerator:mt})
}
pub fn clifford_rotor(raw:&[I],vector:&[I],after:Option<&[I]>)->Result<RotorCertificate,Err>{
 check(raw,4,-16,16)?;check(vector,3,-16,16)?;let r=rotor_embed(raw);let first=rotor_eval(&r,vector)?;
 let composition=if let Some(q)=after{check(q,4,-16,16)?;let t=rotor_embed(q);let second=rotor_eval(&t,vector)?;
  let u=gp(&t,&r,&[1,1,1]);rotor_ck([1,2,4,7].iter().all(|&i|u[i]==0))?;let combined=rotor_eval(&u,vector)?;
  rotor_ck(combined.denominator==first.denominator*second.denominator&&combined.matrix_numerator==rotor_mm(second.matrix_numerator,first.matrix_numerator))?;
  Some((second,combined))}else{None};
 Ok(RotorCertificate{first,composition})
}

#[cfg(test)] mod rotor_tests {
 use super::*;
 fn vec(s:&str)->Vec<I>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn ints<'a>(xs:impl IntoIterator<Item=&'a I>)->String{xs.into_iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",")}
 fn enc(q:&RotorAction)->String{[ints(&q.raw),q.denominator.to_string(),ints(q.matrix_numerator.iter().flatten()),ints(&q.action_numerator),ints(&q.inverse_raw),ints(q.inverse_matrix_numerator.iter().flatten())].join("|")}
 #[test]fn independent_rotors(){let rows=include_str!("../tests/fixtures/clifford-rotor.tsv");assert_eq!(rows.lines().count(),120);
 for l in rows.lines(){let z:Vec<_>=l.split('\t').collect();let a=vec(z[0]);let v=vec(z[1]);let q=if z[2]=="-"{None}else{Some(vec(z[2]))};let r=clifford_rotor(&a,&v,q.as_ref().map(|x|x.as_slice())).unwrap();let mut s=enc(&r.first);if let Some((p,c))=r.composition{s+=&format!("|{}|{}",enc(&p),enc(&c));}assert_eq!(s,z[3]);
 let neg:Vec<_>=a.iter().map(|x|-x).collect();assert_eq!(clifford_rotor(&neg,&v,None).unwrap().first.matrix_numerator,r.first.matrix_numerator);}
 }
 #[test]fn rotor_guards(){assert!(clifford_rotor(&[0;4],&[1,2,3],None).is_err());assert!(clifford_rotor(&[1,0,0,I::MIN],&[1,2,3],None).is_err());assert!(clifford_rotor(&[1,0,0,0],&[1,2,3],Some(&[0;4])).is_err());}
}
