//! Exact bounded affine-chart and exterior-form reference.
use std::convert::TryInto;
type I=i64;
pub type ResultRows=Vec<Vec<String>>;
fn checked<const N:usize>(a:&[I])->Result<[I;N],String>{
 if a.len()!=N||a.iter().any(|x|!(-16..=16).contains(x)){return Err("bounded integer vector".into())}
 Ok(a.try_into().unwrap())
}
fn det(j:[I;4])->I{j[0]*j[3]-j[1]*j[2]}
fn adj(j:[I;4])->[I;4]{[j[3],-j[1],-j[2],j[0]]}
fn tr(j:[I;4])->[I;4]{[j[0],j[2],j[1],j[3]]}
fn mv(j:[I;4],v:[I;2])->[I;2]{[j[0]*v[0]+j[1]*v[1],j[2]*v[0]+j[3]*v[1]]}
fn dot(a:[I;2],b:[I;2])->I{a[0]*b[0]+a[1]*b[1]}
fn mm(j:[I;4],k:[I;4])->[I;4]{let [a,b]=mv(j,[k[0],k[2]]);let [c,d]=mv(j,[k[1],k[3]]);[a,c,b,d]}
fn add<const N:usize>(a:[I;N],b:[I;N])->[I;N]{std::array::from_fn(|i|a[i]+b[i])}
fn sub<const N:usize>(a:[I;N],b:[I;N])->[I;N]{std::array::from_fn(|i|a[i]-b[i])}
fn mul<const N:usize>(a:[I;N],k:I)->[I;N]{a.map(|x|x*k)}
fn chart(j:&[I])->Result<[I;4],String>{let a=checked(j)?;if det(a)==0{Err("singular chart".into())}else{Ok(a)}}
fn rat(mut n:I,mut d:I)->String{if d<0{n=-n;d=-d}let(mut a,mut b)=(n.abs(),d);while b!=0{(a,b)=(b,a%b)}n/=a;d/=a;if d==1{n.to_string()}else{format!("{n}/{d}")}}
fn row<const N:usize>(a:[I;N])->Vec<String>{a.map(|x|x.to_string()).to_vec()}
fn rrow<const N:usize>(a:[I;N],d:I)->[String;N]{a.map(|x|rat(x,d))}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ChartGeometry {
 pub determinant:I,pub orientation:I,pub image:[I;2],pub inverse:[String;4],pub inverse_offset:[String;2],
 pub pushforward:[I;2],pub pullback:[I;2],pub metric:[I;4],pub ambient_pairing:I,pub chart_pairing:I,
 pub ambient_norm_squared:I,pub chart_norm_squared:I,pub metric_determinant:I,
}
impl ChartGeometry {
 pub fn rows(&self)->ResultRows { vec![row([self.determinant]),row([self.orientation]),row(self.image),self.inverse.to_vec(),self.inverse_offset.to_vec(),row(self.pushforward),row(self.pullback),row(self.metric),row([self.ambient_pairing]),row([self.chart_pairing]),row([self.ambient_norm_squared]),row([self.chart_norm_squared]),row([self.metric_determinant])] }
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ChartTransition {pub linear:[String;4],pub offset:[String;2],pub determinant:String}
impl ChartTransition {
 pub fn rows(&self)->ResultRows {vec![self.linear.to_vec(),self.offset.to_vec(),vec![self.determinant.clone()]]}
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ExteriorForms {
 pub wedge:[I;6],pub first_pullback:[I;6],pub second_pullback:[I;6],pub pullback_wedge:[I;6],pub wedge_after:[I;6],
 pub derivative:I,pub derivative_after:I,pub pullback_derivative:I,pub boundary_integral:String,pub area_integral:String,
}
impl ExteriorForms{
 pub fn rows(&self)->ResultRows{vec![row(self.wedge),row(self.first_pullback),row(self.second_pullback),row(self.pullback_wedge),row(self.wedge_after),row([self.derivative]),row([self.derivative_after]),row([self.pullback_derivative]),vec![self.boundary_integral.clone()],vec![self.area_integral.clone()]]}
}
/// Named exact chart geometry; rows() gives canonical fixture representation.
pub fn affine_chart_geometry(matrix:&[I],offset:&[I],point:&[I],vector:&[I],covector:&[I])->Result<ChartGeometry,String>{
 let j=chart(matrix)?;let b=checked(offset)?;let t=checked(point)?;let v=checked(vector)?;let c=checked(covector)?;let d=det(j);
 let x=add(mv(j,t),b);let push=mv(j,v);let pull=mv(tr(j),c);let g=mm(tr(j),j);
 Ok(ChartGeometry{determinant:d,orientation:d.signum(),image:x,inverse:rrow(adj(j),d),inverse_offset:rrow(mul(mv(adj(j),b),-1),d),pushforward:push,pullback:pull,metric:g,ambient_pairing:dot(c,push),chart_pairing:dot(pull,v),ambient_norm_squared:dot(push,push),chart_norm_squared:dot(v,mv(g,v)),metric_determinant:det(g)})
}
pub fn affine_chart_transition(matrix_a:&[I],offset_a:&[I],matrix_b:&[I],offset_b:&[I])->Result<ChartTransition,String>{
 let a=chart(matrix_a)?;let x=checked(offset_a)?;let b=chart(matrix_b)?;let y=checked(offset_b)?;let d=det(b);let l=adj(b);
 Ok(ChartTransition{linear:rrow(mm(l,a),d),offset:rrow(mv(l,sub(x,y)),d),determinant:rat(det(a),d)})
}
fn polynomial(a:[I;3],b:[I;3])->[I;6]{[a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[2]*b[0],a[1]*b[1],a[1]*b[2]+a[2]*b[1],a[2]*b[2]]}
fn wedge(a:[I;6],b:[I;6])->[I;6]{sub(polynomial(a[..3].try_into().unwrap(),b[3..].try_into().unwrap()),polynomial(a[3..].try_into().unwrap(),b[..3].try_into().unwrap()))}
fn derivative(a:[I;6])->I{a[4]-a[2]}
fn pull(j:[I;4],b:[I;2],a:[I;6])->[I;6]{
 let u=[a[0]+a[1]*b[0]+a[2]*b[1],a[1]*j[0]+a[2]*j[2],a[1]*j[1]+a[2]*j[3]];
 let v=[a[3]+a[4]*b[0]+a[5]*b[1],a[4]*j[0]+a[5]*j[2],a[4]*j[1]+a[5]*j[3]];
 let [a,b,c]=add(mul(u,j[0]),mul(v,j[2]));let [d,e,f]=add(mul(u,j[1]),mul(v,j[3]));[a,b,c,d,e,f]
}
fn substitute(j:[I;4],b:[I;2],w:[I;6])->[I;6]{
 let x=[b[0],j[0],j[1]];let y=[b[1],j[2],j[3]];
 let terms=[[1,0,0,0,0,0],[x[0],x[1],x[2],0,0,0],[y[0],y[1],y[2],0,0,0],polynomial(x,x),polynomial(x,y),polynomial(y,y)];
 (0..6).fold([0;6],|s,i|add(s,mul(terms[i],w[i])))
}
fn boundary(j:[I;4],b:[I;2],a:[I;6])->I{
 let vs=[[0,0],[1,0],[1,1],[0,1]].map(|v|add(mv(j,v),b));
 (0..4).map(|i|{let x=vs[i];let y=vs[(i+1)%4];let delta=sub(y,x);let sum=add(x,y);
 delta[0]*(2*a[0]+a[1]*sum[0]+a[2]*sum[1])+delta[1]*(2*a[3]+a[4]*sum[0]+a[5]*sum[1])}).sum()
}
pub fn affine_exterior_forms(matrix:&[I],offset:&[I],first:&[I],second:&[I])->Result<ExteriorForms,String>{
 let j=chart(matrix)?;let b=checked(offset)?;let a=checked(first)?;let c=checked(second)?;let d=det(j);
 let aa=pull(j,b,a);let cc=pull(j,b,c);let w=wedge(a,c);
 Ok(ExteriorForms{wedge:w,first_pullback:aa,second_pullback:cc,pullback_wedge:mul(substitute(j,b,w),d),wedge_after:wedge(aa,cc),derivative:derivative(a),derivative_after:derivative(aa),pullback_derivative:d*derivative(a),boundary_integral:rat(boundary(j,b,a),2),area_integral:rat(d*derivative(a),1)})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<I>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/affine-forms.txt").lines(){
 let f:Vec<_>=line.split('|').collect();
 let inputs:Vec<_>=f[1..match f[0]{"G"=>6,"T"|"F"=>5,_=>panic!()}].iter().map(|v|ints(v)).collect();
 let data=match f[0]{"G"=>affine_chart_geometry(&inputs[0],&inputs[1],&inputs[2],&inputs[3],&inputs[4]).unwrap().rows(),"T"=>affine_chart_transition(&inputs[0],&inputs[1],&inputs[2],&inputs[3]).unwrap().rows(),"F"=>affine_exterior_forms(&inputs[0],&inputs[1],&inputs[2],&inputs[3]).unwrap().rows(),_=>unreachable!()};
 let expected=&f[inputs.len()+1..];assert_eq!(data.iter().map(|r|r.join(",")).collect::<Vec<_>>(),expected);count+=1;
 }assert_eq!(count,150)}
 #[test]fn bounds(){assert!(affine_chart_geometry(&[1,2,2,4],&[0,0],&[0,0],&[0,0],&[0,0]).is_err());assert!(affine_chart_transition(&[1,0,0,1],&[0,0],&[i64::MIN,0,0,1],&[0,0]).is_err());assert!(affine_exterior_forms(&[1,0,0,1],&[0,0],&[0;6],&[0;5]).is_err());}
}
