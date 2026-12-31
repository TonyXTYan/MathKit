//! Bounded second-kind trapezoid Nystrom and causal triangular solver.
#[path="pivoted_factorizations.rs"] mod pivoted_factorizations;
use self::pivoted_factorizations::{solve_pivoted_lu,Lu,Matrix};
type Res<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;
fn real(x:f64,a:f64,b:f64)->Res<f64>{if x.is_finite()&&a<=x&&x<=b{Ok(x)}else{Err("numeric domain")}}
fn amp(x:f64,lim:f64)->Res<f64>{real(x,-lim,lim)?;if x!=0.&&x.abs()<1e-100{Err("nonzero amplitude under resolution")}else{Ok(x)}}
fn two(a:f64,b:f64)->[f64;2]{let s=a+b;let v=s-a;[s,(a-(s-v))+(b-v)]}
fn prod(a:f64,b:f64)->[f64;2]{let p=a*b;if a==0.||b==0.{return [0.,0.]}
 let split=|x:f64|{let c=134217729.*x;let h=c-(c-x);(h,x-h)};let(ah,al)=split(a);let(bh,bl)=split(b);[p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]}
fn sum<I:IntoIterator<Item=f64>>(a:I)->f64{let mut e=vec![];for x in a{let mut q=x;let mut out=vec![];for v in e{let[s,l]=two(q,v);if l!=0.{out.push(l)}q=s;}if q!=0.{out.push(q)}e=out;}e.into_iter().sum()}
fn norm(a:&[f64])->f64{a.iter().map(|v|v.abs()).fold(0.,f64::max)}
fn row_norm(a:&Matrix)->f64{a.iter().map(|r|sum(r.iter().map(|v|v.abs()))).fold(0.,f64::max)}
struct Grid{n:usize,f:Vec<f64>,den:f64,h:f64,numerators:Vec<Vec<Vec<f64>>>,b:Matrix,a:Matrix,nodes:Vec<f64>}
fn read(kernel:&Matrix,forcing:&[f64],t:f64,lambda:f64,causal:bool)->Res<Grid>{
 real(t,0.0625,16.)?;amp(lambda,64.)?;if forcing.len()!=kernel.len()||forcing.len()<3||forcing.len()>if causal{257}else{65}{return Err("matrix/source shape or grid size")}
 let n=forcing.len()-1;for &v in forcing{amp(v,1e100)?;}for(i,r) in kernel.iter().enumerate(){if r.len()!=if causal{i+1}else{n+1}{return Err("kernel row shape")}for &v in r{amp(v,64.)?;}}
 let den=(2*n)as f64;let h=t/n as f64;let base=prod(lambda,t);let mut nums=vec![];let mut b=vec![];let mut a=vec![];
 for(i,r) in kernel.iter().enumerate(){let mut nr=vec![];let mut br=vec![];let mut ar=vec![];for(j,&v)in r.iter().enumerate(){let mut p=vec![];if causal&&i==0{p.push(0.)}else{let w=if j==0||j==if causal{i}else{n}{1.}else{2.};for x in base.iter().copied(){for y in prod(x,v).iter().copied(){p.extend_from_slice(&prod(y,w));}}}
 br.push(sum(p.iter().copied())/den);ar.push(sum(std::iter::once(if i==j{den}else{0.}).chain(p.iter().map(|v|-v)))/den);nr.push(p);}nums.push(nr);b.push(br);a.push(ar);}
 let nodes=(0..=n).map(|i|if i==n{t}else{i as f64*t/n as f64}).collect();Ok(Grid{n,f:forcing.to_vec(),den,h,numerators:nums,b,a,nodes})
}
fn terms(g:&Grid,i:usize,u:&[f64],end:usize)->Vec<f64>{let mut t=vec![];for j in 0..end{for &v in &g.numerators[i][j]{t.extend_from_slice(&prod(v,u[j]));}}t}
fn q_info(g:&Grid)->(f64,bool,bool){let mut q=0f64;let mut weak=true;let mut contraction=true;for r in &g.numerators{let mut t=vec![];for a in r{let sign=if sum(a.iter().copied())<0.{-1.}else{1.};t.extend(a.iter().map(|v|sign*v));}
 q=q.max(sum(t.iter().copied())/g.den);weak=weak&&sum(t.iter().copied().chain(std::iter::once(-g.den*2f64.powi(-32))))<=0.;let mut z=t;z.push(-g.den);z.extend_from_slice(&prod(g.den,64.*g.f.len()as f64*EPS));contraction=contraction&&sum(z)<0.;}(q,weak,contraction)}
fn rhs_prefix(g:&Grid,i:usize,u:&[f64],end:usize)->f64{let t=terms(g,i,u,end);let c=sum(t.iter().copied())/g.den;let f=g.f[i];let v=sum(vec![f,c]);if v.abs()<=1e-6*(f.abs()+c.abs()){sum(prod(g.den,f).iter().copied().chain(t))/g.den}else{v}}
fn factor_solve(f:&Lu,b:&[f64])->Vec<f64>{let n=b.len();let mut y=vec![];for i in 0..n{let mut t=vec![b[f.permutation[i]]];for j in 0..i{t.extend_from_slice(&prod(-f.l[i][j],y[j]));}y.push(sum(t));}let mut x=vec![0.;n];for i in(0..n).rev(){let mut t=vec![y[i]];for j in i+1..n{t.extend_from_slice(&prod(-f.u[i][j],x[j]));}x[i]=sum(t)/f.u[i][i];}x}
fn condition(a:&Matrix,f:&Lu)->f64{let n=a.len();let cols=(0..n).map(|j|factor_solve(f,&(0..n).map(|i|if i==j{1.}else{0.}).collect::<Vec<_>>())).collect::<Vec<_>>();row_norm(&a.iter().map(|r|r.iter().map(|v|v/f.scale).collect()).collect())*row_norm(&(0..n).map(|i|cols.iter().map(|c|c[i]).collect()).collect())}
#[derive(Debug)]pub struct Solution{pub nodes:Vec<f64>,pub step:f64,pub values:Vec<f64>,pub correction:Vec<f64>,pub residual:Vec<f64>,pub residual_infinity:f64,pub backward_residual:f64,pub relative_residual:f64,pub correction_visibility:f64,pub correction_visible:bool,pub contraction_q:f64,pub contractive_error_indicator:Option<f64>,pub condition_metric:f64,pub condition_metric_kind:&'static str,pub condition_indicator:f64,pub absolute_error_indicator:f64,pub pointwise_unresolved_count:usize,pub parent_backward_error:Option<f64>,pub weak_iterations:usize,pub matrix:Matrix,pub weighted_kernel:Matrix}
fn diagnostics(g:Grid,u:Vec<f64>,metric:f64,kind:&'static str,parent:Option<f64>,weak_iterations:usize)->Res<Solution>{
 if u.iter().any(|x|!x.is_finite()||x.abs()>1e110){return Err("solution range unresolved")}let ind=64.*u.len()as f64*EPS*metric;if !(ind<=1e-3){return Err("conditioning unresolved")}
 let mut corr=vec![];let mut res=vec![];for i in 0..u.len(){let t=terms(&g,i,&u,g.numerators[i].len());corr.push(sum(t.iter().copied())/g.den);let mut r=prod(g.den,u[i]).to_vec();r.extend_from_slice(&prod(-g.den,g.f[i]));r.extend(t.iter().map(|v|-v));res.push(sum(r)/g.den);}
 let ri=norm(&res);let(q,_,contraction)=q_info(&g);let an=row_norm(&g.a);let scale=an*norm(&u)+norm(&g.f);let back=if scale==0.{0.}else{ri/scale};let cs=norm(&u).max(norm(&g.f)).max(norm(&corr));let rel=if cs==0.{0.}else{ri/cs};if !(back<=64.*u.len()as f64*EPS&&rel<=1e-7){return Err("discrete quadrature residual unresolved")}
 let cn=norm(&corr);let vis=if cn==0.{0.}else{norm(&u.iter().zip(&g.f).zip(&corr).map(|((&v,&f),&c)|sum(vec![v,-f,-c])).collect::<Vec<_>>())/cn};let error=ri*metric/an;let unresolved=if error==0.{0}else{u.iter().filter(|v|v.abs()<=1e6*error).count()};
 Ok(Solution{nodes:g.nodes,step:g.h,values:u,correction:corr,residual:res,residual_infinity:ri,backward_residual:back,relative_residual:rel,correction_visibility:vis,correction_visible:vis<=1e-6,contraction_q:q,contractive_error_indicator:if contraction{Some(ri/(1.-q))}else{None},condition_metric:metric,condition_metric_kind:kind,condition_indicator:ind,absolute_error_indicator:error,pointwise_unresolved_count:unresolved,parent_backward_error:parent,weak_iterations,matrix:g.a,weighted_kernel:g.b})
}
pub fn fredholm_trapezoid(kernel:&Matrix,forcing:&[f64],t:f64,lambda:f64)->Res<Solution>{
 let g=read(kernel,forcing,t,lambda,false)?;let s=if norm(&g.f)==0.{1.}else{norm(&g.f)};
 if g.numerators.iter().flatten().flatten().all(|v|*v==0.){let u=g.f.clone();return diagnostics(g,u,1.,"exact-identity",None,0)}
 let(q,weak,_)=q_info(&g);if weak{let mut u=g.f.clone();for _ in 0..3{u=(0..=g.n).map(|i|rhs_prefix(&g,i,&u,g.n+1)).collect();}return diagnostics(g,u,(1.+q)/(1.-q),"weak-contraction-infinity-bound-indicator",None,3)}
 let sol=solve_pivoted_lu(&g.a,&g.f.iter().map(|v|v/s).collect::<Vec<_>>(),None)?;let u=sol.diagnostics.coefficients.iter().map(|v|v*s).collect();let metric=condition(&g.a,&sol.factor);diagnostics(g,u,metric,"estimated-infinity-condition",sol.diagnostics.backward_error,0)
}
pub fn volterra_trapezoid(kernel:&Matrix,forcing:&[f64],t:f64,lambda:f64)->Res<Solution>{
 let g=read(kernel,forcing,t,lambda,true)?;let(mut u,mut bounds)=(vec![],vec![]);let mut max_bound=0f64;
 for i in 0..=g.n{let piv=g.a[i][i];let mass=1.+g.b[i][i].abs();if !(piv.abs()>64.*EPS*mass){return Err("triangular diagonal unresolved")}
 let no_row=g.numerators[i].iter().flatten().all(|v|*v==0.);let val=if no_row{g.f[i]}else{rhs_prefix(&g,i,&u,i)/piv};if !val.is_finite()||val.abs()>1e110{return Err("solution range unresolved")}u.push(val);
 let mut t=vec![1.];for j in 0..i{t.extend_from_slice(&prod(g.b[i][j].abs(),bounds[j]));}let rb=sum(t)/piv.abs();if !rb.is_finite()||rb>1e13{return Err("inverse bound unresolved")}bounds.push(rb);max_bound=max_bound.max(rb);
 }let metric=row_norm(&g.a)*max_bound;diagnostics(g,u,metric,"triangular-infinity-condition-indicator",None,0)
}
#[cfg(test)]mod tests{use super::*;#[test]fn simple(){let k=vec![vec![1.;5];5];let f=vec![1.;5];let a=fredholm_trapezoid(&k,&f,1.,0.5).unwrap();assert!((a.values[4]-2.).abs()<1e-15);let k=k.iter().enumerate().map(|(i,r)|r[..i+1].to_vec()).collect();let z=volterra_trapezoid(&k,&f,1.,0.5).unwrap();assert!((z.values[4]-1.6497975308641974).abs()<1e-15);}}
#[cfg(test)]mod reference_tests{
 use super::*;fn arr(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}fn mat(s:&str)->Matrix{s.split(';').map(arr).collect()}
 fn near(a:&[f64],b:&[f64],scale:f64,tol:f64){assert_eq!(a.len(),b.len());let er=norm(&a.iter().zip(b).map(|(x,y)|x-y).collect::<Vec<_>>());assert!(er<=tol*scale.max(1e-300),"error {} scale {}",er,scale);}
 #[test]fn references(){let mut count=0;for e in std::fs::read_dir("tests/fixtures").unwrap(){let p=e.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("integral-equations-"){continue}
 for l in std::fs::read_to_string(p).unwrap().lines(){let q=l.split('|').collect::<Vec<_>>();let causal=q[0]=="V";let t=q[1].parse().unwrap();let lam=q[2].parse().unwrap();let k=mat(q[3]);let f=arr(q[4]);let u=arr(q[5]);let c=arr(q[6]);let qc=arr(q[7]);let diag=arr(q[8]);let z=if causal{volterra_trapezoid(&k,&f,t,lam)}else{fredholm_trapezoid(&k,&f,t,lam)}.unwrap();count+=1;
 near(&z.values,&u,norm(&u),5e-10);near(&z.correction,&c,norm(&c),5e-10);near(&[z.contraction_q],&[qc[0]],qc[0].abs(),5e-10);near(&z.matrix.iter().enumerate().map(|(i,r)|r[i]).collect::<Vec<_>>(),&diag,norm(&diag),5e-10);assert!(z.condition_metric>=qc[1]*(1.-1e-8));if !causal&&z.weak_iterations==0&&z.condition_metric_kind!="exact-identity"{near(&[z.condition_metric],&[qc[1]],qc[1],1e-7);}assert!(z.backward_residual<=64.*f.len()as f64*EPS);assert_eq!(z.contractive_error_indicator.is_some(),qc[0]<1.-64.*f.len()as f64*EPS);
 }}assert_eq!(count,74);}
 fn manufactured(n:usize,causal:bool)->(Matrix,Vec<f64>,Vec<f64>){let x=(0..=n).map(|i|i as f64/n as f64).collect::<Vec<_>>();let k=x.iter().enumerate().map(|(i,a)|x[..if causal{i+1}else{n+1}].iter().map(|b|a+2.*b+a*b).collect()).collect();let f=x.iter().map(|&v|{let e=if causal{v}else{1.};let a=e+e*e/2.+e.powi(3)/3.;let b=e*e/2.+e.powi(3)/3.+e.powi(4)/4.;1.+v+v*v-0.125*(v*a+(2.+v)*b)}).collect();let u=x.iter().map(|v|1.+v+v*v).collect();(k,f,u)}
 #[test]fn refinement(){for &causal in &[false,true]{let mut prev=f64::INFINITY;for &n in &[4,8,16,32,64]{let(k,f,u)=manufactured(n,causal);let z=if causal{volterra_trapezoid(&k,&f,1.,0.125)}else{fredholm_trapezoid(&k,&f,1.,0.125)}.unwrap();let er=norm(&z.values.iter().zip(&u).map(|(v,w)|v-w).collect::<Vec<_>>());assert!(prev>3.5*er);prev=er;}assert!(prev<1e-4);}
 let mut prev=f64::INFINITY;for &n in &[4,8,16,32,64]{let k=(0..=n).map(|i|vec![1.;i+1]).collect();let z=volterra_trapezoid(&k,&vec![1.;n+1],1.,0.5).unwrap();let er=(z.values[n]-0.5f64.exp()).abs();assert!(prev>3.5*er);prev=er;}assert!(prev<1e-5);}
 #[test]fn guards(){let f=[1e99,1e-100,-1e99,0.];let k=vec![vec![1.;4];4];let a=fredholm_trapezoid(&k,&f,1.,0.).unwrap();let kb=k.iter().enumerate().map(|(i,r)|r[..i+1].to_vec()).collect();let b=volterra_trapezoid(&kb,&f,1.,0.).unwrap();for z in [a,b].iter(){assert_eq!(z.values,f);assert_eq!(z.residual_infinity,0.);}
 let z=fredholm_trapezoid(&vec![vec![1e-100;5];5],&[1e100;5],1.,1e-100).unwrap();assert_eq!(z.weak_iterations,3);assert!(!z.correction_visible);near(&z.correction,&[1e-100;5],1e-100,2e-15);assert_eq!(z.residual_infinity,1e-100);
 let mut k=vec![vec![0.;3];3];k[0][0]=2f64.powi(-30);assert_eq!(fredholm_trapezoid(&k,&[1.;3],1.,1.).unwrap().weak_iterations,3);k[0][0]=f64::from_bits(k[0][0].to_bits()+1);assert_eq!(fredholm_trapezoid(&k,&[1.;3],1.,1.).unwrap().weak_iterations,0);k[0][0]=2f64.powi(-30);k[0][1]=1e-100;assert!(fredholm_trapezoid(&k,&[1.;3],1.,1.).is_err());
 assert!(fredholm_trapezoid(&vec![vec![1.;5];5],&[1.;5],1.,1.).is_err());let mut k=(0..5).map(|i|vec![0.;i+1]).collect::<Matrix>();k[2][2]=8.;assert!(volterra_trapezoid(&k,&[1.;5],1.,1.).is_err());assert!(fredholm_trapezoid(&vec![vec![1.;3];3],&[1.;3],1.,1e-101).is_err());}
}
