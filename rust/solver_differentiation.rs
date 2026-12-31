//! Checked linear solve derivatives with actual parent LU.
#[path="pivoted_factorizations.rs"]mod pivoted_factorizations;
use self::pivoted_factorizations::solve_pivoted_lu;
type Matrix=Vec<Vec<f64>>;
type Res<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;const SPLIT:f64=134217729.;
#[derive(Debug,Clone)]pub struct Condition{pub condition_indicator:f64,pub inverse_residual:f64,pub transpose_inverse_residual:f64,pub inverse_norm:f64,pub transpose_inverse_norm:f64}
#[derive(Debug,Clone)]pub struct Solve{pub x:Vec<f64>,pub error:f64,pub relative_resolved:Vec<bool>,pub backward_error:f64,pub growth_factor:f64,pub residual_inf:f64,pub cancellation_risk:bool}
#[derive(Debug,Clone)]pub struct Direction{pub rhs:Vec<f64>,pub error:f64,pub relative_resolved:Vec<bool>}
#[derive(Debug,Clone)]pub struct Objective{pub value:f64,pub absolute_indicator:f64,pub relative_resolved:bool}
#[derive(Debug,Clone)]pub struct Derivatives{pub dimension:usize,pub condition:Condition,pub primal:Solve,pub adjoint:Solve,pub tangent:Solve,pub adjoint_tangent:Solve,pub tangent_rhs:Direction,pub adjoint_tangent_rhs:Direction,
 pub objective:Objective,pub directional_objective:Objective,pub dual_directional_objective:f64,pub dual_residual:f64,pub dual_absolute_indicator:f64,
 pub gradient_b:Vec<f64>,pub gradient_b_absolute_indicator:f64,pub gradient_b_relative_resolved:Vec<bool>,pub gradient_a:Matrix,pub gradient_a_absolute_indicators:Matrix,pub gradient_a_relative_resolved:Vec<Vec<bool>>,
 pub hessian_vector_b:Vec<f64>,pub hessian_vector_b_absolute_indicator:f64,pub hessian_vector_b_relative_resolved:Vec<bool>,pub hessian_vector_a:Matrix,pub hessian_vector_a_absolute_indicators:Matrix,pub hessian_vector_a_relative_resolved:Vec<Vec<bool>>}
fn input(x:f64)->bool{x.is_finite()&&x.abs()<=1e50&&(x==0.||x.abs()>=1e-50)}
fn checked(x:f64)->Res<f64>{if !x.is_finite()||x.abs()>1e200||(x!=0.&&x.abs()<1e-200){Err("unresolved numerical intermediate")}else{Ok(x)}}
fn output(x:f64)->Res<f64>{if !x.is_finite()||x.abs()>1e100||(x!=0.&&x.abs()<1e-100){Err("unresolved numerical output")}else{Ok(x)}}
fn maxabs(v:&[f64])->f64{v.iter().fold(0f64,|s,x|s.max(x.abs()))}
fn norm(a:&Matrix)->f64{a.iter().map(|r|r.iter().map(|x|x.abs()).sum::<f64>()).fold(0.,f64::max)}
fn transpose(a:&Matrix)->Matrix{(0..a[0].len()).map(|i|a.iter().map(|r|r[i]).collect()).collect()}
fn two_product(a:f64,b:f64)->Res<(f64,f64)>{if a==0.||b==0.{return Ok((0.,0.))}let p=checked(a*b)?;if p==0.{return Err("underflow product")}let ac=SPLIT*a;let bc=SPLIT*b;let ah=ac-(ac-a);let al=a-ah;let bh=bc-(bc-b);let bl=b-bh;Ok((p,((ah*bh-p)+ah*bl+al*bh)+al*bl))}
fn grow(e:Vec<f64>,x:f64)->Res<Vec<f64>>{let mut q=x;let mut out=Vec::new();for y in e{let s=checked(q+y)?;let b=s-q;let t=(q-(s-b))+(y-b);if t!=0.{out.push(t)}q=s}if q!=0.||out.is_empty(){out.push(q)}Ok(out)}
fn terms(pairs:impl IntoIterator<Item=(f64,f64)>)->Res<(f64,f64)>{let mut e=Vec::new();let mut mass=0.;for (a,b)in pairs{let(p,t)=two_product(a,b)?;mass=checked(mass+p.abs())?;if t!=0.{e=grow(e,t)?}if p!=0.{e=grow(e,p)?}}Ok((checked(e.iter().sum())?,mass))}
fn residual(a:&Matrix,x:&[f64],b:&[f64])->Res<Vec<(f64,f64)>>{a.iter().enumerate().map(|(i,r)|terms(std::iter::once((b[i],1.)).chain(r.iter().zip(x).map(|(v,z)|(-v,*z))))).collect()}
fn defect(a:&Matrix,b:&Matrix)->Res<f64>{let bt=transpose(b);let mut result=Vec::new();for(i,r)in a.iter().enumerate(){let mut row=Vec::new();for(j,c)in bt.iter().enumerate(){row.push(terms(std::iter::once((if i==j{1.}else{0.},1.)).chain(r.iter().zip(c).map(|(v,z)|(-v,*z))))?.0)}result.push(row)}Ok(norm(&result))}
fn estimate(a:&Matrix)->Res<Condition>{
 let n=a.len();let scale=a.iter().fold(0f64,|s,r|s.max(maxabs(r)));if scale==0.{return Err("zero matrix")}
 let s:Matrix=a.iter().map(|r|r.iter().map(|v|v/scale).collect()).collect();let mut cols=Vec::new();
 for j in 0..n{let b:Vec<_>=(0..n).map(|i|if i==j{1.}else{0.}).collect();cols.push(solve_pivoted_lu(&s,&b,None).map_err(|_|"inverse estimation LU failed")?.diagnostics.coefficients.into_iter().map(output).collect::<Res<Vec<_>>>()?)}
 let b=transpose(&cols);let st=transpose(&s);let bt=transpose(&b);let e=defect(&s,&b)?;let et=defect(&st,&bt)?;let c=(norm(&s)*norm(&b)).max(norm(&st)*norm(&bt));
 if !c.is_finite()||c>1e6||e>1e-7||et>1e-7{return Err("unresolved matrix conditioning")}
 Ok(Condition{condition_indicator:c,inverse_residual:e,transpose_inverse_residual:et,inverse_norm:norm(&b)/scale,transpose_inverse_norm:norm(&bt)/scale})
}
fn solve(a:&Matrix,b:&[f64],condition:f64,invnorm:f64,invres:f64,rhs_error:f64)->Res<Solve>{
 let n=a.len() as f64;let r=solve_pivoted_lu(a,b,None).map_err(|_|"LU solve unresolved")?;let x=r.diagnostics.coefficients.into_iter().map(output).collect::<Res<Vec<_>>>()?;let res=residual(a,&x,b)?;let rn=res.iter().map(|t|t.0.abs()).fold(0.,f64::max);let mass=res.iter().map(|t|t.1).fold(0.,f64::max);
 let error=checked(invnorm/(1.-invres)*(rn+8.*n*EPS*mass+rhs_error)+64.*n*EPS*condition*maxabs(&x))?;
 if error>0.&&error>1e-4*maxabs(&x){return Err("unresolved solve forward sensitivity")}
 Ok(Solve{relative_resolved:x.iter().map(|v|v.abs()>100.*error).collect(),x,error,backward_error:r.diagnostics.backward_error.ok_or("backward error unavailable")?,growth_factor:r.factor.growth_factor,residual_inf:rn,cancellation_risk:r.diagnostics.cancellation_risk})
}
fn rhs(da:&Matrix,x:&[f64],db:&[f64],xe:f64)->Res<Direction>{
 let n=x.len() as f64;let rr=residual(da,x,db)?;let r=rr.iter().map(|t|output(t.0)).collect::<Res<Vec<_>>>()?;let error=checked(rr.iter().map(|t|8.*n*EPS*t.1).fold(0.,f64::max)+norm(da)*xe)?;
 if error>0.&&error>1e-5*maxabs(&r){return Err("unresolved directional RHS cancellation")}
 Ok(Direction{relative_resolved:r.iter().map(|v|v.abs()>100.*error).collect(),rhs:r,error})
}
fn objective(g:&[f64],x:&[f64],e:f64)->Res<Objective>{let(z,m)=terms(g.iter().zip(x).map(|(a,b)|(*a,*b)))?;let ind=checked(g.iter().map(|x|x.abs()).sum::<f64>()*e+8.*g.len() as f64*EPS*m)?;Ok(Objective{value:output(z)?,absolute_indicator:ind,relative_resolved:z.abs()>100.*ind})}
fn flags(v:&Matrix,e:&Matrix)->Vec<Vec<bool>>{v.iter().zip(e).map(|(r,s)|r.iter().zip(s).map(|(a,b)|a.abs()>100.*b).collect()).collect()}
pub fn differentiate_linear_solve(a:&Matrix,b:&[f64],g:&[f64],da:&Matrix,db:&[f64])->Res<Derivatives>{
 let n=a.len();if !(1..=16).contains(&n)||da.len()!=n||a.iter().chain(da).any(|r|r.len()!=n||r.iter().any(|x|!input(*x)))||[b,g,db].iter().any(|r|r.len()!=n||r.iter().any(|x|!input(*x))){return Err("bounded input or shape")}
 let at=transpose(a);let dat=transpose(da);let c=estimate(a)?;let ce=c.condition_indicator;let inn=c.inverse_norm;let itn=c.transpose_inverse_norm;let ir=c.inverse_residual;let itr=c.transpose_inverse_residual;
 let x=solve(a,b,ce,inn,ir,0.)?;let l=solve(&at,g,ce,itn,itr,0.)?;let r=rhs(da,&x.x,db,x.error)?;let dx=solve(a,&r.rhs,ce,inn,ir,r.error)?;
 let lr=rhs(&dat,&l.x,&vec![0.;n],l.error)?;let dl=solve(&at,&lr.rhs,ce,itn,itr,lr.error)?;let(xx,ll,ddx,ddl)=(&x.x,&l.x,&dx.x,&dl.x);let(xe,le,dxe,dle)=(x.error,l.error,dx.error,dl.error);
 let(mut ga,mut ge,mut hv,mut he)=(vec![],vec![],vec![],vec![]);
 for i in 0..n{let(mut ar,mut er,mut hr,mut eh)=(vec![],vec![],vec![],vec![]);for j in 0..n{
 let p=two_product(ll[i],xx[j])?.0;ar.push(output(-p)?);er.push(checked(ll[i].abs()*xe+xx[j].abs()*le+le*xe+2.*EPS*p.abs())?);
 let(v,m)=terms([(-ddl[i],xx[j]),(-ll[i],ddx[j])].iter().cloned())?;hr.push(output(v)?);eh.push(checked(ddl[i].abs()*xe+xx[j].abs()*dle+dle*xe+ll[i].abs()*dxe+ddx[j].abs()*le+le*dxe+8.*n as f64*EPS*m)?);
 }ga.push(ar);ge.push(er);hv.push(hr);he.push(eh)}
 let ov=objective(g,xx,xe)?;let od=objective(g,ddx,dxe)?;let dual=objective(ll,&r.rhs,0.)?;
 let di=checked(dual.absolute_indicator+maxabs(&r.rhs)*n as f64*le+maxabs(ll)*n as f64*r.error+od.absolute_indicator)?;
 let dr=checked(od.value-dual.value)?;let gb=ll.clone();let hb=ddl.clone();
 Ok(Derivatives{dimension:n,condition:c,primal:x,adjoint:l,tangent:dx,adjoint_tangent:dl,tangent_rhs:r,adjoint_tangent_rhs:lr,objective:ov,directional_objective:od,dual_directional_objective:dual.value,dual_residual:dr,dual_absolute_indicator:di,
 gradient_b_relative_resolved:gb.iter().map(|v|v.abs()>100.*le).collect(),gradient_b:gb,gradient_b_absolute_indicator:le,gradient_a_relative_resolved:flags(&ga,&ge),gradient_a:ga,gradient_a_absolute_indicators:ge,
 hessian_vector_b_relative_resolved:hb.iter().map(|v|v.abs()>100.*dle).collect(),hessian_vector_b:hb,hessian_vector_b_absolute_indicator:dle,hessian_vector_a_relative_resolved:flags(&hv,&he),hessian_vector_a:hv,hessian_vector_a_absolute_indicators:he})
}
#[cfg(test)]mod tests{
 use super::*;
 fn nums(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn mat(s:&str,n:usize)->Matrix{nums(s).chunks(n).map(|r|r.to_vec()).collect()}
 fn flat(a:&Matrix)->Vec<f64>{a.iter().flatten().cloned().collect()}
 fn check(a:&[f64],b:&[f64],e:&[f64]){assert_eq!(a.len(),b.len());for ((x,y),ind)in a.iter().zip(b).zip(e){assert!((x-y).abs()<=(2e-12*y.abs()).max(*ind),"{} != {}, indicator {}",x,y,ind)}}
 #[test]fn exact_derivatives(){for file in [include_str!("../tests/solver-differentiation-1.txt"),include_str!("../tests/solver-differentiation-2.txt"),include_str!("../tests/solver-differentiation-3.txt")].iter(){for line in file.lines(){
 let a:Vec<_>=line.split('|').collect();let n=a[0].parse::<usize>().unwrap();let r=differentiate_linear_solve(&mat(a[1],n),&nums(a[2]),&nums(a[3]),&mat(a[4],n),&nums(a[5])).unwrap();
 for(i,p)in [(6,&r.primal),(7,&r.adjoint),(8,&r.tangent),(9,&r.adjoint_tangent)].iter(){check(&p.x,&nums(a[*i]),&vec![p.error;n])}
 check(&flat(&r.gradient_a),&nums(a[10]),&flat(&r.gradient_a_absolute_indicators));check(&flat(&r.hessian_vector_a),&nums(a[11]),&flat(&r.hessian_vector_a_absolute_indicators));
 check(&[r.objective.value,r.directional_objective.value],&[a[12].parse().unwrap(),a[13].parse().unwrap()],&[r.objective.absolute_indicator,r.directional_objective.absolute_indicator]);assert!(r.dual_residual.abs()<=r.dual_absolute_indicator+1e-300);
 }}}
 #[test]fn guards(){assert!(differentiate_linear_solve(&vec![vec![0.]],&[1.],&[1.],&vec![vec![1.]],&[1.]).is_err());assert!(differentiate_linear_solve(&vec![vec![2.]],&[2.],&[1.],&vec![vec![1.]],&[1.]).is_err());assert!(differentiate_linear_solve(&vec![vec![1e-51]],&[1.],&[1.],&vec![vec![1.]],&[1.]).is_err());assert!(differentiate_linear_solve(&vec![vec![1.,0.],vec![0.,1e-8]],&[1.,1.],&[1.,1.],&vec![vec![0.;2];2],&[0.,0.]).is_err());let r=differentiate_linear_solve(&vec![vec![1.,0.],vec![0.,1.]],&[0.,0.],&[0.,0.],&vec![vec![0.;2];2],&[0.,0.]).unwrap();assert_eq!(r.tangent.x,vec![0.,0.]);assert!(flat(&r.hessian_vector_a).iter().all(|v|*v==0.))}
}
