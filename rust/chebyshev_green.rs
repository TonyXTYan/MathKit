// Actual Chebyshev–Lobatto collocation with parent pivoted LU.
#[path="pivoted_factorizations.rs"]mod pivoted_factorizations;
use self::pivoted_factorizations::{Lu,solve_pivoted_lu};
type R<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;
fn integer(x:usize,a:usize,b:usize)->R<usize>{if a<=x&&x<=b{Ok(x)}else{Err("integer domain")}}
fn real(x:f64,a:f64,b:f64)->R<f64>{if x.is_finite()&&a<=x&&x<=b{Ok(x)}else{Err("real domain")}}
fn amplitude(x:f64)->R<f64>{real(x,-1e100,1e100)?;if x!=0.&&x.abs()<1e-100{Err("nonzero amplitude under resolution")}else{Ok(x)}}
fn parameter(k:f64)->R<f64>{real(k,0.,64.)?;if k!=0.&&k<2f64.powi(-200){Err("kappa under resolution")}else{Ok(k)}}
fn values(v:&[f64])->R<usize>{let n=integer(v.len(),3,65)?-1;for &x in v{amplitude(x)?;}Ok(n)}
fn two(a:f64,b:f64)->[f64;2]{let t=a+b;let v=t-a;[t,(a-(t-v))+(b-v)]}
fn prod(a:f64,b:f64)->[f64;2]{let p=a*b;[p,a.mul_add(b,-p)]}
fn sum(a:&[f64])->f64{let mut e:Vec<f64>=vec![];for &x in a{let mut q=x;let mut out=vec![];for v in e{let[t,l]=two(q,v);if l!=0.{out.push(l)}q=t}if q!=0.{out.push(q)}e=out}e.iter().fold(0.,|s,x|s+x)}
fn dot(a:&[f64],b:&[f64],offset:f64,sign:f64)->f64{let mut t=vec![offset];for(&x,&y)in a.iter().zip(b){t.extend_from_slice(&prod(x,sign*y))}sum(&t)}
fn norm(a:&[f64])->f64{a.iter().map(|x|x.abs()).fold(0.,f64::max)}
fn matrix_norm(a:&[Vec<f64>])->f64{a.iter().map(|r|sum(&r.iter().map(|x|x.abs()).collect::<Vec<_>>())).fold(0.,f64::max)}
fn node(i:usize,n:usize)->f64{if i==0{-1.}else if i==n{1.}else if 2*i==n{0.}else if 3*i==n{-0.5}else if 3*i==2*n{0.5}else{(std::f64::consts::PI*(2.*i as f64-n as f64)/(2.*n as f64)).sin()}}
fn diff(i:usize,j:usize,n:usize)->f64{2.*(std::f64::consts::PI*(i+j).min(2*n-i-j)as f64/(2.*n as f64)).sin()*(std::f64::consts::PI*(i as f64-j as f64)/(2.*n as f64)).sin()}
fn weight(i:usize,n:usize)->f64{(if i%2==0{1.}else{-1.})*(if i==0||i==n{0.5}else{1.})}
#[derive(Debug,Clone)]pub struct Grid{pub nodes:Vec<f64>,pub d:Vec<Vec<f64>>,pub d2:Vec<Vec<f64>>}
pub fn chebyshev_lobatto(n:usize)->R<Grid>{integer(n,2,64)?;let nodes=(0..=n).map(|i|node(i,n)).collect();let mut d:Vec<Vec<f64>>=(0..=n).map(|i|(0..=n).map(|j|if i==j{0.}else{weight(j,n)/(weight(i,n)*diff(i,j,n))}).collect()).collect();for i in 0..=n{d[i][i]=-sum(&d[i]);}let mut d2:Vec<Vec<f64>>=(0..=n).map(|i|(0..=n).map(|j|if i==j{0.}else{2.*d[i][j]*(d[i][i]-1./diff(i,j,n))}).collect()).collect();for i in 0..=n{d2[i][i]=-sum(&d2[i]);}Ok(Grid{nodes,d,d2})}
fn derivative(a:&[Vec<f64>],v:&[f64])->Vec<f64>{a.iter().enumerate().map(|(i,r)|{let mut t=vec![];for(j,&x)in v.iter().enumerate(){if i!=j{for &q in &two(x,-v[i]){t.extend_from_slice(&prod(r[j],q));}}}sum(&t)}).collect()}
#[derive(Debug,Clone)]pub struct Differentiation{pub nodes:Vec<f64>,pub derivative:Vec<f64>}
pub fn chebyshev_differentiate(samples:&[f64],order:usize)->R<Differentiation>{let n=values(samples)?;integer(order,1,2)?;let g=chebyshev_lobatto(n)?;Ok(Differentiation{derivative:derivative(if order==1{&g.d}else{&g.d2},samples),nodes:g.nodes})}
#[derive(Debug,Clone)]pub enum Numerical<T>{Resolved(T),Unresolved(String)}
fn failure<T>(reason:&str)->R<Numerical<T>>{Ok(Numerical::Unresolved(reason.into()))}
fn scaled_solve(f:&Lu,b:&[f64])->Vec<f64>{let n=b.len();let mut y=vec![];for i in 0..n{y.push(dot(&f.l[i][..i],&y,b[f.permutation[i]],-1.));}let mut x=vec![0.;n];for i in (0..n).rev(){x[i]=dot(&f.u[i][i+1..],&x[i+1..],y[i],-1.)/f.u[i][i];}x}
fn condition(a:&[Vec<f64>],f:&Lu)->f64{let n=a.len();let cols:Vec<_>=(0..n).map(|j|scaled_solve(f,&(0..n).map(|i|if i==j{1.}else{0.}).collect::<Vec<_>>())).collect();let rows:Vec<Vec<_>>=(0..n).map(|i|cols.iter().map(|c|c[i]).collect()).collect();matrix_norm(&a.iter().map(|r|r.iter().map(|x|x/f.scale).collect()).collect::<Vec<_>>())*matrix_norm(&rows)}
fn affine(nodes:&[f64],left:f64,right:f64)->(Vec<f64>,f64){let delta=two(right,-left);let mid=two(left,right);let mass=norm(&delta);let mut error=0f64;let mut lift=vec![];for &x in nodes{let mut t=vec![];for &v in &mid{t.extend_from_slice(&prod(0.5,v))}for &v in &delta{t.extend_from_slice(&prod(0.5*x,v))}let g=if x== -1.{left}else if x==1.{right}else{sum(&t)};lift.push(g);if mass>0.{let mut q=vec![g];q.extend(t.iter().map(|v|-v));error=error.max(sum(&q).abs()/mass)}}(lift,error)}
fn k_product(k:f64,x:f64)->Vec<f64>{let mut t=vec![];for &v in &prod(k,k){t.extend_from_slice(&prod(v,x));}t}
#[derive(Debug,Clone)]pub struct Bvp{pub nodes:Vec<f64>,pub values:Vec<f64>,pub boundary_layer_nodes:Option<usize>,pub boundary_layer_warning:bool,pub affine_lift:Vec<f64>,pub correction:Vec<f64>,pub residual:Vec<f64>,pub residual_infinity:f64,pub backward_residual:f64,pub equation_residual:f64,pub condition_estimate:f64,pub condition_indicator:f64,pub boundary_lift_visibility:f64,pub correction_visibility:f64,pub parent_backward_error:f64,pub parent_factor_residual:f64,pub parent_growth_factor:f64}
pub fn chebyshev_dirichlet_bvp(f:&[f64],left:f64,right:f64,kappa:f64)->R<Numerical<Bvp>>{
 let nmax=values(f)?;amplitude(left)?;amplitude(right)?;parameter(kappa)?;let g=chebyshev_lobatto(nmax)?;let n=nmax-1;let ks=prod(kappa,kappa);let scale=norm(f).max(left.abs()).max(right.abs());let scale=if scale==0.{1.}else{scale};let(lift,lv)=affine(&g.nodes,left,right);if lv>1e-6{return failure("boundary lift reconstruction unresolved")}
 let a:Vec<Vec<f64>>=(0..n).map(|i|(0..n).map(|j|if i==j{sum(&[-g.d2[i+1][j+1],ks[0],ks[1]])}else{-g.d2[i+1][j+1]}).collect()).collect();
 let rhs:Vec<_>=(1..nmax).map(|i|{let mut q=vec![f[i]];q.extend(k_product(kappa,lift[i]).iter().map(|x|-x));sum(&q)/scale}).collect();
 let solved=match solve_pivoted_lu(&a,&rhs,None){Ok(r)=>r,Err(e)=>return Ok(Numerical::Unresolved(format!("pivoted LU: {}",e)))};
 let cond=condition(&a,&solved.factor);let indicator=64.*n as f64*EPS*cond;if !(indicator<=1e-3){return failure("conditioning unresolved")}
 let mut correction=vec![0.];correction.extend(solved.diagnostics.coefficients.iter().map(|v|v*scale));correction.push(0.);let mut u:Vec<_>=lift.iter().zip(&correction).map(|(&g,&c)|sum(&[g,c])).collect();u[0]=left;u[nmax]=right;let cn=norm(&correction);let vis=if cn==0.{0.}else{u.iter().zip(&lift).zip(&correction).map(|((&v,&g),&c)|sum(&[v,-g,-c]).abs()/cn).fold(0.,f64::max)};if vis>1e-6{return failure("solution reconstruction unresolved")}
 let second=derivative(&g.d2,&u);let res:Vec<_>=(1..nmax).map(|i|{let mut q=vec![f[i],second[i]];q.extend(k_product(kappa,u[i]).iter().map(|v|-v));sum(&q)}).collect();let ri=norm(&res);let backscale=matrix_norm(&g.d2)*norm(&u)+kappa*kappa*norm(&u)+norm(&f[1..nmax]);let cs=norm(&f[1..nmax]).max((1.+kappa*kappa)*norm(&u));let back=if backscale==0.{0.}else{ri/backscale};let eq=if cs==0.{0.}else{ri/cs};if !(back<=64.*(nmax+1)as f64*EPS&&eq<=1e-7){return failure("collocation residual unresolved")}
 let layer=if kappa==0.{None}else{Some(g.nodes[1..nmax].iter().filter(|&&x|1.+x<=1./kappa).count())};let warning=kappa>1.&&layer.unwrap_or(0)<4;
 Ok(Numerical::Resolved(Bvp{nodes:g.nodes,values:u,boundary_layer_nodes:layer,boundary_layer_warning:warning,affine_lift:lift,correction,residual:res,residual_infinity:ri,backward_residual:back,equation_residual:eq,condition_estimate:cond,condition_indicator:indicator,boundary_lift_visibility:lv,correction_visibility:vis,parent_backward_error:solved.diagnostics.backward_error.unwrap_or(f64::NAN),parent_factor_residual:solved.factor.factor_residual,parent_growth_factor:solved.factor.growth_factor}))
}
pub fn dirichlet_green(x:f64,s:f64,k:f64)->R<f64>{real(x,-1.,1.)?;real(s,-1.,1.)?;parameter(k)?;let a=x.min(s)+1.;let b=1.-x.max(s);if a==0.||b==0.{return Ok(0.)}if k==0.{return Ok(0.5*a*b)}Ok(0.5*(-k*(x-s).abs()).exp()*(-(-2.*k*a).exp_m1())*(-(-2.*k*b).exp_m1())/(k*(-(-4.*k).exp_m1())))}
fn sinh_ratio(a:f64,k:f64)->f64{if a==0.{0.}else if a==2.{1.}else{(k*(a-2.)).exp()*(-(-2.*k*a).exp_m1())/(-(-4.*k).exp_m1())}}
fn sinhc(x:f64)->f64{let a=x.abs();if a<1e-4{let q=a*a;1.+q/6.+q*q/120.}else{a.sinh()/a}}
pub fn dirichlet_homogeneous_lift(x:f64,left:f64,right:f64,k:f64)->R<f64>{real(x,-1.,1.)?;amplitude(left)?;amplitude(right)?;parameter(k)?;if x== -1.{return Ok(left)}if x==1.{return Ok(right)}
 let er=if k==0.{1.}else{(k*x).cosh()/k.cosh()};let of=if k==0.{1.}else{sinhc(k*x)/sinhc(k)};let(mut even,mut odd)=(vec![],vec![]);for &v in &two(left,right){even.extend_from_slice(&prod(0.5*er,v))}for &v in &two(right,-left){for &w in &prod(v,x){odd.extend_from_slice(&prod(0.5*of,w))}}let e=sum(&even);let o=sum(&odd);even.extend(odd);let mut v=sum(&even);let mut mass=e.abs()+o.abs();if k!=0.{let a=prod(left,sinh_ratio(1.-x,k));let b=prod(right,sinh_ratio(1.+x,k));let m=sum(&a).abs()+sum(&b).abs();if m<mass{v=sum(&[a[0],a[1],b[0],b[1]]);mass=m}if mass>0.&&v.abs()<=64000.*(1.+k)*EPS*mass{return Err("homogeneous lift cancellation unresolved")}}Ok(v)
}
#[derive(Debug,Clone)]pub struct GreenJump{pub left_derivative:f64,pub right_derivative:f64,pub jump:f64}
pub fn green_derivative_jump(s:f64,k:f64)->R<GreenJump>{real(s,-1.,1.)?;if s== -1.||s==1.{return Err("source must be interior")}parameter(k)?;let(a,b)=(s+1.,1.-s);if k==0.{return Ok(GreenJump{left_derivative:b/2.,right_derivative:-a/2.,jump:-1.})}let d=-(-4.*k).exp_m1();let l=0.5*(1.+(-2.*k*a).exp())*(-(-2.*k*b).exp_m1())/d;let r=-0.5*(-(-2.*k*a).exp_m1())*(1.+(-2.*k*b).exp())/d;Ok(GreenJump{left_derivative:l,right_derivative:r,jump:r-l})}

#[cfg(test)]mod cheb_tests{
 use super::*;
 fn vec(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 fn mat(s:&str)->Vec<Vec<f64>>{s.split(';').map(vec).collect()}
 fn at(s:&str)->f64{s.parse().unwrap()}
 fn near(x:f64,y:f64,s:f64,t:f64){assert!(x.is_finite()&&(x/s-y/s).abs()<=t*(y/s).abs().max(1.),"{} vs {}",x,y)}
 fn relative(x:f64,y:f64){if y==0.{assert_eq!(x,0.)}else{assert!((x-y).abs()<=(8.*f64::from_bits(1)).max(2e-11*y.abs()),"{} vs {}",x,y)}}
 fn cmp(a:&[f64],b:&[f64],s:f64,t:f64){assert_eq!(a.len(),b.len());for (&x,&y) in a.iter().zip(b){near(x,y,s,t)}}
 fn scale(a:&[f64])->f64{let s=norm(a);if s==0.{1.}else{s}}
 fn get<T>(r:Numerical<T>)->T{match r{Numerical::Resolved(x)=>x,Numerical::Unresolved(q)=>panic!("{}",q)}}
 #[test]
 fn independent_fixtures(){
 let files=[
include_str!("../tests/fixtures/chebyshev-green-1.tsv"),
include_str!("../tests/fixtures/chebyshev-green-2.tsv"),
include_str!("../tests/fixtures/chebyshev-green-3.tsv"),
include_str!("../tests/fixtures/chebyshev-green-4.tsv"),
include_str!("../tests/fixtures/chebyshev-green-5.tsv"),
include_str!("../tests/fixtures/chebyshev-green-6.tsv"),
include_str!("../tests/fixtures/chebyshev-green-7.tsv"),
include_str!("../tests/fixtures/chebyshev-green-8.tsv"),
include_str!("../tests/fixtures/chebyshev-green-9.tsv"),
include_str!("../tests/fixtures/chebyshev-green-10.tsv"),
include_str!("../tests/fixtures/chebyshev-green-11.tsv"),
include_str!("../tests/fixtures/chebyshev-green-12.tsv"),
include_str!("../tests/fixtures/chebyshev-green-13.tsv"),
include_str!("../tests/fixtures/chebyshev-green-14.tsv"),
include_str!("../tests/fixtures/chebyshev-green-15.tsv"),
include_str!("../tests/fixtures/chebyshev-green-16.tsv"),
 ];let mut count=0;
 for l in files.iter().flat_map(|s|s.lines()).filter(|l|!l.starts_with('#')){let z:Vec<_>=l.split('\t').collect();let a=&z[1..];count+=1;match z[0]{
 "M"=>{let g=chebyshev_lobatto(a[0].parse().unwrap()).unwrap();cmp(&g.nodes,&vec(a[1]),1.,2e-15);for (m,s) in [(&g.d,a[2]),(&g.d2,a[3])].iter(){for(r,q)in m.iter().zip(mat(s)){cmp(r,&q,1.,2e-11)}}}
 "D"=>{let r=chebyshev_differentiate(&vec(a[2]),a[1].parse().unwrap()).unwrap();let q=vec(a[3]);cmp(&r.derivative,&q,scale(&q),2e-9);}
 "B"=>{let n=a[0].parse::<usize>().unwrap();let k=at(a[1]);let l=at(a[2]);let z=at(a[3]);let r=get(chebyshev_dirichlet_bvp(&vec(a[4]),l,z,k).unwrap());let q=vec(a[5]);cmp(&r.values,&q,scale(&q),2e-9);assert_eq!((r.values[0],r.values[n]),(l,z));assert!(r.condition_estimate>=1.-1e-12&&r.condition_indicator<=1e-3&&r.backward_residual<=64.*(n+1)as f64*EPS&&r.equation_residual<=1e-7&&r.correction_visibility<=1e-6&&r.boundary_lift_visibility<=1e-6&&r.parent_backward_error<=64.*(n-1)as f64*EPS);let layer=if k==0.{None}else{Some(r.nodes[1..n].iter().filter(|&&x|1.+x<=1./k).count())};assert_eq!(r.boundary_layer_nodes,layer);assert_eq!(r.boundary_layer_warning,k>1.&&layer.unwrap_or(0)<4);}
 "G"=>relative(dirichlet_green(at(a[0]),at(a[1]),at(a[2])).unwrap(),at(a[3])),
 "J"=>{let r=green_derivative_jump(at(a[0]),at(a[1])).unwrap();let q=vec(a[2]);relative(r.left_derivative,q[0]);relative(r.right_derivative,q[1]);near(r.jump,-1.,1.,2e-15)}
 "L"=>relative(dirichlet_homogeneous_lift(at(a[0]),at(a[1]),at(a[2]),at(a[3])).unwrap(),at(a[4])),
 _=>panic!("fixture type")
 }}assert_eq!(count,282);}
 #[test]
 fn guards_and_coarse_resolution(){
 let r=get(chebyshev_dirichlet_bvp(&[0.,0.,0.],1.,1.,64.).unwrap());assert!(r.boundary_layer_warning&&r.equation_residual<1e-12&&r.values[1]>1e-4);relative(dirichlet_homogeneous_lift(0.,1.,1.,64.).unwrap(),3.207621781097276e-28);
 let a=get(chebyshev_dirichlet_bvp(&vec![0.;65],1.,1.,64.).unwrap());assert!((a.values[32]-dirichlet_homogeneous_lift(0.,1.,1.,64.).unwrap()).abs()<1e-10);
 cmp(&chebyshev_differentiate(&[1e16,1e16+2.,1e16+4.],1).unwrap().derivative,&[2.,2.,2.],1.,1e-14);cmp(&chebyshev_differentiate(&[1e16,1e16+2.,1e16+4.],2).unwrap().derivative,&[0.,0.,0.],1.,1e-14);
 relative(dirichlet_homogeneous_lift(1e-20,-1e100,1e100,1.).unwrap(),8.509181282393215e79);relative(dirichlet_homogeneous_lift(1e-300,-1e100,1e100,2f64.powi(-200)).unwrap(),1e-200);relative(dirichlet_homogeneous_lift(-1.+EPS,0.,1.,64.).unwrap(),7.31065873834045e-70);
 assert!(dirichlet_homogeneous_lift(0.8071355071014369,1e100,-1.3538931752919413e55,64.).is_err());
 assert!(matches!(chebyshev_dirichlet_bvp(&[0.,1.,0.],1e100,1e100,0.).unwrap(),Numerical::Unresolved(_)));assert!(matches!(chebyshev_dirichlet_bvp(&[0.;5],1e16,1e16+2.,0.).unwrap(),Numerical::Unresolved(_)));assert_eq!(get(chebyshev_dirichlet_bvp(&[0.;3],-1e100,1e100,0.).unwrap()).values,[-1e100,0.,1e100]);
 assert!(chebyshev_lobatto(1).is_err());assert!(chebyshev_lobatto(65).is_err());assert!(chebyshev_differentiate(&[1.,2.,3.],3).is_err());assert!(chebyshev_dirichlet_bvp(&[0.;3],0.,0.,65.).is_err());assert!(chebyshev_dirichlet_bvp(&[0.,1e-101,0.],0.,0.,0.).is_err());assert!(dirichlet_green(1.0001,0.,1.).is_err());assert!(dirichlet_green(0.,0.,2f64.powi(-201)).is_err());assert!(green_derivative_jump(1.,1.).is_err());assert!(dirichlet_homogeneous_lift(0.,f64::INFINITY,0.,1.).is_err());
 }
}
