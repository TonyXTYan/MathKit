// Explicit #115 topology validator reuse; real iterative reference.
#[path="csr_spectral.rs"] mod csr_spectral;
use self::csr_spectral::{Csr,canonical_csr};
type Checked<T>=Result<T,&'static str>;
const MIN:f64=1e-100;const MAX:f64=1e100;const NORMAL:f64=f64::MIN_POSITIVE;const EPS:f64=f64::EPSILON;
#[derive(Clone,Debug)]pub struct RealCsr{pub rows:usize,pub cols:usize,pub row_ptr:Vec<usize>,pub columns:Vec<usize>,pub values:Vec<f64>}
fn real(x:f64)->Checked<f64>{if !x.is_finite()||x.abs()>MAX||(x!=0.&&x.abs()<MIN){Err("Bounded real required")}else{Ok(if x==0.{0.}else{x})}}
fn count(x:usize,l:usize,h:usize)->Checked<usize>{if x>=l&&x<=h{Ok(x)}else{Err("Bounded integer required")}}
fn vector(x:&[f64],n:usize)->Checked<Vec<f64>>{if x.len()!=n{return Err("Invalid vector shape");}x.iter().map(|&v|real(v)).collect()}
pub fn canonical_real_csr(a:&RealCsr)->Checked<RealCsr>{count(a.values.len(),0,4096)?;let values:Vec<_>=a.values.iter().map(|&v|real(v)).collect::<Checked<_>>()?;
 if values.iter().any(|&v|v==0.){return Err("Explicit zero CSR entry");}let p=canonical_csr(&Csr{rows:a.rows,cols:a.cols,row_ptr:a.row_ptr.clone(),columns:a.columns.clone(),values:vec![1;values.len()]})?;
 Ok(RealCsr{rows:p.rows,cols:p.cols,row_ptr:p.row_ptr,columns:p.columns,values})}
fn total(xs:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0_f64,0_f64);for x in xs{let t=s+x;c+=if s.abs()>=x.abs(){(s-t)+x}else{(x-t)+s};s=t;}s+c}
fn pair(a:f64,b:f64)->Checked<(f64,f64)>{if a==0.||b==0.{return Ok((0.,0.));}let p=a*b;if !p.is_finite()||p.abs()<2_f64.powi(-900){return Err("Unresolved product expansion");}Ok((p,a.mul_add(b,-p)))}
fn acc(base:f64,pairs:impl IntoIterator<Item=(f64,f64)>)->Checked<f64>{let mut partials:Vec<f64>=Vec::new();let mut add=|mut v:f64|{
 let mut j=0;for k in 0..partials.len(){let mut y=partials[k];if v.abs()<y.abs(){std::mem::swap(&mut v,&mut y);}let h=v+y;let l=y-(h-v);if l!=0.{partials[j]=l;j+=1;}v=h;}partials.truncate(j);partials.push(v);
 };add(base);for(a,b)in pairs{let(p,e)=pair(a,b)?;add(p);add(e);}let v=total(partials);if !v.is_finite(){Err("Unresolved accumulation")}else{Ok(if v==0.{0.}else{v})}}
fn norm(x:&[f64])->f64{x.iter().fold(0_f64,|a,&b|a.hypot(b))}
fn maxabs(x:&[f64])->f64{x.iter().fold(0_f64,|a,&b|a.max(b.abs()))}
fn dot(x:&[f64],y:&[f64])->Checked<f64>{acc(0.,x.iter().copied().zip(y.iter().copied()))}
fn row(m:&RealCsr,i:usize,x:&[f64],base:f64,sign:f64,off:bool)->Checked<f64>{acc(base,(m.row_ptr[i]..m.row_ptr[i+1]).filter(|&k|!off||m.columns[k]!=i).map(|k|(sign*m.values[k],x[m.columns[k]])))}
fn matvec(m:&RealCsr,x:&[f64])->Checked<Vec<f64>>{(0..m.rows).map(|i|row(m,i,x,0.,1.,false)).collect()}
fn residual(m:&RealCsr,b:&[f64],x:&[f64])->Checked<Vec<f64>>{b.iter().enumerate().map(|(i,&v)|row(m,i,x,v,-1.,false)).collect()}
pub fn csr_matvec_real(a:&RealCsr,x:&[f64])->Checked<Vec<f64>>{let m=canonical_real_csr(a)?;matvec(&m,&vector(x,m.cols)?)}
fn scale(x:&[f64])->f64{let a=maxabs(x);if a==0.{1.}else{2_f64.powi(a.log2().floor() as i32)}}
fn checked(x:f64,cap:f64)->Checked<f64>{if !x.is_finite()||x.abs()>cap||(x!=0.&&x.abs()<NORMAL){Err("Unresolved iterate")}else{Ok(x)}}
fn divided(a:f64,b:f64)->Checked<f64>{if b==0.{return Err("Singular division");}let x=a/b;if a!=0.&&x==0.{return Err("Underflow");}checked(x,MAX)}
struct Prep{m:RealCsr,b:Vec<f64>,a:RealCsr,bn:Vec<f64>,bs:f64,factor:f64,diag:Vec<f64>,anorm:f64,bnorm:f64,bnorm_n:f64,bmax:f64,tolerance:f64}
fn prepare(a:&RealCsr,rhs:&[f64],tolerance:f64,max_iterations:usize,diagonal:bool)->Checked<Prep>{
 let m=canonical_real_csr(a)?;if m.rows!=m.cols{return Err("Expected square CSR");}let b=vector(rhs,m.cols)?;count(max_iterations,0,256)?;if !tolerance.is_finite()||!(1e-12..=1.).contains(&tolerance){return Err("Tolerance must be in [1e-12,1]");}
 let a_scale=scale(&m.values);let bs=scale(&b);let mut a=m.clone();a.values.iter_mut().for_each(|v|*v/=a_scale);let bn:Vec<_>=b.iter().map(|v|v/bs).collect();let mut diag=vec![0.;m.rows];let mut anorm=0_f64;
 for i in 0..m.rows{let mut s=0.;for k in m.row_ptr[i]..m.row_ptr[i+1]{s+=m.values[k].abs();if m.columns[k]==i{diag[i]=a.values[k]}}anorm=anorm.max(s);}
 if diagonal&&diag.iter().any(|v|v.abs()<1e-12){return Err("Unresolved diagonal preconditioner/stationary pivot");}
 let bnorm=norm(&b);let bnorm_n=norm(&bn);let bmax=maxabs(&b);Ok(Prep{m,b,a,bn,bs,factor:bs/a_scale,diag,anorm,bnorm,bnorm_n,bmax,tolerance})
}
#[derive(Debug)]pub struct Trace{pub residual:f64,pub relative_residual:f64,pub backward_error:f64,pub estimated_relative_residual:Option<f64>,pub cycle:usize,pub inner:usize}
#[derive(Debug)]pub struct Arnoldi{pub basis:Vec<Vec<f64>>,pub preconditioned_basis:Vec<Vec<f64>>,pub hessenberg:Vec<Vec<f64>>}
#[derive(Debug)]pub struct IterativeResult{pub status:&'static str,pub iterations:usize,pub restarts:usize,pub solution:Vec<f64>,pub residual_vector:Vec<f64>,pub matvecs:usize,pub trace:Vec<Trace>,pub arnoldi:Option<Arnoldi>}
struct State{x:Vec<f64>,z:Vec<f64>,r:Vec<f64>,matvecs:usize,trace:Vec<Trace>}
impl State{
 fn new(p:&Prep)->Self{let x=vec![0.;p.m.cols];let first=if p.bnorm==0.{0.}else{1.};Self{x:x.clone(),z:x,r:p.b.clone(),matvecs:0,trace:vec![Trace{residual:p.bnorm,relative_residual:first,backward_error:first,estimated_relative_residual:Some(first),cycle:0,inner:0}]}}
 fn commit(&mut self,p:&Prep,candidate:Vec<f64>,estimated:Option<f64>,cycle:usize,inner:usize)->Checked<bool>{
  let nx:Vec<_>=candidate.iter().map(|&v|{checked(v,MAX)?;let w=v*p.factor;if v!=0.&&w==0.{return Err("Underflow physical iterate");}checked(w,1e200)}).collect::<Checked<_>>()?;
  self.matvecs+=1;let nr=residual(&p.m,&p.b,&nx)?;let rn=norm(&nr);let relative=rn/p.bnorm;let den=p.anorm*maxabs(&nx)+p.bmax;let backward=if den==0.{0.}else{maxabs(&nr)/den};
  if !relative.is_finite()||!backward.is_finite(){return Err("Unresolved residual");}self.x=nx;self.z=candidate;self.r=nr;self.trace.push(Trace{residual:rn,relative_residual:relative,backward_error:backward,estimated_relative_residual:estimated,cycle,inner});Ok(relative<=p.tolerance*(1.-64.*EPS))
 }
 fn done(self,status:&'static str,iterations:usize,restarts:usize,arnoldi:Option<Arnoldi>)->IterativeResult{IterativeResult{status,iterations,restarts,solution:self.x,residual_vector:self.r,matvecs:self.matvecs,trace:self.trace,arnoldi}}
}
fn normalized_residual(s:&State,p:&Prep)->Checked<Vec<f64>>{s.r.iter().map(|&v|{let y=v/p.bs;if v!=0.&&y==0.{return Err("Underflow residual scaling");}checked(y,MAX)}).collect()}
fn triangular(r:&[Vec<f64>],g:&[f64],j:usize)->Checked<Option<Vec<f64>>>{let mut y=vec![0.;j+1];for i in (0..=j).rev(){let scale=(i..=j).fold(0_f64,|a,k|a.max(r[k][i].abs()));if !(r[i][i].abs()>64.*EPS*scale){return Ok(None);}y[i]=divided(acc(g[i],(i+1..=j).map(|k|(-r[k][i],y[k])))?,r[i][i])?;}Ok(Some(y))}
#[derive(Clone,Copy,Debug,PartialEq)]pub enum Preconditioner{None,Diagonal}
#[derive(Clone,Copy,Debug,PartialEq)]pub enum Stationary{Jacobi,GaussSeidel}
pub fn csr_gmres(a:&RealCsr,rhs:&[f64],restart:usize,max_iterations:usize,tolerance:f64,preconditioner:Preconditioner)->Checked<IterativeResult>{
 let p=prepare(a,rhs,tolerance,max_iterations,preconditioner==Preconditioner::Diagonal)?;let n=p.m.rows;let restart=count(restart,1,32)?.min(n);
 let mut s=State::new(&p);let(mut iterations,mut restarts)=(0,0);let mut arnoldi=None;if p.bnorm==0.||tolerance==1.{return Ok(s.done("converged",0,0,None));}
 let status=(||->Checked<&'static str>{
  while iterations<max_iterations{
   let r=normalized_residual(&s,&p)?;let beta=norm(&r);if !(beta>0.){return Ok("breakdown");}
   let base=s.z.clone();let mut upper:Vec<Vec<f64>>=Vec::new();let(mut cs,mut sn,mut g)=(Vec::new(),Vec::new(),vec![beta]);let cycle=restarts+1;
   arnoldi=Some(Arnoldi{basis:vec![r.iter().map(|v|v/beta).collect()],preconditioned_basis:Vec::new(),hessenberg:Vec::new()});let ar=arnoldi.as_mut().unwrap();
   for j in 0..restart{if iterations>=max_iterations{break;}iterations+=1;
    let z:Vec<f64>=ar.basis[j].iter().enumerate().map(|(i,&v)|if preconditioner==Preconditioner::Diagonal{divided(v,p.diag[i])}else{Ok(v)}).collect::<Checked<_>>()?;
    s.matvecs+=1;let mut w=matvec(&p.a,&z)?;let w0=norm(&w);let mut h=vec![0.;j+2];
    for _ in 0..2{for i in 0..=j{let d=dot(&ar.basis[i],&w)?;h[i]=acc(h[i],std::iter::once((1.,d)))?;w=w.iter().zip(&ar.basis[i]).map(|(&v,&q)|acc(v,std::iter::once((-d,q)))).collect::<Checked<_>>()?;}}
    h[j+1]=norm(&w);ar.preconditioned_basis.push(z);ar.hessenberg.push(h.clone());let happy=h[j+1]<=64.*EPS*n as f64*w0;if !happy{ar.basis.push(w.iter().map(|v|v/h[j+1]).collect());}
    let mut col=h;
    for i in 0..j{let(u,v)=(col[i],col[i+1]);col[i]=acc(0.,[(cs[i],u),(sn[i],v)].iter().copied())?;col[i+1]=acc(0.,[(-sn[i],u),(cs[i],v)].iter().copied())?;}
    let rho=col[j].hypot(col[j+1]);if !(rho>64.*EPS*w0){return Ok("breakdown");}let c=col[j]/rho;let ss=col[j+1]/rho;cs.push(c);sn.push(ss);col[j]=rho;col[j+1]=0.;upper.push(col);
    let old=g[j];g[j]=acc(0.,std::iter::once((c,old)))?;g.push(acc(0.,std::iter::once((-ss,old)))?);
    let y=match triangular(&upper,&g,j)?{Some(y)=>y,None=>return Ok("breakdown")};
    let candidate=base.iter().enumerate().map(|(k,&v)|acc(v,y.iter().enumerate().map(|(i,&a)|(a,ar.preconditioned_basis[i][k])))).collect::<Checked<_>>()?;
    if s.commit(&p,candidate,Some(g[j+1].abs()/p.bnorm_n),cycle,j+1)?{return Ok("converged");}if happy{return Ok("breakdown");}
   }
   if iterations<max_iterations{restarts+=1;}
  }
  Ok("iterationLimit")
 })().unwrap_or("numericalBreakdown");
 Ok(s.done(status,iterations,restarts,arnoldi))
}
pub fn csr_stationary(a:&RealCsr,rhs:&[f64],method:Stationary,max_iterations:usize,tolerance:f64)->Checked<IterativeResult>{
 let p=prepare(a,rhs,tolerance,max_iterations,true)?;let mut s=State::new(&p);let mut iterations=0;if p.bnorm==0.||tolerance==1.{return Ok(s.done("converged",0,0,None));}
 let status=(||->Checked<&'static str>{while iterations<max_iterations{iterations+=1;let mut next=s.z.clone();
 for i in 0..next.len(){let v=row(&p.a,i,if method==Stationary::Jacobi{&s.z}else{&next},p.bn[i],-1.,true)?;next[i]=divided(v,p.diag[i])?;}
 if s.commit(&p,next,None,1,iterations)?{return Ok("converged");}}Ok("iterationLimit")})().unwrap_or("numericalBreakdown");
 Ok(s.done(status,iterations,0,None))
}
#[cfg(test)]mod tests{use super::*;
fn v(s:&str)->Vec<f64>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
fn vi(s:&str)->Vec<usize>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
fn csr(a:&[&[f64]])->RealCsr{let mut row_ptr=vec![0];let mut columns=Vec::new();let mut values=Vec::new();for row in a{for(j,&x)in row.iter().enumerate(){if x!=0.{columns.push(j);values.push(x);}}row_ptr.push(values.len());}RealCsr{rows:a.len(),cols:a[0].len(),row_ptr,columns,values}}
#[test]fn fixture(){for line in include_str!("../tests/fixtures-csr-iterative.txt").lines(){let f:Vec<_>=line.split('|').collect();let n=f[1].parse::<usize>().unwrap();let m=RealCsr{rows:n,cols:n,row_ptr:vi(f[2]),columns:vi(f[3]),values:v(f[4])};let b=v(f[5]);let restart=f[6].parse().unwrap();let mi=f[7].parse().unwrap();let tol=f[8].parse::<f64>().unwrap();
 let r=if f[0]=="G"{csr_gmres(&m,&b,restart,mi,tol,if f[9]=="none"{Preconditioner::None}else{Preconditioner::Diagonal}).unwrap()}else{csr_stationary(&m,&b,if f[9]=="jacobi"{Stationary::Jacobi}else{Stationary::GaussSeidel},mi,tol).unwrap()};
 if f[10]=="converged"{assert_eq!(r.status,"converged","{}",line);let x=v(f[11]);let xnorm=norm(&x).max(1e-300);let diff:Vec<_>=r.solution.iter().zip(x).map(|(u,v)|(u-v)/xnorm).collect();assert!(norm(&diff)<2e-6,"{}",line);assert!(r.trace.last().unwrap().relative_residual<=tol);assert_eq!(r.matvecs,if f[0]=="G"{2*r.iterations}else{r.iterations});assert_eq!(r.trace.len(),r.iterations+1);}
 else{assert_ne!(r.status,"converged","{}",line);}
 assert!((norm(&r.residual_vector)-r.trace.last().unwrap().residual).abs()<=2e-15*r.trace.last().unwrap().residual.max(1e-290));
 if let Some(ar)=r.arnoldi{assert_eq!(ar.preconditioned_basis.len(),ar.hessenberg.len());let sc=scale(&m.values);
 for(j,h)in ar.hessenberg.iter().enumerate(){let av:Vec<f64>=(0..n).map(|i|(m.row_ptr[i]..m.row_ptr[i+1]).map(|k|m.values[k]/sc*ar.preconditioned_basis[j][m.columns[k]]).sum()).collect();let rec:Vec<f64>=(0..n).map(|k|h.iter().zip(&ar.basis).map(|(h,v)|h*v[k]).sum()).collect();let diff:Vec<_>=av.iter().zip(rec).map(|(x,y)|x-y).collect();assert!(norm(&diff)<=2e-10*norm(&av).max(1e-200),"{}",line);}
 for(i,v)in ar.basis.iter().enumerate(){for(j,u)in ar.basis[..=i].iter().enumerate(){let z:f64=v.iter().zip(u).map(|(a,b)|a*b).sum();assert!((z-if i==j{1.}else{0.}).abs()<1e-9,"{}",line);}}
 }
}}
#[test]fn adverse(){let m=csr(&[&[1e100,1.,-1e100],&[0.,0.25,0.]]);assert_eq!(csr_matvec_real(&m,&[1.,1.,1.]).unwrap(),[1.,0.25]);
 let a=csr(&[&[3.]]);let r=csr_gmres(&a,&[1.],1,4,1e-12,Preconditioner::None).unwrap();assert_eq!(r.status,"converged");assert_eq!(r.residual_vector,[2_f64.powi(-54)]);
 let z=csr(&[&[0.,0.],&[0.,0.]]);assert_eq!(csr_gmres(&z,&[0.,0.],2,20,1e-8,Preconditioner::None).unwrap().status,"converged");assert_eq!(csr_gmres(&z,&[1.,0.],2,20,1e-8,Preconditioner::None).unwrap().status,"breakdown");
 let s=csr(&[&[1.,1.],&[1.,1.]]);assert_eq!(csr_gmres(&s,&[2.,2.],2,20,1e-12,Preconditioner::None).unwrap().status,"converged");assert_ne!(csr_gmres(&s,&[1.,2.],2,20,1e-12,Preconditioner::None).unwrap().status,"converged");
 let d=csr(&[&[-3.,0.],&[0.,2.]]);assert_eq!(csr_gmres(&d,&[1.,2.],2,20,1e-12,Preconditioner::Diagonal).unwrap().status,"converged");assert_eq!(csr_gmres(&d,&[1.,2.],2,0,1e-12,Preconditioner::None).unwrap().status,"iterationLimit");
 let nd=csr(&[&[0.,1.],&[1.,0.]]);assert!(csr_gmres(&nd,&[1.,2.],2,20,1e-8,Preconditioner::Diagonal).is_err());assert!(csr_stationary(&nd,&[1.,2.],Stationary::Jacobi,20,1e-8).is_err());
 let tiny=csr(&[&[1e-20,1.],&[1.,1.]]);assert!(csr_gmres(&tiny,&[1.,2.],2,20,1e-8,Preconditioner::Diagonal).is_err());
 let mut bad=a.clone();bad.values[0]=0.;assert!(canonical_real_csr(&bad).is_err());assert!(csr_gmres(&a,&[1.],0,1,1e-8,Preconditioner::None).is_err());assert!(csr_gmres(&a,&[1.],1,1,0.,Preconditioner::None).is_err());
}}
