// Bounded numerical GP reference. No hidden jitter, no universal FP enclosure.
type R<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum Kernel{Rbf,Matern12,Matern32,Linear}
#[derive(Clone,Copy)]
struct Model{kind:Kernel,length:f64,variance:f64}
fn real(x:f64,lo:f64,hi:f64)->R<f64>{if x.is_finite()&&lo<=x&&x<=hi{Ok(x)}else{Err("real domain")}}
fn model(kind:Kernel,length:f64,variance:f64)->R<Model>{real(length,1e-6,1e6)?;if kind==Kernel::Linear&&length!=1.{return Err("linear kernel length must be 1")}Ok(Model{kind,length,variance:real(variance,1e-100,1e100)?})}
fn points(a:&[Vec<f64>],kind:Kernel,dim:Option<usize>)->R<usize>{if a.is_empty()||a.len()>32{return Err("point count")}let d=dim.unwrap_or(a[0].len());if d==0||d>4{return Err("coordinate shape")}let lim=if kind==Kernel::Linear{1.}else{1e6};for r in a{if r.len()!=d{return Err("coordinate dimension")}for &x in r{real(x,-lim,lim)?;if kind==Kernel::Linear&&x!=0.&&x.abs()<2f64.powi(-200){return Err("feature magnitude under resolution")}}}Ok(d)}
fn sum(a:&[f64])->f64{let mut e:Vec<f64>=vec![];for &x in a{let mut q=x;let mut out=vec![];for v in e{let t=q+v;let b=t-q;let l=(q-(t-b))+(v-b);if l!=0.{out.push(l)}q=t}if q!=0.{out.push(q)}e=out}e.iter().fold(0.,|s,x|s+x)}
fn dot(a:&[f64],b:&[f64],offset:f64,sign:f64)->f64{let mut t=vec![offset];for (&x,&y) in a.iter().zip(b){let z=sign*y;let p=x*z;t.extend_from_slice(&[p,x.mul_add(z,-p)])}sum(&t)}
fn log_kernel(a:&[f64],b:&[f64],m:Model)->f64{let d=a.iter().zip(b).map(|(&x,&y)|(x-y)/m.length).fold(0f64,|s,v|s.hypot(v));match m.kind{Kernel::Rbf=>-0.5*d*d,Kernel::Matern12=>-d,Kernel::Matern32=>{let r=3f64.sqrt()*d;r.ln_1p()-r},Kernel::Linear=>unreachable!()}}
fn kernel(a:&[f64],b:&[f64],m:Model)->f64{if m.kind==Kernel::Linear{dot(a,b,0.,1.)}else{log_kernel(a,b,m).exp()}}
fn physical(a:&[f64],b:&[f64],m:Model)->f64{if m.kind==Kernel::Linear{return dot(a,b,0.,1.)*m.variance}let l=log_kernel(a,b,m);let v=l.exp();if v>=2f64.powi(-900){v*m.variance}else{(m.variance.ln()+l).exp()}}
fn unresolved_tail(a:&[Vec<f64>],b:&[Vec<f64>],m:Model)->bool{m.kind!=Kernel::Linear&&a.iter().any(|x|b.iter().any(|y|kernel(x,y,m)<2f64.powi(-900)&&physical(x,y,m)>0.))}
fn matrix(a:&[Vec<f64>],b:&[Vec<f64>],m:Model)->Vec<Vec<f64>>{a.iter().map(|x|b.iter().map(|y|kernel(x,y,m)).collect()).collect()}
fn scale(a:&[Vec<f64>],v:f64)->Vec<Vec<f64>>{a.iter().map(|r|r.iter().map(|x|x*v).collect()).collect()}
pub fn covariance_kernel(first:&[Vec<f64>],second:&[Vec<f64>],kind:Kernel,length:f64,variance:f64)->R<Vec<Vec<f64>>>{let m=model(kind,length,variance)?;let d=points(first,kind,None)?;points(second,kind,Some(d))?;Ok(first.iter().map(|x|second.iter().map(|y|physical(x,y,m)).collect()).collect())}
#[derive(Debug,Clone)]
pub enum Numerical<T>{Resolved(T),Unresolved(&'static str)}
struct Factor{l:Vec<Vec<f64>>,min_pivot_relative:f64,reconstruction_residual:f64}
fn chol(a:&[Vec<f64>])->Numerical<Factor>{let n=a.len();let mut l=vec![vec![0.;n];n];let scale=(0..n).map(|i|a[i][i]).fold(0f64,f64::max);let guard=64.*n as f64*EPS;let mut minp=f64::INFINITY;if !(scale>0.){return Numerical::Unresolved("nonpositive or unresolved pivot")}
 for i in 0..n{for j in 0..=i{let s=dot(&l[i][..j],&l[j][..j],a[i][j],-1.);if i==j{if !(s>guard*scale){return Numerical::Unresolved("nonpositive or unresolved pivot")}minp=minp.min(s);l[i][j]=s.sqrt()}else{l[i][j]=s/l[j][j]}}}
 let mut defect=0f64;for i in 0..n{for j in 0..n{defect=defect.max(dot(&l[i],&l[j],a[i][j],-1.).abs()/scale)}}if defect>guard{return Numerical::Unresolved("factor residual unresolved")}
 Numerical::Resolved(Factor{l,min_pivot_relative:minp/scale,reconstruction_residual:defect})
}
fn forward(l:&[Vec<f64>],b:&[f64])->Vec<f64>{let mut x=vec![];for (i,&v) in b.iter().enumerate(){x.push(dot(&l[i][..i],&x,v,-1.)/l[i][i])}x}
fn backward(l:&[Vec<f64>],b:&[f64])->Vec<f64>{let n=b.len();let mut x=vec![0.;n];for i in (0..n).rev(){let v:Vec<_>=l[i+1..].iter().map(|r|r[i]).collect();x[i]=dot(&x[i+1..],&v,b[i],-1.)/l[i][i]}x}
fn norm(x:&[f64])->f64{x.iter().map(|x|x.abs()).fold(0.,f64::max)}
fn matrix_norm(a:&[Vec<f64>])->f64{a.iter().map(|r|sum(&r.iter().map(|v|v.abs()).collect::<Vec<_>>())).fold(0.,f64::max)}
fn inverse_norm(l:&[Vec<f64>])->f64{let n=l.len();let cols:Vec<_>=(0..n).map(|i|backward(l,&forward(l,&(0..n).map(|j|if i==j{1.}else{0.}).collect::<Vec<_>>()))).collect();let rows:Vec<Vec<_>>=(0..n).map(|i|cols.iter().map(|c|c[i]).collect()).collect();matrix_norm(&rows)}
fn residual(a:&[Vec<f64>],x:&[f64],b:&[f64])->f64{let an=matrix_norm(a);let den=an*norm(x)+norm(b);let num=a.iter().zip(b).map(|(r,&v)|dot(r,x,v,-1.).abs()).fold(0.,f64::max);if den==0.{0.}else{num/den}}
fn scaled(a:&[f64],n:usize,s:f64)->R<Vec<f64>>{if a.len()!=n{return Err("vector shape")}let mut q=vec![];for &x in a{real(x,-f64::MAX,f64::MAX)?;let v=real(x/s,-1e6,1e6)?;if x!=0.&&v.abs()<2f64.powi(-200){return Err("scaled vector magnitude under resolution")}q.push(v)}Ok(q)}
#[derive(Debug,Clone)]
pub struct Conditioning{pub mean:Vec<f64>,pub latent_covariance:Vec<Vec<f64>>,pub latent_variance:Vec<f64>,pub observation_variance:Vec<f64>,pub log_marginal_likelihood:f64,pub min_pivot_relative:f64,pub reconstruction_residual:f64,pub solve_residual:f64,pub variance_sensitivity:f64,pub condition_indicator:f64,pub mean_sensitivity:f64,pub likelihood_sensitivity:f64,pub noise_ratio:f64}
fn prepare(train:&[Vec<f64>],y:&[f64],test:&[Vec<f64>],m:Model,noise:f64)->R<Numerical<(Conditioning,Vec<Vec<f64>>)>>{
 let d=points(train,m.kind,None)?;points(test,m.kind,Some(d))?;let(n,t)=(train.len(),test.len());let s=m.variance.sqrt();let obs=scaled(y,n,s)?;real(noise,0.,f64::MAX)?;let eta=real(noise/m.variance,2f64.powi(-40),2f64.powi(20))?;
 if unresolved_tail(train,train,m)||unresolved_tail(train,test,m)||unresolved_tail(test,test,m){return Ok(Numerical::Unresolved("normalized covariance tail under resolution"))}let mut a=matrix(train,train,m);let c=matrix(train,test,m);let b=matrix(test,test,m);for i in 0..n{a[i][i]+=eta}
 let f=match chol(&a){Numerical::Resolved(f)=>f,Numerical::Unresolved(q)=>return Ok(Numerical::Unresolved(q))};let z=forward(&f.l,&obs);let alpha=backward(&f.l,&z);
 let v:Vec<_>=(0..t).map(|j|forward(&f.l,&c.iter().map(|r|r[j]).collect::<Vec<_>>())).collect();let guard=64.*n as f64*EPS;
 let beta:Vec<_>=v.iter().map(|r|backward(&f.l,r)).collect();let anorm=matrix_norm(&a);let condition=guard*anorm*inverse_norm(&f.l);if !(condition<=1e-3){return Ok(Numerical::Unresolved("conditioning unresolved"))}
 let mut back=residual(&a,&alpha,&obs);for j in 0..t{back=back.max(residual(&a,&beta[j],&c.iter().map(|r|r[j]).collect::<Vec<_>>()));}
 if back>guard{return Ok(Numerical::Unresolved("solve residual unresolved"))}
 let mut post=vec![vec![0.;t];t];let mut sens=0f64;for i in 0..t{for j in 0..=i{let d=dot(&v[i],&v[j],b[i][j],-1.);if i==j{let src=b[i][i];let loss=dot(&v[i],&v[i],0.,1.);if src==0.&&loss==0.{continue}if !(d>0.){return Ok(Numerical::Unresolved("posterior variance unresolved"))}let q=guard*(src+loss)/d;if q>1e-3{return Ok(Numerical::Unresolved("posterior variance cancellation unresolved"))}sens=sens.max(q)}post[i][j]=d;post[j][i]=d}}
 let normalized_mean:Vec<_>=v.iter().map(|r|dot(r,&z,0.,1.)).collect();let mut mean_sensitivity=0f64;let alpha_norm=norm(&alpha);let obs_norm=norm(&obs);for j in 0..t{let bn=sum(&beta[j].iter().map(|x|x.abs()).collect::<Vec<_>>());let cn=sum(&c.iter().map(|r|r[j].abs()).collect::<Vec<_>>());let estimate=guard*(bn*anorm*alpha_norm+cn*alpha_norm+bn*obs_norm);mean_sensitivity=mean_sensitivity.max(estimate/normalized_mean[j].abs().max(post[j][j].sqrt()).max(2f64.powi(-200)));}if !(mean_sensitivity<=1e-3){return Ok(Numerical::Unresolved("posterior mean conditioning unresolved"))}
 let mean=normalized_mean.iter().map(|x|x*s).collect();let latent=scale(&post,m.variance);let lv:Vec<_>=(0..t).map(|i|latent[i][i]).collect();let ov=lv.iter().map(|&x|sum(&[x,noise])).collect();let quad=dot(&z,&z,0.,1.);let ll=-0.5*(quad+2.*sum(&(0..n).map(|i|f.l[i][i].ln()).collect::<Vec<_>>())+n as f64*(m.variance.ln()+(2.*std::f64::consts::PI).ln()));let likelihood=condition*(1.+quad+n as f64)/ll.abs().max(1.);if !(likelihood<=1e-3){return Ok(Numerical::Unresolved("likelihood conditioning unresolved"))}
 Ok(Numerical::Resolved((Conditioning{mean,latent_covariance:latent,latent_variance:lv,observation_variance:ov,log_marginal_likelihood:ll,min_pivot_relative:f.min_pivot_relative,reconstruction_residual:f.reconstruction_residual,solve_residual:back,variance_sensitivity:sens,condition_indicator:condition,mean_sensitivity,likelihood_sensitivity:likelihood,noise_ratio:eta},post)))
}
pub fn gaussian_process_condition(train:&[Vec<f64>],observations:&[f64],test:&[Vec<f64>],kind:Kernel,length:f64,variance:f64,noise_variance:f64)->R<Numerical<Conditioning>>{Ok(match prepare(train,observations,test,model(kind,length,variance)?,noise_variance)?{Numerical::Resolved((p,_))=>Numerical::Resolved(p),Numerical::Unresolved(q)=>Numerical::Unresolved(q)})}
#[derive(Debug,Clone)]
pub struct Draw{pub draw:Vec<f64>,pub min_pivot_relative:f64,pub reconstruction_residual:f64}
fn draw(b:&[Vec<f64>],mean:&[f64],variance:f64,normals:&[f64])->R<Numerical<Draw>>{let z=scaled(normals,b.len(),1.)?;let f=match chol(b){Numerical::Resolved(f)=>f,Numerical::Unresolved(q)=>return Ok(Numerical::Unresolved(q))};let s=variance.sqrt();Ok(Numerical::Resolved(Draw{draw:f.l.iter().enumerate().map(|(i,r)|sum(&[mean[i],dot(r,&z,0.,1.)*s])).collect(),min_pivot_relative:f.min_pivot_relative,reconstruction_residual:f.reconstruction_residual}))}
pub fn gaussian_prior_draw(at:&[Vec<f64>],kind:Kernel,length:f64,variance:f64,normals:&[f64])->R<Numerical<Draw>>{let m=model(kind,length,variance)?;points(at,kind,None)?;scaled(normals,at.len(),1.)?;if unresolved_tail(at,at,m){return Ok(Numerical::Unresolved("normalized covariance tail under resolution"))}draw(&matrix(at,at,m),&vec![0.;at.len()],variance,normals)}
pub fn gaussian_posterior_draw(train:&[Vec<f64>],y:&[f64],test:&[Vec<f64>],kind:Kernel,length:f64,variance:f64,noise_variance:f64,normals:&[f64])->R<Numerical<Draw>>{scaled(normals,test.len(),1.)?;match prepare(train,y,test,model(kind,length,variance)?,noise_variance)?{Numerical::Resolved((p,b))=>draw(&b,&p.mean,variance,normals),Numerical::Unresolved(q)=>Ok(Numerical::Unresolved(q))}}
