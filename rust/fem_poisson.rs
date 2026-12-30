//! Exact bounded P1 Poisson FEM; validate i64 inputs before widening to i128.
type Res<T>=Result<T,&'static str>;
#[derive(Debug,Clone,Copy)] pub enum Boundary { Dirichlet, Flux }
#[derive(Debug,PartialEq,Eq)] pub struct Trial {pub energy:String,pub gap:String,pub variation_energy:String,pub weak_residual:Vec<String>}
#[derive(Debug,PartialEq,Eq)] pub struct Fem {pub element_stiffness:Vec<String>,pub element_loads:Vec<Vec<String>>,
 pub stiffness_diagonal:Vec<String>,pub stiffness_off_diagonal:Vec<String>,pub loads:Vec<String>,pub values:Vec<String>,pub slopes:Vec<String>,
 pub weak_residual:Vec<String>,pub energy:String,pub trial:Option<Trial>}
fn integer(x:i64,limit:i64)->Res<i128>{if x < -limit || x>limit{Err("bounded integer")}else{Ok(x as i128)}}
fn vec(a:&[i64],lo:usize,hi:usize,limit:i64)->Res<Vec<i128>>{if a.len()<lo||a.len()>hi{return Err("shape")}a.iter().map(|&x|integer(x,limit)).collect()}
fn rat(mut a:i128,mut b:i128)->String{let(mut u,mut v)=(a.abs(),b);while v!=0{(u,v)=(v,u%v)}a/=u;b/=u;if b==1{a.to_string()}else{format!("{a}/{b}")}}
fn residual(h:&[i128],f:&[i128],s:&[i128],d:i128,q:i128)->Vec<i128>{
 let n=h.len();f.iter().enumerate().map(|(i,&v)|(if i==0{-s[0]}else if i==n{s[n-1]-d*q}else{s[i-1]-s[i]})-d/12*v).collect()
}
fn energy(h:&[i128],f:&[i128],s:&[i128],u:&[i128],d:i128,q:i128)->i128{
 h.iter().zip(s).map(|(v,s)|v*s*s).sum::<i128>()-d/6*f.iter().zip(u).map(|(f,u)|f*u).sum::<i128>()-2*d*q*u[u.len()-1]
}
fn rats(a:&[i128],d:i128)->Vec<String>{a.iter().map(|&v|rat(v,d)).collect()}
pub fn poisson_fem_1d(mesh:&[i64],force:&[i64],left:i64,right:i64,kind:Boundary,trial:Option<&[i64]>)->Res<Fem>{
 let x=vec(mesh,2,17,8)?;let f=vec(force,3,3,8)?;let l=integer(left,16)?;let r=integer(right,16)?;
 let h:Vec<_>=x.windows(2).map(|w|w[1]-w[0]).collect();if h.iter().any(|&v|v<=0){return Err("strictly increasing mesh")}
 let n=h.len();let len=h.iter().sum::<i128>();let mut load=vec![0_i128;n+1];let mut el=Vec::new();
 for i in 0..n{let v=h[i];let a=f[0]+f[1]*x[i]+f[2]*x[i]*x[i];let b=v*(f[1]+2*f[2]*x[i]);let c=f[2]*v*v;
   let aa=v*(6*a+2*b+c);let bb=v*(6*a+4*b+3*c);load[i]+=aa;load[i+1]+=bb;el.push(vec![rat(aa,12),rat(bb,12)]);}
 let mut p=vec![0_i128];for i in 1..n{p.push(p[p.len()-1]+load[i]);}
 let dir=matches!(kind,Boundary::Dirichlet);let d=if dir{12*len}else{12};let q=if dir{0}else{r};
 let s0=if dir{12*(r-l)+h.iter().zip(&p).map(|(v,p)|v*p).sum::<i128>()}else{load[n]+12*r+p[n-1]};
 let s:Vec<_>=p.iter().map(|v|s0-(if dir{len}else{1})*v).collect();let mut u=vec![d*l];
 for i in 0..n{u.push(u[i]+h[i]*s[i]);}
 let e=energy(&h,&load,&s,&u,d,q);let res=residual(&h,&load,&s,d,q);
 let tr=if let Some(t)=trial{let t=vec(t,n+1,n+1,16)?;if t[0]!=l||(dir&&t[n]!=r){return Err("trial violates fixed boundary")}
   let hp=h.iter().product::<i128>();let dt=d*hp;let ut:Vec<_>=t.iter().map(|v|v*dt).collect();
   let st:Vec<_>=h.iter().enumerate().map(|(i,v)|(ut[i+1]-ut[i])/v).collect();
   let et=energy(&h,&load,&st,&ut,dt,q);let gap=et-e*hp*hp;let var=h.iter().enumerate().map(|(i,v)|v*(st[i]-s[i]*hp).pow(2)).sum::<i128>();
   if gap!=var{return Err("energy certificate mismatch")}
   Some(Trial{energy:rat(et,2*dt*dt),gap:rat(gap,2*dt*dt),variation_energy:rat(var,2*dt*dt),weak_residual:rats(&residual(&h,&load,&st,dt,q),dt)})
 }else{None};
 let mut diag=vec![rat(1,h[0])];diag.extend(h.windows(2).map(|w|rat(w[0]+w[1],w[0]*w[1])));diag.push(rat(1,h[n-1]));
 Ok(Fem{element_stiffness:h.iter().map(|&v|rat(1,v)).collect(),element_loads:el,stiffness_diagonal:diag,
 stiffness_off_diagonal:h.iter().map(|&v|rat(-1,v)).collect(),loads:rats(&load,12),values:rats(&u,d),slopes:rats(&s,d),weak_residual:rats(&res,d),energy:rat(e,2*d*d),trial:tr})
}
#[cfg(test)] mod tests {
 use super::*;
 fn nums(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn oracle(){
  for line in include_str!("../tests/fixtures/fem-poisson.tsv").lines(){
   let c:Vec<_>=line.split('|').collect();let k=if c[0]=="dirichlet"{Boundary::Dirichlet}else{Boundary::Flux};
   let a=poisson_fem_1d(&nums(c[1]),&nums(c[2]),c[3].parse().unwrap(),c[4].parse().unwrap(),k,Some(&nums(c[5]))).unwrap();let t=a.trial.unwrap();
   let fields=vec![a.element_stiffness,a.element_loads.into_iter().flatten().collect(),a.stiffness_diagonal,a.stiffness_off_diagonal,a.loads,a.values,a.slopes,a.weak_residual,
   vec![a.energy],vec![t.energy],vec![t.gap],vec![t.variation_energy],t.weak_residual];
   assert_eq!(fields.iter().map(|f|f.join(",")).collect::<Vec<_>>(),c[6..]);
  }
 }
 #[test]fn bounds(){
  let d=Boundary::Dirichlet;
  assert_eq!(poisson_fem_1d(&[0,2],&[1,0,0],0,0,Boundary::Flux,None).unwrap().values,["0","2"]);
  assert!(poisson_fem_1d(&[0,1],&[0,0,0],0,1,d,None).unwrap().trial.is_none());
  for a in [&[0,0][..],&[1,0],&[0,9],&[i64::MIN,1]]{assert!(poisson_fem_1d(a,&[0,0,0],0,0,d,None).is_err());}
  assert!(poisson_fem_1d(&[0,1],&[9,0,0],0,0,d,None).is_err());
  assert!(poisson_fem_1d(&[0,1],&[0,0,0],0,17,d,None).is_err());
  assert!(poisson_fem_1d(&[0,1],&[0,0,0],0,1,d,Some(&[0,0])).is_err());
 }
}
