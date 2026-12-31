// Exact bounded unit-interval P1 FE and piecewise-cubic reference.
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{let r=a%b;a=b;b=r;}a}
fn rat(a:i128,b:i128)->String{let g=gcd(a,b);let(a,b)=(a/g,b/g);if b==1{a.to_string()}else{format!("{}/{}",a,b)}}
fn rats(v:&[i128],d:i128)->Vec<String>{v.iter().map(|&x|rat(x,d)).collect()}
fn bounded(x:i64)->bool{x>= -1000&&x<=1000}
fn mean(u:&[i128])->i128{u[0]+u[u.len()-1]+2*u[1..u.len()-1].iter().sum::<i128>()}
fn residual(s:&[i128],b:&[i128])->Vec<i128>{b.iter().enumerate().map(|(i,&v)|(if i==0{-s[0]}else if i==s.len(){s[i-1]}else{s[i-1]-s[i]})-v).collect()}
fn ck(x:bool)->Result<(),&'static str>{if x{Ok(())}else{Err("internal FEM certificate failure")}}
#[derive(Debug,PartialEq,Eq)]
pub struct Trial{pub energy:String,pub energy_gap:String,pub variation_energy:String,pub mean:String,pub weak_residual:Vec<String>}
#[derive(Debug,PartialEq,Eq)]
pub struct Solution{pub values:Vec<String>,pub slopes:Vec<String>,pub weak_residual:Vec<String>,pub mean:String,pub strain_energy:String,pub work:String,pub energy:String,pub reference_cells:Vec<Vec<String>>,pub reference_derivatives:Vec<String>,pub reference_mean:String,pub mean_zero_reference_shift:Option<String>,pub derivative_error_squared:String,pub reference_energy_prediction:String,pub trial:Option<Trial>}
#[derive(Debug,PartialEq,Eq)]
pub struct Fem{pub mode:String,pub element_loads:Vec<Vec<String>>,pub stiffness_diagonal:Vec<String>,pub stiffness_off_diagonal:Vec<String>,pub source_loads:Vec<String>,pub boundary_loads:Vec<String>,pub loads:Vec<String>,pub source_integral:String,pub compatibility_residual:Option<String>,pub constant_nullspace:bool,pub compatible:bool,pub solution:Option<Solution>}
pub fn neumann_fem1d(force:&[i64],mode:&str,left:i64,right:i64,trial:Option<&[i64]>)->Result<Fem,&'static str>{
 if force.len()<2||force.len()>33||!force.iter().all(|&x|bounded(x))||!bounded(left)||!bounded(right){return Err("bounded integer shape")}
 if mode!="NN"&&mode!="DN"&&mode!="ND"{return Err("NN, DN, or ND mode required")}
 let f:Vec<i128>=force.iter().map(|&x|x as i128).collect();let n=f.len()-1;let nnm=n as i128;let(l,r)=(left as i128,right as i128);let ln=mode!="DN";let rn=mode!="ND";let nn=ln&&rn;
 let t=match trial{Some(t) if t.len()!=n+1||!t.iter().all(|&x|bounded(x))=>return Err("bounded trial shape"),Some(t)=>Some(t.iter().map(|&x|x as i128).collect::<Vec<_>>()),None=>None};
 if let Some(ref t)=t{if (!ln&&t[0]!=l)||(!rn&&t[n]!=r){return Err("trial violates Dirichlet value")}}
 let bd=6*nnm;let dd=12*nnm.pow(3);let ed=72*nnm.pow(4);
 let mut ff=vec![0;n+1];let mut element=Vec::new();
 for i in 0..n{let(a,b)=(2*f[i]+f[i+1],f[i]+2*f[i+1]);ff[i]+=a;ff[i+1]+=b;element.push(vec![rat(a,bd),rat(b,bd)]);}
 let mut q=vec![0;n+1];if ln{q[0]=bd*l}if rn{q[n]=bd*r}
 let b:Vec<i128>=ff.iter().zip(&q).map(|(a,b)|a+b).collect();let comp=b.iter().sum::<i128>();
 let mut a=Fem{mode:mode.to_string(),element_loads:element,stiffness_diagonal:(0..=n).map(|i|if i==0||i==n{nnm}else{2*nnm}.to_string()).collect(),stiffness_off_diagonal:vec![(-nnm).to_string();n],
 source_loads:rats(&ff,bd),boundary_loads:rats(&q,bd),loads:rats(&b,bd),source_integral:rat(ff.iter().sum(),bd),compatibility_residual:if nn{Some(rat(comp,bd))}else{None},constant_nullspace:nn,compatible:!nn||comp==0,solution:None};
 if !a.compatible{return Ok(a)}
 let mut s=vec![0;n];let mut x=0;
 if ln{for i in 0..n{x-=b[i];s[i]=x}}else{for i in (0..n).rev(){x+=b[i+1];s[i]=x}}
 let mut w=vec![0];for x in &s{w.push(w.last().unwrap()+x)}
 let offset=if nn{-mean(&w)}else if !ln{dd*l}else{dd*r-2*nnm*w[n]};
 let u:Vec<_>=w.iter().map(|x|2*nnm*x+offset).collect();let res=residual(&s,&b);
 ck(res.iter().enumerate().all(|(i,&x)|(!ln&&i==0)||(!rn&&i==n)||x==0))?;
 ck(if nn{mean(&u)==0}else if !ln{u[0]==dd*l}else{u[n]==dd*r})?;
 let strain=nnm*s.iter().map(|x|x*x).sum::<i128>();let work=b.iter().zip(&u).map(|(b,u)|b*u).sum::<i128>();let energy=strain-work;
 let mut p:Vec<_>=s.iter().enumerate().map(|(i,s)|s+2*f[i]+f[i+1]).collect();p.push(s[n-1]-f[n-1]-2*f[n]);
 ck((0..n).all(|i|p[i]-3*(f[i]+f[i+1])==p[i+1]))?;ck(!ln||p[0]==-bd*l)?;ck(!rn||p[n]==bd*r)?;
 let err=(0..n).map(|i|4*f[i]*f[i]+7*f[i]*f[i+1]+4*f[i+1]*f[i+1]).sum::<i128>();let delta=(0..n).map(|i|f[i]+f[i+1]).sum::<i128>();ck(err>=0)?;
 let cells=(0..n).map(|i|vec![rat(u[i],dd),rat(p[i],6*nnm.pow(2)),rat(-f[i],2*nnm.pow(2)),rat(f[i]-f[i+1],6*nnm.pow(2))]).collect();
 let tt=if let Some(t)=t{
  let ts:Vec<_>=(0..n).map(|i|6*nnm.pow(2)*(t[i+1]-t[i])).collect();
  let te=nnm*ts.iter().map(|x|x*x).sum::<i128>()-dd*b.iter().zip(&t).map(|(b,u)|b*u).sum::<i128>();
  let variation=nnm*ts.iter().zip(&s).map(|(x,y)|(x-y)*(x-y)).sum::<i128>();ck(te-energy==variation)?;
  Some(Trial{energy:rat(te,ed),energy_gap:rat(te-energy,ed),variation_energy:rat(variation,ed),mean:rat(mean(&t),2*nnm),weak_residual:rats(&residual(&ts,&b),bd)})
 }else{None};
 a.solution=Some(Solution{values:rats(&u,dd),slopes:rats(&s,bd),weak_residual:rats(&res,bd),mean:rat(mean(&u),2*nnm*dd),strain_energy:rat(strain,ed),work:rat(work,ed),energy:rat(energy,ed),reference_cells:cells,reference_derivatives:rats(&p,bd),reference_mean:rat(mean(&u)+nnm*delta,2*nnm*dd),mean_zero_reference_shift:if nn{Some(rat(-delta,24*nnm.pow(3)))}else{None},derivative_error_squared:rat(err,180*nnm.pow(3)),reference_energy_prediction:rat(5*energy-nnm*err,360*nnm.pow(4)),trial:tt});
 Ok(a)
}
#[cfg(test)]
mod tests{
 use super::*;
 fn rows(a:&[Vec<String>])->String{a.iter().map(|x|x.join(",")).collect::<Vec<_>>().join(";")}
 fn enc(q:&Fem)->String{
  let mut a=vec![rows(&q.element_loads),q.stiffness_diagonal.join(","),q.stiffness_off_diagonal.join(","),q.source_loads.join(","),q.boundary_loads.join(","),q.loads.join(","),q.source_integral.clone(),q.compatibility_residual.as_deref().unwrap_or("-").to_string(),(q.constant_nullspace as u8).to_string(),(q.compatible as u8).to_string()];
  if let Some(ref s)=q.solution{
   a.extend(vec![s.values.join(","),s.slopes.join(","),s.weak_residual.join(","),s.mean.clone(),s.strain_energy.clone(),s.work.clone(),s.energy.clone(),rows(&s.reference_cells),s.reference_derivatives.join(","),s.reference_mean.clone(),s.mean_zero_reference_shift.as_deref().unwrap_or("-").to_string(),s.derivative_error_squared.clone(),s.reference_energy_prediction.clone()]);
   if let Some(ref t)=s.trial{a.extend(vec![t.energy.clone(),t.energy_gap.clone(),t.variation_energy.clone(),t.mean.clone(),t.weak_residual.join(",")]);}else{a.push("-".to_string())}
  }else{a.push("-".to_string())}
  a.join("|")
 }
 fn nums(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
 #[test]fn fixtures(){
  for line in include_str!("../tests/fixtures/neumann-fem.tsv").lines(){
   let z:Vec<_>=line.split('\t').collect();let f=nums(z[3]);let t=if z[4]=="-"{None}else{Some(nums(z[4]))};
   let q=neumann_fem1d(&f,z[0],z[1].parse().unwrap(),z[2].parse().unwrap(),t.as_ref().map(|v|v.as_slice())).unwrap();assert_eq!(enc(&q),z[5]);
  }
 }
 #[test]fn guards(){
  assert_eq!(neumann_fem1d(&[0,0],"NN",0,0,Some(&[1000,1000])).unwrap().solution.unwrap().trial.unwrap().energy_gap,"0");
  assert!(neumann_fem1d(&[1,1],"NN",0,0,None).unwrap().solution.is_none());
  assert!(neumann_fem1d(&[i64::MIN,0],"NN",0,0,None).is_err());assert!(neumann_fem1d(&[1001,0],"NN",0,0,None).is_err());assert!(neumann_fem1d(&[1,1],"DD",0,0,None).is_err());
  assert!(neumann_fem1d(&[1,1],"DN",0,0,Some(&[1,2])).is_err());assert!(neumann_fem1d(&[1,1],"ND",0,0,Some(&[0,1])).is_err());
 }
}
