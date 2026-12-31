//! Exact bounded Cauchy/argument references and closed polygon monodromy.
#[path="complex_maps.rs"] mod parent;
use std::collections::BTreeMap;
pub type Point=(i64,i64);
pub type Gaussian=(i128,i128);
type R<T>=Result<T,&'static str>;
fn point(p:Point,lim:i64)->R<Point>{if (-lim..=lim).contains(&p.0)&&(-lim..=lim).contains(&p.1){Ok(p)}else{Err("bounded integer point")}}
fn polygon(v:&[Point])->R<()>{if !(2..=256).contains(&v.len()){return Err("array shape")}for &p in v{point(p,1_000_000)?;}Ok(())}
#[derive(Debug,PartialEq,Eq)]pub struct Factor{pub point:Point,pub zero_multiplicity:i64,pub pole_multiplicity:i64,pub canceled_multiplicity:i64,pub net_multiplicity:i64,pub winding:Option<i64>,pub removable_on_contour:bool}
#[derive(Debug,PartialEq,Eq)]pub struct Argument{pub factors:Vec<Factor>,pub zeros_winding_total:i64,pub poles_winding_total:i64,pub argument_winding:i64}
pub fn factored_argument_principle(v:&[Point],zeros:&[(Point,i64)],poles:&[(Point,i64)])->R<Argument>{
 polygon(v)?;if zeros.len()>32||poles.len()>32||zeros.len()+poles.len()>32{return Err("factor count")}
 let mut groups=BTreeMap::<Point,(i64,i64)>::new();
 for (inputs,zero) in [(zeros,true),(poles,false)].iter(){for &(q,m) in *inputs{point(q,1_000_000)?;if !(1..=16).contains(&m){return Err("multiplicity")}let e=groups.entry(q).or_insert((0,0));if *zero{e.0+=m}else{e.1+=m}}}
 let(mut zw,mut pw,mut factors)=(0,0,Vec::new());
 for (q,(zm,pm)) in groups{let net=zm-pm;let mut w=None;let mut rem=false;
 if net!=0{let x=parent::winding_number(v,q)?;w=Some(x);if net>0{zw+=net*x}else{pw-=net*x}}
 else{match parent::winding_number(v,q){Ok(_)=>(),Err("Pole lies on contour")=>rem=true,Err(e)=>return Err(e)}}
 factors.push(Factor{point:q,zero_multiplicity:zm,pole_multiplicity:pm,canceled_multiplicity:zm.min(pm),net_multiplicity:net,winding:w,removable_on_contour:rem});}
 Ok(Argument{factors,zeros_winding_total:zw,poles_winding_total:pw,argument_winding:zw-pw})
}
fn add(a:Gaussian,b:Gaussian)->Gaussian{(a.0+b.0,a.1+b.1)}
fn mul(a:Gaussian,b:Gaussian)->Gaussian{(a.0*b.0-a.1*b.1,a.0*b.1+a.1*b.0)}
fn scale(a:Gaussian,s:i128)->Gaussian{(a.0*s,a.1*s)}
fn big(p:Point)->Gaussian{(p.0 as i128,p.1 as i128)}
fn factorial(n:usize)->i128{(2..=n).fold(1,|f,i|f*i as i128)}
fn clean(x:f64)->f64{if x==0.0{0.0}else{x}}
#[derive(Debug,PartialEq)]pub struct Cauchy{pub winding:i64,pub order:usize,pub taylor_coefficients:Vec<Gaussian>,pub coefficient:Gaussian,pub derivative:Gaussian,pub integral_over_two_pi_i:Gaussian,pub integral:(f64,f64)}
pub fn polynomial_cauchy(v:&[Point],coeff:&[Point],center:Point,order:usize)->R<Cauchy>{
 polygon(v)?;let a=big(point(center,32)?);if !(1..=9).contains(&coeff.len())||order>8{return Err("polynomial shape/order")}
 for &p in coeff{point(p,1_000_000)?;}let w=parent::winding_number(v,center)?;
 let mut shifted=vec![big(*coeff.last().unwrap())];
 for &c in coeff[..coeff.len()-1].iter().rev(){let old=shifted;shifted=vec![add(mul(a,old[0]),big(c))];for j in 1..old.len(){shifted.push(add(mul(a,old[j]),old[j-1]));}shifted.push(*old.last().unwrap());}
 let coefficient=if order<shifted.len(){shifted[order]}else{(0,0)};let derivative=scale(coefficient,factorial(order));let normalized=scale(coefficient,w as i128);
 let two_pi=2.0*std::f64::consts::PI;Ok(Cauchy{winding:w,order,taylor_coefficients:shifted,coefficient,derivative,integral_over_two_pi_i:normalized,integral:(clean(-two_pi*normalized.1 as f64),clean(two_pi*normalized.0 as f64))})
}
fn angle(a:Point,b:Point)->f64{((a.0*b.1-a.1*b.0)as f64).atan2((a.0*b.0+a.1*b.1)as f64)}
fn sum2(a:f64,b:f64)->(f64,f64){let s=a+b;let z=s-a;(s,(a-(s-z))+(b-z))}
fn norm(p:Point)->f64{(p.0 as f64).hypot(p.1 as f64)}
#[derive(Debug,PartialEq)]pub struct BranchValue{pub log:(f64,f64),pub sqrt:(f64,f64)}
fn value_at(p:Point,phase:f64)->BranchValue{let r=norm(p);let rt=r.sqrt();BranchValue{log:(r.ln(),phase),sqrt:(clean(rt*(phase/2.0).cos()),clean(rt*(phase/2.0).sin()))}}
#[derive(Debug,PartialEq)]pub struct Monodromy{pub winding:i64,pub start_sheet:i64,pub end_sheet:i64,pub sqrt_sign_change:i64,pub log_imaginary_change:f64,pub deltas:Vec<f64>,pub phases:Vec<f64>,pub values:Vec<BranchValue>,pub closure_residual:f64}
pub fn polygon_monodromy(v:&[Point],sheet:i64)->R<Monodromy>{
 polygon(v)?;if !(-32..=32).contains(&sheet){return Err("sheet")}
 let w=parent::winding_number(v,(0,0))?;let a=v[0];let two_pi=2.0*std::f64::consts::PI;let initial=(a.1 as f64).atan2(a.0 as f64)+two_pi*sheet as f64;
 let initial_sign=if sheet%2==0{1.0}else{-1.0};let principal=parent::complex_sqrt((a.0 as f64,a.1 as f64))?;
 let(mut phase,mut correction)=(initial,0.0);let mut deltas=Vec::new();let mut phases=vec![phase];let mut values=vec![BranchValue{log:(norm(a).ln(),phase),sqrt:(clean(initial_sign*principal.0),clean(initial_sign*principal.1))}];
 for i in 0..v.len(){let b=v[(i+1)%v.len()];let delta=angle(v[i],b);let(s,e)=sum2(phase,delta);phase=s;correction+=e;deltas.push(delta);phases.push(phase+correction);values.push(value_at(b,phase+correction));}
 let terminal=initial+two_pi*w as f64;let residual=phase+correction-terminal;if residual.abs()>1e-9{return Err("numeric angle trace inconsistent with exact winding")}
 let sign=if w%2==0{1}else{-1};let end_sign=initial_sign*sign as f64;*phases.last_mut().unwrap()=terminal;let re=values[0].log.0;*values.last_mut().unwrap()=BranchValue{log:(re,terminal),sqrt:(clean(end_sign*principal.0),clean(end_sign*principal.1))};
 Ok(Monodromy{winding:w,start_sheet:sheet,end_sheet:sheet+w,sqrt_sign_change:sign,log_imaginary_change:clean(two_pi*w as f64),deltas,phases,values,closure_residual:clean(residual)})
}
#[cfg(test)]mod tests{
use super::*;
fn pt(s:&str)->Point{let x:Vec<_>=s.split(',').map(|x|x.parse().unwrap()).collect();(x[0],x[1])}
fn pts(s:&str)->Vec<Point>{if s=="-"{vec![]}else{s.split(';').map(pt).collect()}}
fn fs(s:&str)->Vec<(Point,i64)>{if s=="-"{vec![]}else{s.split(';').map(|s|{let a:Vec<i64>=s.split(',').map(|x|x.parse().unwrap()).collect();((a[0],a[1]),a[2])}).collect()}}
fn exact(p:Gaussian)->String{format!("{},{}",p.0,p.1)}
fn close(a:f64,b:f64){assert!((a-b).abs()<=1e-11*b.abs().max(1.0),"{} != {}",a,b)}
#[test]fn fixtures(){for line in include_str!("../tests/fixtures/complex-theorems.txt").lines(){
 let a:Vec<_>=line.split('|').collect();let v=pts(a[1]);
 match a[0]{
 "C"=>{let res=polynomial_cauchy(&v,&pts(a[2]),pt(a[3]),a[4].parse().unwrap());if a[5]=="ERR"{assert!(res.is_err());continue}
 let r=res.unwrap();assert_eq!(r.winding,a[5].parse().unwrap());assert_eq!(r.taylor_coefficients.iter().map(|&p|exact(p)).collect::<Vec<_>>().join(";"),a[6]);assert_eq!(exact(r.coefficient),a[7]);assert_eq!(exact(r.derivative),a[8]);assert_eq!(exact(r.integral_over_two_pi_i),a[9]);let n=r.integral_over_two_pi_i;close(r.integral.0,-2.0*std::f64::consts::PI*n.1 as f64);close(r.integral.1,2.0*std::f64::consts::PI*n.0 as f64);},
 "A"=>{let(mut z,mut p)=(fs(a[2]),fs(a[3]));let res=factored_argument_principle(&v,&z,&p);if a[4]=="ERR"{assert!(res.is_err());continue}
 let r=res.unwrap();assert_eq!(format!("{},{},{}",r.zeros_winding_total,r.poles_winding_total,r.argument_winding),a[4]);
 let s=r.factors.iter().map(|f|format!("{},{},{},{},{},{},{},{}",f.point.0,f.point.1,f.zero_multiplicity,f.pole_multiplicity,f.canceled_multiplicity,f.net_multiplicity,f.winding.map_or("-".into(),|w|w.to_string()),if f.removable_on_contour{1}else{0})).collect::<Vec<_>>().join(";");assert_eq!(if s.is_empty(){"-"}else{&s},a[5]);z.reverse();p.reverse();assert_eq!(factored_argument_principle(&v,&z,&p).unwrap(),r);},
 "M"=>{let res=polygon_monodromy(&v,a[2].parse().unwrap());if a[3]=="ERR"{assert!(res.is_err());continue}let r=res.unwrap();assert_eq!(format!("{},{},{}",r.winding,r.end_sheet,r.sqrt_sign_change),a[3]);
 for (&x,y) in r.deltas.iter().zip(a[4].split(',')){close(x,y.parse().unwrap())}for (&x,y) in r.phases.iter().zip(a[5].split(',')){close(x,y.parse().unwrap())}
 assert!(r.closure_residual.abs()<1e-9);for (i,z) in r.values.iter().enumerate(){let q=v[i%v.len()];let(x,y)=z.sqrt;let scale=4e-12*norm(q).max(1.0);close(z.log.0,norm(q).ln());close(z.log.1,r.phases[i]);assert!((x*x-y*y-q.0 as f64).abs()<=scale);assert!((2.0*x*y-q.1 as f64).abs()<=scale);}
 let first=r.values[0].sqrt;assert_eq!(r.values.last().unwrap().sqrt,(first.0*r.sqrt_sign_change as f64,first.1*r.sqrt_sign_change as f64));},
 _=>panic!("fixture type")
 }
}}
#[test]fn guards(){
 let v=pts("8,0;0,8;-8,0;0,-8");let f=fs("8,0,2");assert!(factored_argument_principle(&v,&f,&f).unwrap().factors[0].removable_on_contour);assert!(factored_argument_principle(&v,&f,&fs("8,0,1")).is_err());assert!(factored_argument_principle(&v,&[((0,0),0)],&[]).is_err());assert!(polynomial_cauchy(&v,&[],(0,0),0).is_err());assert!(polynomial_cauchy(&v,&[(0,0)],(i64::MIN,0),0).is_err());assert!(polygon_monodromy(&v,33).is_err());assert!(polygon_monodromy(&pts("1,0;-1,0"),0).is_err());
}
}
