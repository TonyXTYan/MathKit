// Bounded native numerical methods. See docs/safeguarded-numerical-methods.md.
type Checked<T>=Result<T,&'static str>;
const MAX:f64=1e100;const NORMAL:f64=f64::MIN_POSITIVE;
fn real(x:f64,l:f64,h:f64)->Checked<f64>{if x.is_finite()&&x>=l&&x<=h{Ok(if x==0.{0.}else{x})}else{Err("Bounded finite real required")}}
fn count(x:usize,l:usize,h:usize)->Checked<usize>{if x>=l&&x<=h{Ok(x)}else{Err("Bounded integer required")}}
fn sum(xs:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0_f64,0_f64);for x in xs{let t=s+x;c+=if s.abs()>=x.abs(){(s-t)+x}else{(x-t)+s};s=t;}s+c}
fn midpoint(a:f64,b:f64)->f64{a+(b-a)/2.}
fn opposite(a:f64,b:f64)->bool{(a<0.&&b>0.)||(b<0.&&a>0.)}
fn valid(x:f64)->bool{x.is_finite()&&x.abs()<=MAX}
fn eval(f:&dyn Fn(f64)->f64,x:f64,n:&mut usize)->Option<f64>{*n+=1;let y=f(x);if valid(y){Some(y)}else{None}}
#[derive(Clone,Copy,Debug,PartialEq)]pub enum Method{Bisection,Newton,Secant}
#[derive(Debug)]pub struct RootStep{pub lo:f64,pub hi:f64,pub f_lo:f64,pub f_hi:f64,pub x:f64,pub fx:Option<f64>,pub used:Method}
#[derive(Debug)]pub struct RootResult{pub status:&'static str,pub lo:f64,pub hi:f64,pub f_lo:Option<f64>,pub f_hi:Option<f64>,pub estimate:Option<f64>,pub residual:Option<f64>,pub midpoint:f64,pub radius:f64,pub sign_bracket:bool,pub evaluations:usize,pub derivative_evaluations:usize,pub trace:Vec<RootStep>}
fn finish_root(status:&'static str,a:f64,b:f64,fa:Option<f64>,fb:Option<f64>,evaluations:usize,de:usize,trace:Vec<RootStep>)->RootResult{
 let (estimate,residual)=match (fa,fb){(Some(x),Some(y))if x.abs()<=y.abs()=>(Some(a),Some(x.abs())),(_,Some(y))=>(Some(b),Some(y.abs())),(Some(x),None)=>(Some(a),Some(x.abs())),_=>(None,None)};
 let m=midpoint(a,b);let sign_bracket=match(fa,fb){(Some(x),Some(y))=>x==0.||y==0.||opposite(x,y),_=>false};
 RootResult{status,lo:a,hi:b,f_lo:fa,f_hi:fb,estimate,residual,midpoint:m,radius:(m-a).max(b-m),sign_bracket,evaluations,derivative_evaluations:de,trace}
}
pub fn root_bracket(f:&dyn Fn(f64)->f64,lo:f64,hi:f64,method:Method,derivative:Option<&dyn Fn(f64)->f64>,x_tolerance:f64,relative_tolerance:f64,max_iterations:usize)->Checked<RootResult>{
 if method==Method::Newton&&derivative.is_none(){return Err("Newton requires derivative");}
 let(mut a,mut b)=(real(lo,-MAX,MAX)?,real(hi,-MAX,MAX)?);if a>=b{return Err("Expected ordered distinct endpoints");}
 let(at,rt)=(real(x_tolerance,0.,MAX)?,real(relative_tolerance,0.,1.)?);count(max_iterations,1,256)?;
 let(mut evaluations,mut de)=(0,0);let mut trace=Vec::new();let oa=eval(f,a,&mut evaluations);let ob=eval(f,b,&mut evaluations);
 let(mut fa,mut fb)=match(oa,ob){(Some(x),Some(y))=>(x,y),_=>return Ok(finish_root("invalidEvaluation",a,b,oa,ob,evaluations,de,trace))};
 macro_rules! finish{($s:expr)=>{return Ok(finish_root($s,a,b,Some(fa),Some(fb),evaluations,de,trace))}}
 if fa==0.{b=a;fb=fa;finish!("sampledZero");}if fb==0.{a=b;fa=fb;finish!("sampledZero");}if !opposite(fa,fb){finish!("noSignChange");}
 for _ in 0..max_iterations{let width=b-a;if width<=at+rt*a.abs().max(b.abs()){finish!("widthReached");}
 let m=midpoint(a,b);if !(m>a&&m<b){finish!("stagnated");}let(mut x,mut used)=(m,Method::Bisection);let mut candidate=f64::NAN;
 match method{Method::Newton=>{let(p,y)=if fa.abs()<=fb.abs(){(a,fa)}else{(b,fb)};de+=1;let d=derivative.unwrap()(p);if valid(d)&&d!=0.{candidate=p-y/d;}},Method::Secant=>{let(aa,bb)=(fa.abs(),fb.abs());candidate=a+width*(aa/(aa+bb));},_=>()}
 if candidate>a&&candidate<b&&candidate-a>=width/4.&&b-candidate>=width/4.{x=candidate;used=method;}
 let y=eval(f,x,&mut evaluations);trace.push(RootStep{lo:a,hi:b,f_lo:fa,f_hi:fb,x,fx:y,used});
 let y=match y{Some(y)=>y,None=>{finish!("invalidEvaluation");}};if y==0.{a=x;b=x;fa=y;fb=y;finish!("sampledZero");}if opposite(fa,y){b=x;fb=y}else{a=x;fa=y}}
 finish!(if b-a<=at+rt*a.abs().max(b.abs()){"widthReached"}else{"iterationLimit"});
}
fn samples(x:&[f64],y:&[f64],l:usize,h:usize)->Checked<Vec<(f64,f64)>>{count(x.len(),l,h)?;if x.len()!=y.len(){return Err("Invalid interpolation samples");}let mut rows:Vec<_>=x.iter().zip(y).map(|(&x,&y)|Ok((real(x,-MAX,MAX)?,real(y,-MAX,MAX)?))).collect::<Checked<_>>()?;
 rows.sort_by(|a,b|a.0.partial_cmp(&b.0).unwrap());if rows.windows(2).any(|w|w[0].0>=w[1].0){return Err("Duplicate interpolation node");}Ok(rows)}
fn point(rows:&[(f64,f64)],t:f64)->Checked<f64>{real(t,rows[0].0,rows.last().unwrap().0)}
fn product(a:f64,b:f64)->Checked<f64>{let v=a*b;if a!=0.&&b!=0.&&(!v.is_finite()||v.abs()<NORMAL){Err("Underresolved product")}else{Ok(v)}}
fn ratio(a:f64,b:f64)->Checked<f64>{let v=a/b;if a!=0.&&v.abs()<NORMAL{Err("Underresolved ratio")}else{Ok(v)}}
#[derive(Debug)]pub struct Barycentric{pub value:f64,pub condition:f64,pub numerator_condition:Option<f64>,pub node_index:Option<usize>}
pub fn barycentric_interpolate(x:&[f64],y:&[f64],t:f64)->Checked<Barycentric>{
 let rows=samples(x,y,1,32)?;let t=point(&rows,t)?;if let Some((i,&(_,v)))=rows.iter().enumerate().find(|(_,r)|r.0==t){return Ok(Barycentric{value:v,condition:1.,numerator_condition:Some(1.),node_index:Some(i)});}
 if rows.len()==2{let r=linear_pair(rows[0],rows[1],t)?;return Ok(Barycentric{value:r.0,condition:1.,numerator_condition:r.2,node_index:None});}
 let span=rows.last().unwrap().0-rows[0].0;let mut weights=Vec::new();
 for (i,&(u,_)) in rows.iter().enumerate(){let mut factors=Vec::new();let mut sign=1.;for(j,&(v,_))in rows.iter().enumerate(){if i!=j{let d=(u-v)/span;if d.abs()<1e-8{return Err("Unresolved relative node separation");}sign*=d.signum();factors.push(d.abs());}}factors.sort_by(|a,b|a.partial_cmp(b).unwrap());weights.push(sign/factors.iter().product::<f64>());}
 let scale=weights.iter().fold(0_f64,|a,&b|a.max(b.abs()));let delta:Vec<_>=rows.iter().map(|r|t-r.0).collect();let nearest=delta.iter().fold(f64::INFINITY,|a,&b|a.min(b.abs()));
 let terms:Vec<_>=weights.iter().zip(&delta).map(|(&w,&d)|product(ratio(w,scale)?,ratio(nearest,d)?)).collect::<Checked<_>>()?;
 let den=sum(terms.iter().copied());let condition=sum(terms.iter().map(|x|x.abs()))/den.abs();if !condition.is_finite()||condition>1e8{return Err("Unresolved barycentric conditioning");}
 let weighted=terms.iter().zip(&rows).map(|(&w,r)|product(w,r.1)).collect::<Checked<Vec<_>>>()?;let num=sum(weighted.iter().copied());let mass=sum(weighted.iter().map(|x|x.abs()));let nc=if mass==0.{1.}else{mass/num.abs()};if !nc.is_finite()||nc>1e8{return Err("Unresolved barycentric numerator cancellation");}let value=num/den;if !value.is_finite()||(num!=0.&&value.abs()<NORMAL){return Err("Unresolved interpolated value");}
 Ok(Barycentric{value,condition,numerator_condition:Some(nc),node_index:None})
}
fn two_sum(a:f64,b:f64)->(f64,f64){let s=a+b;let z=s-a;(s,(a-(s-z))+(b-z))}
fn two_product(a:f64,b:f64)->Checked<(f64,f64)>{if a==0.||b==0.{return Ok((0.,0.));}let p=a*b;
 if !p.is_finite()||p.abs()<2_f64.powi(-900){return Err("Unresolved exact product expansion");}Ok((p,a.mul_add(b,-p)))}
fn grow(expansion:&mut Vec<f64>,v:f64){let mut q=v;let mut next=Vec::new();for &e in expansion.iter(){let(s,r)=two_sum(q,e);if r!=0.{next.push(r);}q=s;}if q!=0.{next.push(q);}*expansion=next;}
fn exact_linear(a:f64,b:f64,fa:f64,fb:f64,t:f64)->Checked<f64>{
 let span=b-a;let k=span.log2().floor() as i32;
 let scale=if k>= -1022{f64::from_bits(((k+1023) as u64)<<52)}else{f64::from_bits(1_u64<<((k+1074) as u32))};
 let mut expansion=Vec::new();
 for &(u,v,y) in [(b,t,fa),(t,a,fb)].iter(){let(h,l)=two_sum(u,-v);for &d in [h,l].iter(){let(p,e)=two_product(ratio(d,scale)?,y)?;grow(&mut expansion,p);grow(&mut expansion,e);}}
 let num=sum(expansion);let value=num/(span/scale);if !value.is_finite()||(num!=0.&&value.abs()<NORMAL){return Err("Unresolved interpolated value");}Ok(value)
}
fn linear_pair((a,fa):(f64,f64),(b,fb):(f64,f64),t:f64)->Checked<(f64,[f64;2],Option<f64>)>{
 let w=ratio(b-t,b-a)?;let v=ratio(t-a,b-a)?;let p=product(w,fa)?;let q=product(v,fb)?;let num=sum([p,q].iter().copied());let mass=p.abs()+q.abs();
 let c=if mass==0.{1.}else{mass/num.abs()};let value=if c>1e4{exact_linear(a,b,fa,fb,t)?}else{num};let recovered=if mass==0.{1.}else{mass/value.abs()};
 Ok((value,[w,v],if recovered.is_finite(){Some(recovered)}else{None}))
}
#[derive(Debug)]pub struct Piecewise{pub value:f64,pub node_index:Option<usize>,pub segment:Option<[usize;2]>,pub weights:Option<[f64;2]>,pub numerator_condition:Option<f64>}
pub fn piecewise_linear(x:&[f64],y:&[f64],t:f64)->Checked<Piecewise>{let rows=samples(x,y,2,512)?;let t=point(&rows,t)?;
 if let Some((i,&(_,v)))=rows.iter().enumerate().find(|(_,r)|r.0==t){return Ok(Piecewise{value:v,node_index:Some(i),segment:None,weights:None,numerator_condition:Some(1.)});}
 let j=rows.iter().position(|r|r.0>t).unwrap();let(value,weights,numerator_condition)=linear_pair(rows[j-1],rows[j],t)?;
 Ok(Piecewise{value,node_index:None,segment:Some([j-1,j]),weights:Some(weights),numerator_condition})}
fn grid(a:f64,b:f64)->Option<f64>{let m=midpoint(a,b);let w=b-a;if !(m>a&&m<b)||((m-a)/w-0.5).abs()>5e-9||((b-m)/w-0.5).abs()>5e-9{None}else{Some(m)}}
fn panel(a:f64,b:f64,fa:f64,fm:f64,fb:f64)->Option<f64>{let s=sum([fa,4.*fm,fb].iter().copied());let avg=s/6.;if s!=0.&&avg.abs()<NORMAL{return None;}let v=(b-a)*avg;if avg!=0.&&(!v.is_finite()||v.abs()<NORMAL){None}else{Some(v)}}
#[derive(Clone,Copy)]struct Panel{a:f64,b:f64,m:f64,fa:f64,fm:f64,fb:f64,s:f64,depth:usize,tol:f64}
#[derive(Debug)]pub struct QuadStep{pub lo:f64,pub hi:f64,pub depth:usize,pub estimated_error:f64,pub value:f64}
#[derive(Debug)]pub struct QuadResult{pub status:&'static str,pub value:Option<f64>,pub estimated_error:Option<f64>,pub evaluations:usize,pub accepted_panels:usize,pub unresolved_panels:usize,pub max_depth_reached:usize,pub trace:Vec<QuadStep>}
fn finish_quad(status:&'static str,known:bool,sign:f64,evaluations:usize,deepest:usize,accepted:Vec<f64>,errors:Vec<f64>,trace:Vec<QuadStep>,stack:Vec<Panel>,extra:Option<f64>)->QuadResult{
 let value=if known{Some(sign*sum(accepted.iter().copied().chain(extra).chain(stack.iter().map(|z|z.s))))}else{None};
 QuadResult{status,value,estimated_error:if status=="estimatedConverged"{Some(sum(errors))}else{None},evaluations,accepted_panels:accepted.len(),unresolved_panels:extra.is_some() as usize+stack.len(),max_depth_reached:deepest,trace}}
pub fn adaptive_simpson(f:&dyn Fn(f64)->f64,lo:f64,hi:f64,absolute_tolerance:f64,max_evaluations:usize,max_depth:usize,min_depth:usize)->Checked<QuadResult>{
 let(mut a,mut b)=(real(lo,-MAX,MAX)?,real(hi,-MAX,MAX)?);let tol=real(absolute_tolerance,1e-250,1e200)?;count(max_evaluations,3,8193)?;count(max_depth,0,24)?;count(min_depth,0,max_depth)?;
 let mut sign=1.;if a>b{std::mem::swap(&mut a,&mut b);sign=-1.;}let(mut evaluations,mut deepest)=(0,0);let(mut accepted,mut errors,mut trace,mut stack)=(Vec::new(),Vec::new(),Vec::new(),Vec::new());
 macro_rules! fin{($s:expr,$k:expr,$extra:expr)=>{return Ok(finish_quad($s,$k,sign,evaluations,deepest,accepted,errors,trace,stack,$extra))}}
 if a==b{fin!("estimatedConverged",true,None);}let m=match grid(a,b){Some(m)=>m,None=>{fin!("stagnated",false,None);}};
 let(fa,fm,fb)=match(eval(f,a,&mut evaluations),eval(f,m,&mut evaluations),eval(f,b,&mut evaluations)){(Some(a),Some(m),Some(b))=>(a,m,b),_=>{fin!("invalidEvaluation",false,None);}};
 let s=match panel(a,b,fa,fm,fb){Some(s)=>s,None=>{fin!("numericFailure",false,None);}};stack.push(Panel{a,b,m,fa,fm,fb,s,depth:0,tol});
 while let Some(z)=stack.pop(){deepest=deepest.max(z.depth);let(l,r)=match(grid(z.a,z.m),grid(z.m,z.b)){(Some(l),Some(r))=>(l,r),_=>{fin!("stagnated",true,Some(z.s));}};
 if evaluations+2>max_evaluations{fin!("evaluationLimit",true,Some(z.s));}let(fl,fr)=match(eval(f,l,&mut evaluations),eval(f,r,&mut evaluations)){(Some(l),Some(r))=>(l,r),_=>{fin!("invalidEvaluation",false,Some(z.s));}};
 let(sl,sr)=match(panel(z.a,z.m,z.fa,fl,z.fm),panel(z.m,z.b,z.fm,fr,z.fb)){(Some(l),Some(r))=>(l,r),_=>{fin!("numericFailure",false,Some(z.s));}};
 let refined=sum([sl,sr].iter().copied());let delta=sum([sl,sr,-z.s].iter().copied());let err=(delta/15.).abs();let corrected=sum([refined,delta/15.].iter().copied());
 if z.depth>=min_depth&&err<=z.tol{accepted.push(corrected);errors.push(err);trace.push(QuadStep{lo:z.a,hi:z.b,depth:z.depth,estimated_error:err,value:corrected});continue;}
 if z.depth>=max_depth{fin!("depthLimit",true,Some(refined));}let next=z.tol/2.;if next==0.{fin!("numericFailure",true,Some(refined));}
 stack.push(Panel{a:z.m,b:z.b,m:r,fa:z.fm,fm:fr,fb:z.fb,s:sr,depth:z.depth+1,tol:next});stack.push(Panel{a:z.a,b:z.m,m:l,fa:z.fa,fm:fl,fb:z.fm,s:sl,depth:z.depth+1,tol:next});}
 fin!("estimatedConverged",true,None);
}
#[cfg(test)]mod tests{use super::*;
fn vecstr(s:&str)->Vec<f64>{s.split(',').map(|s|s.parse().unwrap()).collect()}
fn rf(k:usize,x:f64)->f64{match k{0=>x*x-2.,1=>x.cos()-x,2=>x*x*x-7.,3=>x.exp()-3.,_=>x-0.125}}
fn rd(k:usize,x:f64)->f64{match k{0=>2.*x,1=>-x.sin()-1.,2=>3.*x*x,3=>x.exp(),_=>1.}}
fn qf(k:usize,x:f64)->f64{match k{0=>x.powi(4),1=>x.powi(5),2=>x.sin(),3=>x.exp(),4=>1./(1.+x*x),_=>(4.*std::f64::consts::PI*x).sin().powi(2)}}
#[test]fn fixtures(){for row in include_str!("../tests/fixtures-safeguarded.txt").lines(){let v:Vec<_>=row.split('|').collect();match v[0]{
 "R"=>{let k=v[1].parse::<usize>().unwrap();let w=vecstr(v[2]);let z=v[3].parse::<f64>().unwrap();let method=[Method::Bisection,Method::Newton,Method::Secant][w[2] as usize];let r=root_bracket(&|x|rf(k,x),w[0],w[1],method,Some(&|x|rd(k,x)),1e-12,0.,128).unwrap();assert!(r.status=="sampledZero"||r.status=="widthReached");assert!(r.lo-2e-15<=z&&z<=r.hi+2e-15);assert!((r.estimate.unwrap()-z).abs()<=2e-12);assert_eq!(r.evaluations,r.trace.len()+2);},
 "Q"=>{let k=v[1].parse::<usize>().unwrap();let w=vecstr(v[2]);let z=v[3].parse::<f64>().unwrap();let r=adaptive_simpson(&|x|qf(k,x),w[0],w[1],1e-9,8193,20,1).unwrap();assert_eq!(r.status,"estimatedConverged");assert!((r.value.unwrap()-z).abs()<2e-9);assert!(r.estimated_error.unwrap()<=1e-9);assert_eq!(r.evaluations,4*r.accepted_panels+1);},
 _=>{let x=vecstr(v[1]);let y=vecstr(v[2]);let t=v[3].parse::<f64>().unwrap();let z=v[4].parse::<f64>().unwrap();let got=if v[0]=="B"{barycentric_interpolate(&x,&y,t).unwrap().value}else{piecewise_linear(&x,&y,t).unwrap().value};assert!((got-z).abs()<=2e-9*z.abs().max(1e-290),"{}: {} != {}",row,got,z);}
}}}
#[test]fn adverse(){
 let r=root_bracket(&|x|(x-0.5).powi(2),0.,1.,Method::Bisection,None,1e-10,0.,128).unwrap();assert_eq!(r.status,"noSignChange");assert!(!r.sign_bracket);
 let r=root_bracket(&|x|if x<0.3{-1.}else{1.},0.,1.,Method::Secant,None,1e-12,0.,128).unwrap();assert_eq!(r.status,"widthReached");assert_eq!(r.residual,Some(1.));
 let r=root_bracket(&|x|if x==1.{-1.}else{1.},1.,f64::from_bits(1_f64.to_bits()+1),Method::Bisection,None,0.,0.,128).unwrap();assert_eq!(r.status,"stagnated");assert_eq!(r.evaluations,2);
 let r=root_bracket(&|x|if x==0.5{f64::NAN}else{x-0.7},0.,1.,Method::Bisection,None,0.,0.,128).unwrap();assert_eq!(r.status,"invalidEvaluation");assert_eq!(r.trace.last().unwrap().fx,None);assert!(r.sign_bracket);
 let r=root_bracket(&|x|x*x-2.,0.,2.,Method::Newton,Some(&|_|0.),0.,0.,1).unwrap();assert_eq!(r.status,"iterationLimit");assert_eq!(r.trace[0].used,Method::Bisection);
 let q=adaptive_simpson(&|x|qf(5,x),0.,1.,1e-9,8193,20,0).unwrap();assert_eq!(q.status,"estimatedConverged");assert!(q.value.unwrap().abs()<1e-20);
 let q=adaptive_simpson(&|x|qf(5,x),0.,1.,1e-9,8193,20,1).unwrap();assert!((q.value.unwrap()-0.5).abs()<2e-9);
 let q=adaptive_simpson(&f64::exp,0.,1.,1e-15,3,20,0).unwrap();assert_eq!(q.status,"evaluationLimit");assert_eq!(q.estimated_error,None);assert_eq!(q.unresolved_panels,1);
 assert_eq!(adaptive_simpson(&f64::exp,0.,1.,1e-15,8193,0,0).unwrap().status,"depthLimit");
 let q=adaptive_simpson(&|x|x,1e16,1e16+6.,1e-8,8193,20,0).unwrap();assert_eq!(q.status,"stagnated");assert_eq!(q.value,None);
 assert_eq!(adaptive_simpson(&|x|if x==0.25{f64::NAN}else{1.},0.,1.,1e-8,8193,20,0).unwrap().status,"invalidEvaluation");
 let q=adaptive_simpson(&|_|1.,1.,1.,1e-8,8193,20,0).unwrap();assert_eq!(q.value,Some(0.));assert_eq!(q.evaluations,0);
 let y=[1e100,-3.333333333333333e99];assert_eq!(piecewise_linear(&[0.,4.],&y,3.).unwrap().value,1.2141680576410807e83);assert_eq!(barycentric_interpolate(&[0.,4.],&y,3.).unwrap().value,1.2141680576410807e83);
 assert_eq!(piecewise_linear(&[0.,1.],&[-1.,1.],0.5).unwrap().value,0.);assert_eq!(barycentric_interpolate(&[0.,1.],&[-1.,1.],0.5).unwrap().value,0.);
 assert!(piecewise_linear(&[0.,1e100],&[0.,1e100],f64::from_bits(1)).is_err());assert!(barycentric_interpolate(&[0.,1e100],&[0.,1e100],f64::from_bits(1)).is_err());
 assert!(barycentric_interpolate(&[0.,1e-10,1.],&[1.,2.,3.],0.5).is_err());assert!(barycentric_interpolate(&[0.,1.,2.],&[-1.,1.,3.],0.5).is_err());
 assert!(piecewise_linear(&[0.,0.],&[1.,2.],0.).is_err());assert!(barycentric_interpolate(&[0.,0.],&[1.,2.],0.).is_err());assert!(adaptive_simpson(&|x|x,0.,1.,1e-8,2,20,0).is_err());
}}
