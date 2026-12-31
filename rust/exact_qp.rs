//! Exact bounded strictly convex box/simplex QP using #101 RREF.
#[path="exact_linear.rs"] mod exact_linear;
type R<T>=Result<T,&'static str>;const ERR:&str="rational capacity";
#[derive(Clone,Copy,Debug,PartialEq,Eq)]struct Q(i128,i128);
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t;}a}
impl Q{
 const Z:Self=Self(0,1);fn i(a:i64)->Self{Self(a as i128,1)}
 fn new(a:i128,b:i128)->R<Self>{if b<=0{return Err(ERR)}let g=gcd(a,b);Ok(Self(a/g,b/g))}
 fn add(self,b:Self)->R<Self>{let g=gcd(self.1,b.1);Self::new(self.0.checked_mul(b.1/g).and_then(|x|x.checked_add(b.0.checked_mul(self.1/g)?)).ok_or(ERR)?,self.1.checked_mul(b.1/g).ok_or(ERR)?)}
 fn neg(self)->R<Self>{Self::new(self.0.checked_neg().ok_or(ERR)?,self.1)}
 fn sub(self,b:Self)->R<Self>{self.add(b.neg()?)}
 fn mul(self,b:Self)->R<Self>{let g=gcd(self.0,b.1);let h=gcd(b.0,self.1);Self::new((self.0/g).checked_mul(b.0/h).ok_or(ERR)?,(self.1/h).checked_mul(b.1/g).ok_or(ERR)?)}
 fn cmp(self,b:Self)->R<std::cmp::Ordering>{Ok(self.0.checked_mul(b.1).ok_or(ERR)?.cmp(&b.0.checked_mul(self.1).ok_or(ERR)?))}
 fn text(self)->String{if self.1==1{self.0.to_string()}else{format!("{}/{}",self.0,self.1)}}
 fn parse(s:&str)->R<Self>{if s.len()>36{return Err(ERR)}let mut a=s.split('/');let n=a.next().ok_or(ERR)?.parse::<i128>().map_err(|_|ERR)?;let d=a.next().unwrap_or("1").parse::<i128>().map_err(|_|ERR)?;if a.next().is_some()||!(-10_000_000_000_000..=10_000_000_000_000).contains(&n)||!(1..=1_000_000_000).contains(&d){return Err(ERR)}let z=Self::new(n,d)?;if z.text()!=s{return Err("canonical rational string")}Ok(z)}
}
fn sum(mut a:impl Iterator<Item=Q>)->R<Q>{a.try_fold(Q::Z,|x,y|x.add(y))}
fn dot(a:&[i64],b:&[Q])->R<Q>{let mut v=Q::Z;for (&x,&y) in a.iter().zip(b){v=v.add(Q::i(x).mul(y)?)?;}Ok(v)}
fn texts(a:&[Q])->Vec<String>{a.iter().map(|x|x.text()).collect()}
struct Problem<'a>{n:usize,a:&'a[Vec<i64>],b:&'a[i64],margin:i64}
fn integer(x:i64,a:i64,b:i64)->R<i64>{if !(a..=b).contains(&x){return Err("bounded integer")}Ok(x)}
fn problem<'a>(a:&'a[Vec<i64>],b:&'a[i64])->R<Problem<'a>>{
 let n=a.len();if !(1..=5).contains(&n)||b.len()!=n||b.iter().any(|x|!(-64..=64).contains(x))||a.iter().any(|r|r.len()!=n||r.iter().any(|x|!(-16..=16).contains(x))){return Err("matrix/bounds")}
 if !(0..n).all(|i|(0..n).all(|j|a[i][j]==a[j][i])){return Err("symmetric matrix required")}
 let margin=(0..n).map(|i|a[i][i]-(0..n).filter(|&j|i!=j).map(|j|a[i][j].abs()).sum::<i64>()).min().unwrap();
 if margin<=0{return Err("strict positive Gershgorin margin required")}Ok(Problem{n,a,b,margin})
}
fn bounds(p:&Problem,l:&[i64],h:&[i64])->R<Option<usize>>{if l.len()!=p.n||h.len()!=p.n||l.iter().chain(h).any(|x|!(-8..=8).contains(x)){return Err("bounds shape")}Ok((0..p.n).find(|&i|l[i]>h[i]))}
fn capacity(v:&[Q])->R<()>{let mut l=1;for &Q(_,d) in v{l=l/gcd(l,d)*d;if l>1_000_000_000{return Err("common denominator capacity")}}Ok(())}
fn candidate(x:&[&str],n:usize)->R<Vec<Q>>{if x.len()!=n{return Err("candidate shape")}let v=x.iter().map(|s|Q::parse(s)).collect::<R<Vec<_>>>()?;if v.iter().any(|z|z.0.abs()>64*z.1){return Err("candidate magnitude capacity")}capacity(&v)?;Ok(v)}
fn unique(a:&[Vec<i64>],b:&[i64])->R<Vec<Q>>{if a.is_empty(){return Ok(vec![])}let r=exact_linear::exact_linear_system(a,b)?;if r.rank!=a.len()||!r.kernel.is_empty(){return Err("unique KKT system expected")}r.particular.ok_or("inconsistent")?.iter().map(|s|Q::parse(s)).collect()}
fn gradient(p:&Problem,x:&[Q])->R<Vec<Q>>{(0..p.n).map(|i|dot(&p.a[i],x)?.add(Q::i(p.b[i]))).collect()}
#[derive(Debug,PartialEq,Eq)]pub struct Certificate{pub certificate_valid:bool,pub feasible:bool,pub stationary:bool,pub convexity_margin:i64,pub x:Vec<String>,pub gradient:Vec<String>,pub active_state:Vec<&'static str>,pub objective:String,pub quadratic_energy:String,pub linear_energy:String}
fn cert(p:&Problem,x:&[Q],g:&[Q],feasible:bool,stationary:bool,state:Vec<&'static str>)->R<Certificate>{
 let lin=dot(p.b,x)?;let mut quad=Q::Z;for i in 0..p.n{quad=quad.add(x[i].mul(g[i].sub(Q::i(p.b[i]))?)?)?}quad=quad.mul(Q(1,2))?;
 Ok(Certificate{certificate_valid:feasible&&stationary,feasible,stationary,convexity_margin:p.margin,x:texts(x),gradient:texts(g),active_state:state,objective:quad.add(lin)?.text(),quadratic_energy:quad.text(),linear_energy:lin.text()})
}
#[derive(Debug,PartialEq,Eq)]pub struct BoxCertificate{pub certificate:Certificate,pub lower_multipliers:Vec<String>,pub upper_multipliers:Vec<String>}
fn box_check(p:&Problem,l:&[i64],h:&[i64],x:&[Q])->R<BoxCertificate>{
 let g=gradient(p,x)?;let mut feasible=true;let mut stationary=true;let mut ls=vec![];let mut us=vec![];let mut state=vec![];
 for i in 0..p.n{let low=Q::i(l[i]);let high=Q::i(h[i]);let at_l=x[i]==low;let at_u=x[i]==high;if x[i].cmp(low)?.is_lt()||x[i].cmp(high)?.is_gt(){feasible=false}
 state.push(if at_l&&at_u{"fixed"}else if at_l{"lower"}else if at_u{"upper"}else{"free"});
 let gl=if at_l&&g[i].0>0{g[i]}else{Q::Z};let gu=if at_u&&g[i].0<0{g[i].neg()?}else{Q::Z};ls.push(gl);us.push(gu);
 if g[i].sub(gl)?.add(gu)?!=Q::Z||gl.mul(x[i].sub(low)?)?!=Q::Z||gu.mul(high.sub(x[i])?)?!=Q::Z{stationary=false}
 }
 Ok(BoxCertificate{certificate:cert(p,x,&g,feasible,stationary,state)?,lower_multipliers:texts(&ls),upper_multipliers:texts(&us)})
}
#[derive(Debug,PartialEq,Eq)]pub struct SimplexCertificate{pub certificate:Certificate,pub lambda:String,pub nonnegative_multipliers:Vec<String>}
fn simplex_check(p:&Problem,mass:i64,x:&[Q],lambda:Option<Q>)->R<SimplexCertificate>{
 let g=gradient(p,x)?;let feasible=mass>=0&&x.iter().all(|v|v.0>=0)&&sum(x.iter().copied())?==Q::i(mass);
 let lam=match lambda{Some(z)=>z,None=>{if let Some(k)=x.iter().position(|v|v.0>0){g[k].neg()?}else{let mut min=g[0];for &v in &g[1..]{if v.cmp(min)?.is_lt(){min=v}}min.neg()?}}};
 let mu=g.iter().map(|&v|v.add(lam)).collect::<R<Vec<_>>>()?;let mut stationary=true;for (i,&v) in mu.iter().enumerate(){if v.0<0||v.mul(x[i])?!=Q::Z{stationary=false}}
 let state=x.iter().map(|v|if v.0==0{"zero"}else if v.0>0{"positive"}else{"negative"}).collect();
 Ok(SimplexCertificate{certificate:cert(p,x,&g,feasible,stationary,state)?,lambda:lam.text(),nonnegative_multipliers:texts(&mu)})
}
pub fn box_quadratic_certificate(a:&[Vec<i64>],b:&[i64],l:&[i64],h:&[i64],x:&[&str])->R<BoxCertificate>{let p=problem(a,b)?;bounds(&p,l,h)?;box_check(&p,l,h,&candidate(x,p.n)?)}
pub fn simplex_quadratic_certificate(a:&[Vec<i64>],b:&[i64],mass:i64,x:&[&str],lambda:Option<&str>)->R<SimplexCertificate>{let p=problem(a,b)?;integer(mass,-16,16)?;let v=candidate(x,p.n)?;let lam=lambda.map(Q::parse).transpose()?;if let Some(z)=lam{if z.0.abs()>10_000*z.1{return Err("lambda magnitude capacity")}let mut xs=v.clone();xs.push(z);capacity(&xs)?}simplex_check(&p,mass,&v,lam)}
#[derive(Debug,PartialEq,Eq)]pub enum BoxProgram{Infeasible{index:usize,convexity_margin:i64,certificate_valid:bool},Optimal{patterns_checked:usize,systems_solved:usize,search_pattern:Vec<&'static str>,result:BoxCertificate}}
pub fn box_quadratic_program(a:&[Vec<i64>],b:&[i64],l:&[i64],h:&[i64])->R<BoxProgram>{
 let p=problem(a,b)?;if let Some(index)=bounds(&p,l,h)?{return Ok(BoxProgram::Infeasible{index,convexity_margin:p.margin,certificate_valid:true})}
 let movable:Vec<usize>=(0..p.n).filter(|&i|l[i]<h[i]).collect();let mut solves=0;
 for code in 0..3usize.pow(movable.len() as u32){let mut word=code;let mut state=vec!["fixed";p.n];let mut fixed=l.to_vec();let mut free=vec![];
  for &i in &movable{let digit=word%3;word/=3;state[i]=["free","lower","upper"][digit];if digit==0{free.push(i)}else if digit==2{fixed[i]=h[i]}}
  let mut x:Vec<Q>=fixed.iter().map(|&v|Q::i(v)).collect();
  if !free.is_empty(){let a:Vec<Vec<i64>>=free.iter().map(|&i|free.iter().map(|&j|p.a[i][j]).collect()).collect();let rhs:Vec<i64>=free.iter().map(|&i|-p.b[i]-(0..p.n).filter(|&j|state[j]!="free").map(|j|p.a[i][j]*fixed[j]).sum::<i64>()).collect();let v=unique(&a,&rhs)?;solves+=1;for (&i,z) in free.iter().zip(v){x[i]=z}}
  let c=box_check(&p,l,h,&x)?;if c.certificate.certificate_valid{return Ok(BoxProgram::Optimal{patterns_checked:code+1,systems_solved:solves,search_pattern:state,result:c})}
 }
 Err("no KKT candidate")
}
#[derive(Debug,PartialEq,Eq)]pub enum SimplexProgram{Infeasible{convexity_margin:i64,certificate_valid:bool},Optimal{patterns_checked:usize,systems_solved:usize,search_support:Vec<usize>,result:SimplexCertificate}}
pub fn simplex_quadratic_program(a:&[Vec<i64>],b:&[i64],mass:i64)->R<SimplexProgram>{
 let p=problem(a,b)?;integer(mass,-16,16)?;
 if mass<0{return Ok(SimplexProgram::Infeasible{convexity_margin:p.margin,certificate_valid:true})}
 if mass==0{let c=simplex_check(&p,mass,&vec![Q::Z;p.n],None)?;if !c.certificate.certificate_valid{return Err("zero mass certificate")}return Ok(SimplexProgram::Optimal{patterns_checked:1,systems_solved:0,search_support:vec![],result:c})}
 for mask in 1..(1usize<<p.n){let free:Vec<usize>=(0..p.n).filter(|&i|mask&(1<<i)!=0).collect();let m=free.len();
  let mut a:Vec<Vec<i64>>=free.iter().map(|&i|{let mut r=free.iter().map(|&j|p.a[i][j]).collect::<Vec<_>>();r.push(1);r}).collect();let mut row=vec![1;m];row.push(0);a.push(row);let mut rhs:Vec<i64>=free.iter().map(|&i|-p.b[i]).collect();rhs.push(mass);
  let v=unique(&a,&rhs)?;let mut x=vec![Q::Z;p.n];for (&i,&z) in free.iter().zip(&v){x[i]=z}let c=simplex_check(&p,mass,&x,Some(v[m]))?;if c.certificate.certificate_valid{return Ok(SimplexProgram::Optimal{patterns_checked:mask,systems_solved:mask,search_support:free,result:c})}
 }
 Err("no KKT candidate")
}
#[cfg(test)]mod tests{use super::*;#[test]fn examples(){let a=vec![vec![2,1],vec![1,2]];match box_quadratic_program(&a,&[-5,1],&[0,0],&[1,4]).unwrap(){BoxProgram::Optimal{result,..}=>assert_eq!(result.certificate.x,vec!["1","0"]),_=>panic!()};match simplex_quadratic_program(&a,&[-5,1],2).unwrap(){SimplexProgram::Optimal{result,..}=>assert_eq!(result.lambda,"1"),_=>panic!()};}}
#[cfg(test)]mod oracle_tests{
 use super::*;
 fn vals(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn strings(s:&str)->Vec<String>{s.split(',').map(str::to_owned).collect()}
 fn cert(c:&Certificate,f:&[&str]){assert!(c.certificate_valid&&c.feasible&&c.stationary);assert_eq!(c.convexity_margin,f[6].parse::<i64>().unwrap());assert_eq!(c.x,strings(f[7]));assert_eq!(c.gradient,strings(f[8]));assert_eq!(c.active_state,strings(f[11]));assert_eq!(c.objective,f[12]);assert_eq!(c.quadratic_energy,f[13]);assert_eq!(c.linear_energy,f[14]);}
 #[test]fn references(){for s in [include_str!("../tests/numerical-analysis/exact-qp-fixtures-1.txt"),include_str!("../tests/numerical-analysis/exact-qp-fixtures-2.txt")].iter(){for line in s.lines(){
 let f:Vec<_>=line.split('|').collect();let a:Vec<Vec<i64>>=f[1].split(';').map(vals).collect();let b=vals(f[2]);
 if f[0]=="b"{let l=vals(f[3]);let h=vals(f[4]);match box_quadratic_program(&a,&b,&l,&h).unwrap(){
 BoxProgram::Infeasible{index,convexity_margin,certificate_valid}=>{assert_eq!(f[5],"infeasible");assert_eq!(index,f[18].parse::<usize>().unwrap());assert_eq!(convexity_margin,f[6].parse::<i64>().unwrap());assert!(certificate_valid)},
 BoxProgram::Optimal{patterns_checked,systems_solved,search_pattern,result}=>{assert_eq!(f[5],"optimal");cert(&result.certificate,&f);assert_eq!(result.lower_multipliers,strings(f[9]));assert_eq!(result.upper_multipliers,strings(f[10]));assert_eq!(patterns_checked,f[15].parse::<usize>().unwrap());assert_eq!(systems_solved,f[16].parse::<usize>().unwrap());assert_eq!(search_pattern,strings(f[17]));let x:Vec<_>=result.certificate.x.iter().map(String::as_str).collect();assert!(box_quadratic_certificate(&a,&b,&l,&h,&x).unwrap().certificate.certificate_valid);}
 }}
 else{let mass=f[3].parse::<i64>().unwrap();match simplex_quadratic_program(&a,&b,mass).unwrap(){
 SimplexProgram::Infeasible{convexity_margin,certificate_valid}=>{assert_eq!(f[5],"infeasible");assert_eq!(convexity_margin,f[6].parse::<i64>().unwrap());assert!(certificate_valid)},
 SimplexProgram::Optimal{patterns_checked,systems_solved,search_support,result}=>{assert_eq!(f[5],"optimal");cert(&result.certificate,&f);assert_eq!(result.lambda,f[9]);assert_eq!(result.nonnegative_multipliers,strings(f[10]));assert_eq!(patterns_checked,f[15].parse::<usize>().unwrap());assert_eq!(systems_solved,f[16].parse::<usize>().unwrap());assert_eq!(search_support,if f[17]=="_"{vec![]}else{vals(f[17]).iter().map(|&v|v as usize).collect()});let x:Vec<_>=result.certificate.x.iter().map(String::as_str).collect();assert!(simplex_quadratic_certificate(&a,&b,mass,&x,Some(&result.lambda)).unwrap().certificate.certificate_valid);}
 }}
 }}}
 #[test]fn guards(){let a=vec![vec![1,0],vec![0,1]];let b=[0,0];assert!(simplex_quadratic_certificate(&a,&b,1,&["1/2","1/2"],Some("-1/2")).unwrap().certificate.certificate_valid);for x in [["-1","2"],["1","1"],["0","1"]].iter(){assert!(!simplex_quadratic_certificate(&a,&b,1,x,None).unwrap().certificate.certificate_valid)}
 assert!(!simplex_quadratic_certificate(&a,&b,1,&["1/2","1/2"],Some("0")).unwrap().certificate.certificate_valid);
 for x in [["2/4","1/2"],["-0","1"],["65","0"],["1/999999937","1/999999929"]].iter(){assert!(simplex_quadratic_certificate(&a,&b,1,x,None).is_err())}
 assert!(simplex_quadratic_certificate(&a,&b,1,&["1/2","1/2"],Some("10001")).is_err());assert!(simplex_quadratic_certificate(&a,&b,1,&["1/999999937","0"],Some("1/999999929")).is_err());
 assert!(simplex_quadratic_program(&[vec![i64::MIN]],&[0],1).is_err());assert!(simplex_quadratic_program(&[vec![0]],&[0],1).is_err());}
}
