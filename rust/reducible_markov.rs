//! Exact bounded reducible finite Markov chains (integer weights).
#[path="exact_linear.rs"] mod exact_linear;
type R<T> = Result<T,&'static str>;
const ERR:&str="rational capacity exceeded";
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
struct Q(i128,i128);
fn gcd(mut a:i128, mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t;}a}
impl Q{
 const Z:Self=Self(0,1); const O:Self=Self(1,1);
 fn new(a:i128,b:i128)->R<Self>{if b<=0||a<0{return Err(ERR)}let g=gcd(a,b);Ok(Self(a/g,b/g))}
 fn i(a:i64)->R<Self>{Self::new(a as i128,1)}
 fn add(self,b:Self)->R<Self>{let g=gcd(self.1,b.1);Self::new(self.0.checked_mul(b.1/g).and_then(|v|v.checked_add(b.0.checked_mul(self.1/g)?)).ok_or(ERR)?,self.1.checked_mul(b.1/g).ok_or(ERR)?)}
 fn mul(self,b:Self)->R<Self>{let g=gcd(self.0,b.1);let h=gcd(b.0,self.1);Self::new((self.0/g).checked_mul(b.0/h).ok_or(ERR)?,(self.1/h).checked_mul(b.1/g).ok_or(ERR)?)}
 fn parse(s:&str)->R<Self>{let mut p=s.split('/');let a=p.next().ok_or(ERR)?.parse().map_err(|_|ERR)?;let b=p.next().unwrap_or("1").parse().map_err(|_|ERR)?;Self::new(a,b)}
 fn text(self)->String{if self.1==1{self.0.to_string()}else{format!("{}/{}",self.0,self.1)}}
}
fn sum(mut it:impl Iterator<Item=Q>)->R<Q>{it.try_fold(Q::Z,|a,b|a.add(b))}
fn dot(a:&[Q],b:&[Q])->R<Q>{let mut v=Q::Z;for (&x,&y) in a.iter().zip(b){v=v.add(x.mul(y)?)?;}Ok(v)}
fn texts(v:&[Q])->Vec<String>{v.iter().map(|q|q.text()).collect()}
fn rows(v:&[Vec<Q>])->Vec<Vec<String>>{v.iter().map(|r|texts(r)).collect()}
fn read(w:&[Vec<i64>],initial:Option<&[i64]>)->R<(Vec<i64>,i64,Vec<Q>,Vec<Vec<Q>>)>{
 let n=w.len();if !(1..=6).contains(&n)||w.iter().any(|r|r.len()!=n||r.iter().any(|x|!(0..=16).contains(x))){return Err("matrix shape/weight")}
 let s:Vec<i64>=w.iter().map(|r|r.iter().sum()).collect();if s.contains(&0){return Err("zero transition row")}
 let uniform=vec![1;n];let m=initial.unwrap_or(&uniform);
 if m.len()!=n||m.iter().any(|x|!(0..=16).contains(x)){return Err("initial shape/weight")}
 let ms=m.iter().sum::<i64>();if ms==0{return Err("zero initial weight")}
 Ok((s.clone(),ms,m.iter().map(|&x|Q::new(x as i128,ms as i128)).collect::<R<_>>()?,w.iter().enumerate().map(|(i,r)|r.iter().map(|&x|Q::new(x as i128,s[i] as i128)).collect()).collect::<R<_>>()?))
}
#[derive(Debug,PartialEq,Eq)] pub struct Class{pub states:Vec<usize>,pub closed:bool,pub period:Option<usize>}
#[derive(Debug,PartialEq,Eq)] pub struct Markov{
 pub reachability:Vec<Vec<bool>>,pub paths:Vec<Vec<Option<Vec<usize>>>>,pub classes:Vec<Class>,pub closed_class_indices:Vec<usize>,pub transient_states:Vec<usize>,pub transition:Vec<Vec<String>>,pub initial_distribution:Vec<String>,pub stationary_basis:Vec<Vec<String>>,pub absorption:Vec<Vec<String>>,pub expected_steps_to_closed:Vec<String>,pub class_weights:Vec<String>,pub stationary_mixture:Vec<String>,pub pointwise_convergence_guaranteed:bool,pub solve_count:usize,pub certificate_valid:bool
}
fn unique(a:&[Vec<i64>],b:&[i64])->R<Vec<Q>>{let v=exact_linear::exact_linear_system(a,b)?;if v.rank!=a.len()||!v.kernel.is_empty(){return Err("nonunique")};v.particular.ok_or("inconsistent")?.iter().map(|s|Q::parse(s)).collect()}
fn stationary(p:&[Vec<Q>],v:&[Q])->R<bool>{if sum(v.iter().copied())?!=Q::O{return Ok(false)}for j in 0..v.len(){let col:Vec<Q>=p.iter().map(|r|r[j]).collect();if dot(v,&col)?!=v[j]{return Ok(false)}}Ok(true)}
pub fn reducible_markov(w:&[Vec<i64>],initial:Option<&[i64]>)->R<Markov>{
 let (s,_,mu,p)=read(w,initial)?;let n=w.len();let mut reach:Vec<Vec<bool>>=(0..n).map(|i|(0..n).map(|j|i==j||w[i][j]>0).collect()).collect();
 for k in 0..n{for i in 0..n{for j in 0..n{reach[i][j]|=reach[i][k]&&reach[k][j];}}}
 let mut paths=vec![vec![None;n];n];for i in 0..n{let mut q=vec![i];paths[i][i]=Some(vec![i]);let mut k=0;while k<q.len(){let u=q[k];k+=1;for v in 0..n{if w[u][v]>0&&paths[i][v].is_none(){let mut t=paths[i][u].clone().unwrap();t.push(v);paths[i][v]=Some(t);q.push(v);}}}if (0..n).any(|j|reach[i][j]!=paths[i][j].is_some()){return Err("reach certificate")}}
 let mut classes=vec![];let mut seen=vec![false;n];let mut ci=vec![];let mut tr:Vec<usize>=vec![];
 for i in 0..n{if seen[i]{continue}let st:Vec<usize>=(0..n).filter(|&j|reach[i][j]&&reach[j][i]).collect();for &j in &st{seen[j]=true;}let closed=st.iter().all(|&u|(0..n).all(|v|w[u][v]==0||st.contains(&v)));
 let period=if closed{let mut g=0;for &u in &st{for &v in &st{if w[u][v]>0{g=gcd(g,paths[i][u].as_ref().unwrap().len() as i128+1-paths[i][v].as_ref().unwrap().len() as i128);}}}if g==0{return Err("period certificate")}ci.push(classes.len());Some(g as usize)}else{tr.extend(&st);None};classes.push(Class{states:st,closed,period});}tr.sort_unstable();
 let c=ci.len();let mut count=0;let mut basis=vec![];
 for &idx in &ci{let st=&classes[idx].states;let m=st.len();let a:Vec<Vec<i64>>=st.iter().enumerate().map(|(r,&i)|st.iter().map(|&j|if r==m-1{s[j]}else{w[j][i]-if i==j{s[i]}else{0}}).collect()).collect();let mut b=vec![0;m];b[m-1]=1;let v=unique(&a,&b)?;count+=1;let mut pi=vec![Q::Z;n];for (&i,x) in st.iter().zip(v){pi[i]=x.mul(Q::i(s[i])?)?;}if !stationary(&p,&pi)?||st.iter().any(|&i|pi[i]==Q::Z){return Err("stationary certificate")}basis.push(pi);}
 let mut h=vec![vec![Q::Z;c];n];let mut time=vec![Q::Z;n];for (j,&idx) in ci.iter().enumerate(){for &i in &classes[idx].states{h[i][j]=Q::O;}}
 if !tr.is_empty(){let a:Vec<Vec<i64>>=tr.iter().map(|&i|tr.iter().map(|&j|if i==j{s[i]-w[i][j]}else{-w[i][j]}).collect()).collect();
 for (j,&idx) in ci.iter().enumerate(){let b:Vec<i64>=tr.iter().map(|&i|classes[idx].states.iter().map(|&v|w[i][v]).sum()).collect();let x=unique(&a,&b)?;count+=1;for (&i,v) in tr.iter().zip(x){h[i][j]=v;}}
 let x=unique(&a,&tr.iter().map(|&i|s[i]).collect::<Vec<_>>())?;count+=1;for (&i,v) in tr.iter().zip(x){time[i]=v;}}
 for i in 0..n{if sum(h[i].iter().copied())?!=Q::O{return Err("absorption mass")}for (j,&idx) in ci.iter().enumerate(){let col:Vec<Q>=h.iter().map(|r|r[j]).collect();if dot(&p[i],&col)?!=h[i][j]||(h[i][j]!=Q::Z)!=reach[i][classes[idx].states[0]]{return Err("absorption certificate")}}}
 for &i in &tr{if dot(&p[i],&time)?.add(Q::O)?!=time[i]{return Err("time certificate")}}
 let alpha:Vec<Q>=(0..c).map(|j|dot(&mu,&h.iter().map(|r|r[j]).collect::<Vec<_>>())).collect::<R<_>>()?;
 let mix:Vec<Q>=(0..n).map(|i|dot(&alpha,&basis.iter().map(|r|r[i]).collect::<Vec<_>>())).collect::<R<_>>()?;
 if sum(alpha.iter().copied())?!=Q::O||!stationary(&p,&mix)?{return Err("mixture certificate")}
 let guarantee=ci.iter().enumerate().all(|(j,&idx)|alpha[j]==Q::Z||classes[idx].period==Some(1));
 Ok(Markov{reachability:reach,paths,classes,closed_class_indices:ci,transient_states:tr,transition:rows(&p),initial_distribution:texts(&mu),stationary_basis:rows(&basis),absorption:rows(&h),expected_steps_to_closed:texts(&time),class_weights:texts(&alpha),stationary_mixture:texts(&mix),pointwise_convergence_guaranteed:guarantee,solve_count:count,certificate_valid:true})
}
pub fn absorbing_walk(n:usize,left:i64,right:i64,start:usize)->R<Markov>{if !(2..=6).contains(&n)||!(1..=16).contains(&left)||!(1..=16).contains(&right)||start>=n{return Err("walk domain")}let mut w=vec![vec![0;n];n];w[0][0]=1;w[n-1][n-1]=1;for i in 1..n-1{w[i][i-1]=left;w[i][i+1]=right;}let mut m=vec![0;n];m[start]=1;reducible_markov(&w,Some(&m))}
#[derive(Debug,PartialEq,Eq)] pub struct Prefix{pub distributions:Vec<Vec<String>>,pub cesaro_average:Vec<String>,pub post_step_average:Vec<String>,pub steps:usize,pub common_row_denominator:String,pub certificate_valid:bool}
pub fn exact_markov_prefix(w:&[Vec<i64>],initial:&[i64],steps:usize)->R<Prefix>{let(s,ms,mu,p)=read(w,Some(initial))?;if !(1..=8).contains(&steps){return Err("steps domain")}let l=s.iter().fold(1i128,|a,&b|a/gcd(a,b as i128)*b as i128);
 let cap=(ms as i128).checked_mul(l.checked_pow(steps as u32).ok_or(ERR)?).and_then(|x|x.checked_mul(steps as i128)).ok_or(ERR)?;if cap>1i128<<110{return Err(ERR)}
 let n=w.len();let mut d=vec![mu];for _ in 0..steps{let v=(0..n).map(|j|dot(d.last().unwrap(),&p.iter().map(|r|r[j]).collect::<Vec<_>>())).collect::<R<Vec<_>>>()?;if sum(v.iter().copied())?!=Q::O{return Err("prefix mass")}d.push(v);}
 let avg=|r:&[Vec<Q>]|->R<Vec<String>>{(0..n).map(|j|Ok(sum(r.iter().map(|a|a[j]))?.mul(Q::new(1,steps as i128)?)?.text())).collect()};
 Ok(Prefix{distributions:rows(&d),cesaro_average:avg(&d[..steps])?,post_step_average:avg(&d[1..])?,steps,common_row_denominator:l.to_string(),certificate_valid:true})
}
#[cfg(test)]mod tests{use super::*;#[test]fn simple(){assert_eq!(absorbing_walk(6,2,1,1).unwrap().class_weights,vec!["30/31","1/31"]);let w=vec![vec![0,1,0,3],vec![0,0,1,0],vec![0,1,0,0],vec![0,0,0,1]];let m=[1,0,0,0];let a=reducible_markov(&w,Some(&m)).unwrap();assert_eq!(a.stationary_mixture,vec!["0","1/8","1/8","3/4"]);assert!(!a.pointwise_convergence_guaranteed);assert_eq!(exact_markov_prefix(&w,&m,2).unwrap().post_step_average,a.stationary_mixture);}}
#[cfg(test)]mod fixture_tests{
 use super::*;
 fn v(s:&str)->Vec<String>{if s.is_empty(){vec![]}else{s.split(',').map(str::to_owned).collect()}}
 fn ints(s:&str)->Vec<usize>{v(s).iter().map(|x|x.parse().unwrap()).collect()}
 fn rows(s:&str)->Vec<Vec<String>>{if s.is_empty(){vec![]}else{s.split(';').map(v).collect()}}
 #[test]fn oracle(){for line in include_str!("../tests/probability/reducible-markov-fixtures.txt").lines(){
 let f:Vec<_>=line.split('|').collect();let w:Vec<Vec<i64>>=rows(f[0]).iter().map(|r|r.iter().map(|x|x.parse().unwrap()).collect()).collect();
 let m:Vec<i64>=ints(f[1]).iter().map(|&x|x as i64).collect();let x=reducible_markov(&w,Some(&m)).unwrap();let y=exact_markov_prefix(&w,&m,f[2].parse().unwrap()).unwrap();
 assert_eq!(x.classes.iter().map(|z|format!("{}:{}",z.states.iter().map(|i|i.to_string()).collect::<Vec<_>>().join(","),z.period.unwrap_or(0))).collect::<Vec<_>>().join(";"),f[3]);
 assert_eq!(x.transient_states,ints(f[4]));assert_eq!(x.stationary_basis,rows(f[5]));assert_eq!(x.absorption,rows(f[6]));assert_eq!(x.expected_steps_to_closed,v(f[7]));assert_eq!(x.class_weights,v(f[8]));assert_eq!(x.stationary_mixture,v(f[9]));assert_eq!(x.pointwise_convergence_guaranteed,f[10]=="1");
 assert_eq!(y.distributions,rows(f[11]));assert_eq!(y.cesaro_average,v(f[12]));assert_eq!(y.post_step_average,v(f[13]));assert_eq!(y.common_row_denominator,f[14]);assert!(x.certificate_valid&&y.certificate_valid);
 }}
 #[test]fn domain(){for w in [vec![],vec![vec![0]],vec![vec![17]],vec![vec![-1]],vec![vec![1,0]]].iter(){assert!(reducible_markov(w,None).is_err())}assert!(exact_markov_prefix(&[vec![1]],&[1],9).is_err());assert!(reducible_markov(&[vec![1]],Some(&[0])).is_err());assert_eq!(absorbing_walk(6,2,1,1).unwrap().expected_steps_to_closed,vec!["0","78/31","141/31","174/31","147/31","0"]);}
}
#[cfg(test)] mod capacity_tests{use super::*;#[test]fn limit(){let w:Vec<Vec<i64>>=[89i64,83,79,73,71,67].iter().map(|&s|(0..6).map(|i|(s-16*i).max(0).min(16)).collect()).collect();assert!(exact_markov_prefix(&w,&[1;6],8).is_err());}}
