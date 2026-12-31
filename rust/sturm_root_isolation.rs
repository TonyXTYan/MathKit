//! Exact bounded primitive Sturm chain, distinct root count and dyadic isolation.
type Poly=Vec<i128>;pub type Rational=(i128,i128);type Res<T>=Result<T,&'static str>;const CAP:i128=1<<35;
#[derive(Debug,Clone)]pub struct Metadata{pub square_free_coefficients:Poly,pub gcd_coefficients:Poly,pub gcd_degree:usize,pub sturm_chain:Vec<Poly>,pub distinct_roots:bool}
#[derive(Debug,Clone)]pub struct Count{pub left:Rational,pub right:Rational,pub left_limit_signs:Vec<i8>,pub right_limit_signs:Vec<i8>,pub left_variation:usize,pub right_variation:usize,pub open_count:usize,pub left_root:bool,pub right_root:bool,pub closed_count:usize}
#[derive(Debug,Clone)]pub struct RootCount{pub metadata:Metadata,pub count:Count,pub certificate_valid:bool}
#[derive(Debug,Clone)]pub struct Point{pub point:Rational,pub multiplicity:usize}
#[derive(Debug,Clone)]pub struct Interval{pub count:Count,pub depth:usize,pub status:&'static str}
#[derive(Debug,Clone)]pub struct Isolation{pub metadata:Metadata,pub count:Count,pub depth:usize,pub visited:usize,pub points:Vec<Point>,pub intervals:Vec<Interval>,pub status:&'static str,pub certificate_valid:bool}
struct Prepared{original:Poly,sf:Poly,g:Poly,chain:Vec<Poly>}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let t=a%b;a=b;b=t}a}
fn q(a:i128,b:i128)->Rational{let d=gcd(a,b);(a/d,b/d)}
fn zero(p:&Poly)->bool{p.len()==1&&p[0]==0}
fn trim(mut p:Poly)->Poly{while p.len()>1&&*p.last().unwrap()==0{p.pop();}p}
fn prim(p:Poly,positive:bool)->Res<Poly>{let mut p=trim(p);if zero(&p){return Ok(p)}let g=p.iter().fold(0,|d,v|gcd(d,*v));let s=if positive&&*p.last().unwrap()<0{-1}else{1};for v in &mut p{*v=*v/g*s;if v.abs()>CAP{return Err("primitive coefficient cap exceeded")}}Ok(p)}
fn poly(p:&[i64])->Res<Poly>{if !(1..=5).contains(&p.len())||p.iter().any(|x|!(-1000..=1000).contains(x)){return Err("bounded polynomial")}let c=trim(p.iter().map(|x|*x as i128).collect());if zero(&c){Err("zero polynomial")}else{Ok(c)}}
fn deriv(p:&Poly)->Poly{if p.len()==1{vec![0]}else{p.iter().enumerate().skip(1).map(|(i,v)|i as i128*v).collect()}}
fn prem(a:&Poly,b:&Poly)->Res<Poly>{if zero(b){return Err("zero pseudo divisor")}let mut r=prim(a.clone(),false)?;let l=*b.last().unwrap();let mut steps=0;
 while !zero(&r)&&r.len()>=b.len(){let k=r.len()-b.len();let t=*r.last().unwrap();let mut out:Poly=r.iter().map(|v|l.abs()*v).collect();for(j,v)in b.iter().enumerate(){out[j+k]-=l.signum()*t*v}let v=prim(out,false)?;if !zero(&v)&&v.len()>=r.len(){return Err("pseudo degree failure")}r=v;steps+=1;if steps>5{return Err("pseudo fuel")}}Ok(r)}
fn gcd_poly(a:Poly,b:Poly)->Res<Poly>{let mut a=prim(a,true)?;let mut b=prim(b,true)?;let mut steps=0;while !zero(&b){let r=prim(prem(&a,&b)?,true)?;a=b;b=r;steps+=1;if steps>5{return Err("gcd fuel")}}Ok(a)}
fn quot(a:&Poly,b:&Poly)->Res<Poly>{let mut r=a.clone();let mut out=vec![0;a.len().saturating_sub(b.len())+1];let l=*b.last().unwrap();let mut steps=0;
 while !zero(&r)&&r.len()>=b.len(){let k=r.len()-b.len();let t=*r.last().unwrap();if t%l!=0{return Err("nonintegral quotient")}let v=t/l;out[k]=v;for(j,x)in b.iter().enumerate(){r[j+k]-=v*x}r=trim(r);if r.iter().any(|x|x.abs()>CAP){return Err("square-free quotient intermediate cap exceeded")}steps+=1;if steps>5{return Err("quotient fuel")}}
 if !zero(&r){return Err("square-free remainder nonzero")}prim(out,true)}
fn prepare(c:&[i64])->Res<Prepared>{let original=poly(c)?;let p=prim(original.clone(),true)?;let g=gcd_poly(p.clone(),deriv(&p))?;let sf=quot(&p,&g)?;let mut chain=vec![sf.clone()];
 if sf.len()>1{chain.push(prim(deriv(&sf),false)?);while chain.last().unwrap().len()>1{let n=chain.len();let r=prem(&chain[n-2],&chain[n-1])?;if zero(&r){return Err("unexpected zero Sturm member")}chain.push(prim(r.iter().map(|v|-v).collect(),false)?);if chain.len()>5{return Err("Sturm fuel")}}}Ok(Prepared{original,sf,g,chain})}
fn eval(p:&Poly,n:i128,d:i128)->i128{let mut v=*p.last().unwrap();let mut power=d;for c in p[..p.len()-1].iter().rev(){v=v*n+c*power;power*=d}v}
fn side(p:&Poly,n:i128,d:i128,side:i8)->Res<i8>{let mut p=p.clone();let mut k=0;let mut v=eval(&p,n,d);while v==0{p=deriv(&p);k+=1;if zero(&p)||k>4{return Err("zero Sturm member")}v=eval(&p,n,d)}Ok(v.signum() as i8*if side<0&&k%2==1{-1}else{1})}
fn variation(chain:&[Poly],n:i128,d:i128,s:i8)->Res<(Vec<i8>,usize)>{let signs=chain.iter().map(|p|side(p,n,d,s)).collect::<Res<Vec<_>>>()?;let v=signs.windows(2).filter(|a|a[0]!=a[1]).count();Ok((signs,v))}
fn endpoint(n:i64,d:i64)->Res<(i128,i128)>{if !(1..=65536).contains(&d)||!(-1048576..=1048576).contains(&n)||n.abs()>16*d{return Err("bounded endpoint")}Ok((n as i128,d as i128))}
fn count(p:&Prepared,l:i128,ld:i128,r:i128,rd:i128)->Res<Count>{
 if l*rd>=r*ld{return Err("strict endpoint order")}let(ls,lv)=variation(&p.chain,l,ld,1)?;let(rs,rv)=variation(&p.chain,r,rd,-1)?;let op=lv.checked_sub(rv).ok_or("negative Sturm count")?;let left=eval(&p.sf,l,ld)==0;let right=eval(&p.sf,r,rd)==0;let cl=op+left as usize+right as usize;if cl>p.sf.len()-1{return Err("count invariant")}
 Ok(Count{left:q(l,ld),right:q(r,rd),left_limit_signs:ls,right_limit_signs:rs,left_variation:lv,right_variation:rv,open_count:op,left_root:left,right_root:right,closed_count:cl})
}
fn metadata(p:&Prepared)->Metadata{Metadata{square_free_coefficients:p.sf.clone(),gcd_coefficients:p.g.clone(),gcd_degree:p.g.len()-1,sturm_chain:p.chain.clone(),distinct_roots:true}}
pub fn sturm_root_count(c:&[i64],ln:i64,ld:i64,rn:i64,rd:i64)->Res<RootCount>{let p=prepare(c)?;let(l,ld)=endpoint(ln,ld)?;let(r,rd)=endpoint(rn,rd)?;Ok(RootCount{metadata:metadata(&p),count:count(&p,l,ld,r,rd)?,certificate_valid:true})}
fn point(p:&Prepared,n:i128,d:i128)->Res<Point>{let mut a=p.original.clone();let mut k=0;while eval(&a,n,d)==0{a=deriv(&a);k+=1;if zero(&a)||k>4{return Err("multiplicity fuel")}}Ok(Point{point:q(n,d),multiplicity:k})}
fn visit(p:&Prepared,a:i128,b:i128,d:i128,level:usize,target:usize,c:Count,visited:&mut usize,points:&mut Vec<Point>,intervals:&mut Vec<Interval>)->Res<()>{
 if c.open_count==0{return Ok(())}*visited+=1;if *visited>4*(target+1){return Err("isolation fuel")}
 if level==target{intervals.push(Interval{status:if c.open_count==1{"isolated"}else{"unresolved-cluster"},count:c,depth:level});return Ok(())}
 let m=a+b;let den=2*d;let lo=2*a;let hi=2*b;let cl=count(p,lo,den,m,den)?;let cr=count(p,m,den,hi,den)?;let mid=cl.right_root;
 if mid!=cr.left_root||cl.open_count+cr.open_count+mid as usize!=c.open_count{return Err("split conservation failure")}
 visit(p,lo,m,den,level+1,target,cl,visited,points,intervals)?;if mid{points.push(point(p,m,den)?)}visit(p,m,hi,den,level+1,target,cr,visited,points,intervals)
}
pub fn isolate_sturm_roots(c:&[i64],left:i64,right:i64,depth:usize)->Res<Isolation>{
 if !(-16..=16).contains(&left)||!(-16..=16).contains(&right)||!(1..=16).contains(&depth){return Err("bounded isolation domain")}
 let p=prepare(c)?;let(l,r)=(left as i128,right as i128);let root=count(&p,l,1,r,1)?;let(mut points,mut intervals,mut visited)=(Vec::new(),Vec::new(),0);
 if root.left_root{points.push(point(&p,l,1)?)}visit(&p,l,r,1,0,depth,root.clone(),&mut visited,&mut points,&mut intervals)?;if root.right_root{points.push(point(&p,r,1)?)}
 if points.len()+intervals.iter().map(|i|i.count.open_count).sum::<usize>()!=root.closed_count{return Err("isolation conservation failure")}
 let status=if intervals.iter().any(|i|i.count.open_count>1){"unresolved-clusters"}else{"isolated"};
 Ok(Isolation{metadata:metadata(&p),count:root,depth,visited,points,intervals,status,certificate_valid:true})
}
#[cfg(test)]mod tests{
use super::*;
fn parse(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
fn rat(s:&str)->(i64,i64){let mut p=s.split('/').map(|v|v.parse().unwrap());(p.next().unwrap(),p.next().unwrap())}
fn csv<T:ToString>(p:&[T])->String{p.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")}
fn rp(p:Rational)->String{format!("{}/{}",p.0,p.1)}
#[test]fn exact_fixtures(){
for line in include_str!("../tests/fixtures/sturm-root-isolation.tsv").lines(){
let f:Vec<_>=line.split('|').collect();let c=parse(f[1]);
if f[0]=="c"{let(l,ld)=rat(f[2]);let(r,rd)=rat(f[3]);let v=sturm_root_count(&c,l,ld,r,rd).unwrap();let m=v.metadata;let z=v.count;
assert_eq!(vec![csv(&m.square_free_coefficients),csv(&m.gcd_coefficients),m.sturm_chain.iter().map(|p|csv(p)).collect::<Vec<_>>().join(";"),csv(&z.left_limit_signs),csv(&z.right_limit_signs),csv(&[z.left_variation,z.right_variation,z.open_count,z.left_root as usize,z.right_root as usize,z.closed_count])],f[4..].iter().map(|s|s.to_string()).collect::<Vec<_>>(),"{}",line);
}else{let v=isolate_sturm_roots(&c,f[2].parse().unwrap(),f[3].parse().unwrap(),f[4].parse().unwrap()).unwrap();
assert_eq!(v.count.closed_count,f[5].parse::<usize>().unwrap());assert_eq!(v.points.iter().map(|x|format!("{}:{}",rp(x.point),x.multiplicity)).collect::<Vec<_>>().join(";"),f[6]);assert_eq!(v.intervals.iter().map(|x|format!("{}:{}:{}",rp(x.count.left),rp(x.count.right),x.count.open_count)).collect::<Vec<_>>().join(";"),f[7]);}
}}
#[test]fn guards(){assert_eq!(isolate_sturm_roots(&[1,-1000,1000],0,2,1).unwrap().status,"unresolved-clusters");assert!(sturm_root_count(&[0],0,1,1,1).is_err());assert!(sturm_root_count(&[1],i64::MIN,1,1,1).is_err());assert!(sturm_root_count(&[1],0,0,1,1).is_err());assert!(isolate_sturm_roots(&[1],0,1,17).is_err());}
}
