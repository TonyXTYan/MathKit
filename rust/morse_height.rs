// Restricted analytic height formula, exact integer classification.
const LIM:i64=10000;
#[derive(Debug,PartialEq)]
pub struct Point{pub id:&'static str,pub position:[f64;3],pub height:f64,pub hessian_signs:[i32;2],pub hessian_diagonal:[f64;2],pub index:usize,pub local_degree:i32}
#[derive(Debug,PartialEq)]
pub struct Circle{pub id:&'static str,pub center:[i64;3],pub radius:i64,pub height:i64,pub transverse_hessian:i64,pub transverse_index:usize}
#[derive(Debug,PartialEq)]
pub struct Height{pub surface:&'static str,pub kind:&'static str,pub morse:bool,pub critical_points:Vec<Point>,pub critical_circles:Vec<Circle>,pub levels:Vec<Vec<&'static str>>,pub index_sign_sum:Option<i32>,pub saddle_squared_difference:Option<i128>}
fn vector(a:[i64;3])->Result<[i64;3],&'static str>{if a.iter().any(|&x|x< -LIM||x>LIM){Err("bounded integer direction")}else{Ok(a)}}
fn point(id:&'static str,position:[f64;3],height:f64,hessian_signs:[i32;2],hessian_diagonal:[f64;2])->Point{
 let index=hessian_signs.iter().filter(|&&s|s<0).count();
 Point{id,position,height,hessian_signs,hessian_diagonal,index,local_degree:if index%2==0{1}else{-1}}
}
fn isolated(surface:&'static str,points:Vec<Point>,levels:Vec<Vec<&'static str>>,diff:Option<i128>)->Height{
 let sum=points.iter().map(|p|p.local_degree).sum();
 Height{surface,kind:"isolated",morse:true,critical_points:points,critical_circles:vec![],levels,index_sign_sum:Some(sum),saddle_squared_difference:diff}
}
fn constant(surface:&'static str)->Height{Height{surface,kind:"constant",morse:false,critical_points:vec![],critical_circles:vec![],levels:vec![],index_sign_sum:None,saddle_squared_difference:None}}
pub fn sphere_height(direction:[i64;3])->Result<Height,&'static str>{
 let[a,b,c]=vector(direction)?;let s2=a*a+b*b+c*c;
 if s2==0{return Ok(constant("sphere"))}
 let s=(s2 as f64).sqrt();let p=[a as f64/s,b as f64/s,c as f64/s];
 Ok(isolated("sphere",vec![point("min",[-p[0],-p[1],-p[2]],-s,[1,1],[s,s]),point("max",p,s,[-1,-1],[-s,-s])],vec![vec!["min"],vec!["max"]],None))
}
pub fn torus_height(rr:i64,r:i64,direction:[i64;3])->Result<Height,&'static str>{
 if rr<2||rr>LIM||r<1||r>=rr{return Err("bounded ring torus")}
 let[a,b,c]=vector(direction)?;let a2=a*a+b*b;let s2=a2+c*c;
 if s2==0{return Ok(constant("torus"))}
 if a2==0{let z=r*c.signum();let h=r*c.abs();return Ok(Height{surface:"torus",kind:"criticalCircles",morse:false,critical_points:vec![],critical_circles:vec![
 Circle{id:"min-circle",center:[0,0,-z],radius:rr,height:-h,transverse_hessian:h,transverse_index:0},
 Circle{id:"max-circle",center:[0,0,z],radius:rr,height:h,transverse_hessian:-h,transverse_index:1}],levels:vec![vec!["min-circle"],vec!["max-circle"]],index_sign_sum:None,saddle_squared_difference:None})}
 let aa=(a2 as f64).sqrt();let s=(s2 as f64).sqrt();let ar=rr as f64*aa;let rs=r as f64*s;
 let diff=(rr as i128).pow(2)*a2 as i128-(r as i128).pow(2)*s2 as i128;let saddle=diff as f64/(ar+rs);
 let make=|side:i32,alignment:i32,id:&'static str,height:f64|{
 let sf=side as f64;let af=alignment as f64;let cv=af*sf*aa/s;let sv=af*c as f64/s;let rad=rr as f64+r as f64*cv;
 point(id,[sf*rad*a as f64/aa,sf*rad*b as f64/aa,r as f64*sv],height,[-side,-alignment],[-sf*aa*rad,-af*rs])
 };
 let points=vec![make(-1,-1,"min",-(ar+rs)),make(1,-1,"saddle-plus",saddle),make(-1,1,"saddle-minus",if saddle==0.0{0.0}else{-saddle}),make(1,1,"max",ar+rs)];
 let mut levels=vec![vec!["min"]];
 if diff==0{levels.push(vec!["saddle-plus","saddle-minus"])}else if diff>0{levels.push(vec!["saddle-minus"]);levels.push(vec!["saddle-plus"])}else{levels.push(vec!["saddle-plus"]);levels.push(vec!["saddle-minus"])}
 levels.push(vec!["max"]);
 Ok(isolated("torus",points,levels,Some(diff)))
}
#[cfg(test)]
mod tests{
 use super::*;
 fn near(x:f64,s:&str){let y:f64=s.parse().unwrap();assert!(if y==0.0{x==0.0}else{(x-y).abs()<=5e-12*y.abs()},"{} vs {}",x,y);}
 #[test]fn fixtures(){
  for row in include_str!("../tests/fixtures/morse-height.tsv").lines(){
   let parts:Vec<_>=row.split('\t').collect();let lhs:Vec<_>=parts[0].split(',').collect();let n:Vec<i64>=lhs[1..].iter().map(|x|x.parse().unwrap()).collect();let a=[n[2],n[3],n[4]];
   let q=if lhs[0]=="sphere"{sphere_height(a).unwrap()}else{torus_height(n[0],n[1],a).unwrap()};
   let v:Vec<_>=parts[1].split('|').collect();assert_eq!(q.kind,v[0]);assert_eq!(q.morse,v[0]=="isolated");assert_eq!(q.index_sign_sum,if v[1]=="-"{None}else{Some(v[1].parse().unwrap())});
   assert_eq!(q.saddle_squared_difference,if v[2]=="-"{None}else{Some(v[2].parse().unwrap())});
   let levels:Vec<Vec<&str>>=if v[3]=="-"{vec![]}else{v[3].split(';').map(|x|x.split(',').collect()).collect()};assert_eq!(q.levels,levels);
   if v[0]=="isolated"{
    let rows:Vec<_>=v[4].split(';').collect();assert_eq!(q.critical_points.len(),rows.len());
    for (x,o) in rows.iter().zip(&q.critical_points){let z:Vec<_>=x.split(',').collect();assert_eq!(o.id,z[0]);assert_eq!(o.index,z[1].parse::<usize>().unwrap());assert_eq!(o.local_degree,z[2].parse::<i32>().unwrap());assert_eq!(o.hessian_signs,[z[3].parse::<i32>().unwrap(),z[4].parse::<i32>().unwrap()]);
     let actual=[o.position[0],o.position[1],o.position[2],o.height,o.hessian_diagonal[0],o.hessian_diagonal[1]];
     for (x,s) in actual.iter().zip(&z[5..]){near(*x,s)}
    }
   }else if v[0]=="criticalCircles"{
    for (x,o) in v[4].split(';').zip(&q.critical_circles){let z:Vec<_>=x.split(',').collect();assert_eq!(o.id,z[0]);assert_eq!(o.center,[0,0,z[1].parse::<i64>().unwrap()]);assert_eq!(o.radius,z[2].parse::<i64>().unwrap());assert_eq!(o.height,z[3].parse::<i64>().unwrap());assert_eq!(o.transverse_hessian,z[4].parse::<i64>().unwrap());assert_eq!(o.transverse_index,z[5].parse::<usize>().unwrap());}
   }else{assert!(q.critical_points.is_empty()&&q.critical_circles.is_empty())}
  }
 }
 #[test]fn guards(){assert!(torus_height(5,3,[3,0,4]).unwrap().morse);assert!(sphere_height([i64::MIN,0,0]).is_err());assert!(sphere_height([10001,0,0]).is_err());for &(rr,r) in &[(1,1),(2,0),(3,3),(10001,1)]{assert!(torus_height(rr,r,[1,2,3]).is_err())}}
}
