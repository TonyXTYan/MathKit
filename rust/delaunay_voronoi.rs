// Exact 0-based Delaunay/Voronoi on bounded planar integer inputs.
use std::collections::{BTreeMap,BTreeSet};
type P=(i128,i128);
fn sub(a:P,b:P)->P{(a.0-b.0,a.1-b.1)}
fn cross(a:P,b:P)->i128{a.0*b.1-a.1*b.0}
fn norm(a:P)->i128{a.0*a.0+a.1*a.1}
fn orient(a:P,b:P,c:P)->i128{cross(sub(b,a),sub(c,a))}
fn incircle(a:P,b:P,c:P,d:P)->i128{let(u,v,w)=(sub(a,d),sub(b,d),sub(c,d));norm(u)*cross(v,w)-norm(v)*cross(u,w)+norm(w)*cross(u,v)}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{let r=a%b;a=b;b=r;}a}
fn rat(n:i128,d:i128)->(i128,i128){let g=gcd(n,d);(n/g,d/g)}
#[derive(Debug,PartialEq,Eq)]
pub struct Triangle{pub sites:[usize;3],pub center:[(i128,i128);2],pub radius_squared:(i128,i128)}
#[derive(Debug,PartialEq,Eq)]
pub struct Edge{pub sites:[usize;2],pub triangles:Vec<usize>}
#[derive(Debug,PartialEq,Eq)]
pub enum Dual{Segment{sites:[usize;2],vertices:[usize;2]},Ray{sites:[usize;2],vertex:usize,direction:(i128,i128)}}
#[derive(Debug,PartialEq,Eq)]
pub enum Geometry{Degenerate{kind:&'static str,indices:Vec<usize>},Valid{triangles:Vec<Triangle>,edges:Vec<Edge>,hull:Vec<usize>,voronoi_edges:Vec<Dual>}}
fn ck(b:bool)->Result<(),&'static str>{if b{Ok(())}else{Err("internal geometry certificate failure")}}
pub fn delaunay_voronoi(sites:&[(i64,i64)])->Result<Geometry,&'static str>{
 let n=sites.len();if n<3||n>12||sites.iter().any(|&(x,y)|x< -100000||x>100000||y< -100000||y>100000){return Err("bounded integer sites required")}
 let p:Vec<P>=sites.iter().map(|&(x,y)|(x as i128,y as i128)).collect();
 let bad=|kind,indices|Ok(Geometry::Degenerate{kind,indices});
 for i in 0..n{for j in i+1..n{if p[i]==p[j]{return bad("duplicate",vec![i,j]);}}}
 for i in 0..n{for j in i+1..n{for k in j+1..n{if orient(p[i],p[j],p[k])==0{return bad("collinear",vec![i,j,k]);}}}}
 for i in 0..n{for j in i+1..n{for k in j+1..n{for l in k+1..n{if incircle(p[i],p[j],p[k],p[l])==0{return bad("cocircular",vec![i,j,k,l]);}}}}}
 let mut triangles=Vec::new();let mut em:BTreeMap<[usize;2],Vec<(usize,usize,usize)>>=BTreeMap::new();
 for i in 0..n{for j in i+1..n{for k in j+1..n{
  let t=if orient(p[i],p[j],p[k])>0{[i,j,k]}else{[i,k,j]};let(a,b,c)=(p[t[0]],p[t[1]],p[t[2]]);
  if (0..n).any(|q|!t.contains(&q)&&incircle(a,b,c,p[q])>=0){continue}
  let(u,v)=(sub(b,a),sub(c,a));let dd=2*cross(u,v);let x=norm(u)*v.1-norm(v)*u.1;let y=u.0*norm(v)-v.0*norm(u);let(xx,yy,r)=(dd*a.0+x,dd*a.1+y,x*x+y*y);ck(dd>0)?;
  for q in 0..n{let gap=norm((dd*p[q].0-xx,dd*p[q].1-yy))-r;ck(if t.contains(&q){gap==0}else{gap>0})?;}
  let ti=triangles.len();triangles.push(Triangle{sites:t,center:[rat(xx,dd),rat(yy,dd)],radius_squared:rat(r,dd*dd)});
  for e in 0..3{let(a,b)=(t[e],t[(e+1)%3]);em.entry([a.min(b),a.max(b)]).or_default().push((a,b,ti));}
 }}}
 let mut edges=Vec::new();let mut dual=Vec::new();let mut next=BTreeMap::new();let mut used=BTreeSet::new();
 for(s,arr) in em{used.insert(s[0]);used.insert(s[1]);ck(arr.len()==1||arr.len()==2)?;edges.push(Edge{sites:s,triangles:arr.iter().map(|v|v.2).collect()});
 if arr.len()==2{ck(arr[0].0==arr[1].1&&arr[0].1==arr[1].0)?;dual.push(Dual::Segment{sites:s,vertices:[arr[0].2,arr[1].2]});}else{
  let(a,b,t)=arr[0];ck(next.insert(a,b).is_none())?;ck((0..n).all(|q|q==a||q==b||orient(p[a],p[b],p[q])>0))?;
  let(dx,dy)=sub(p[b],p[a]);let g=gcd(dx,dy);dual.push(Dual::Ray{sites:s,vertex:t,direction:(dy/g,-dx/g)});
 }}
 ck(used.len()==n&&next.len()>=3)?;let first=*next.keys().next().ok_or("empty hull")?;let mut cur=first;let mut hull=Vec::new();loop{ck(!hull.contains(&cur))?;hull.push(cur);cur=*next.get(&cur).ok_or("hull break")?;if cur==first{break}}
 ck(hull.len()==next.len()&&triangles.len()+hull.len()==2*n-2&&edges.len()+hull.len()==3*n-3&&n+triangles.len()==edges.len()+1)?;
 for h in 0..edges.len(){for z in h+1..edges.len(){let[a,b]=edges[h].sites;let[c,d]=edges[z].sites;if a==c||a==d||b==c||b==d{continue}
 ck(!(orient(p[a],p[b],p[c])*orient(p[a],p[b],p[d])<0&&orient(p[c],p[d],p[a])*orient(p[c],p[d],p[b])<0))?;
 }}
 Ok(Geometry::Valid{triangles,edges,hull,voronoi_edges:dual})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn csv<T:std::fmt::Display>(xs:&[T])->String{xs.iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",")}
 fn enc(r:Geometry)->String{match r{
  Geometry::Degenerate{kind,indices}=>format!("{}:{}",kind,csv(&indices)),
  Geometry::Valid{triangles,edges,hull,voronoi_edges}=>{
   let t=triangles.iter().map(|t|format!("{}@{}/{},{}/{},{}/{}",csv(&t.sites),t.center[0].0,t.center[0].1,t.center[1].0,t.center[1].1,t.radius_squared.0,t.radius_squared.1)).collect::<Vec<_>>().join(";");
   let e=edges.iter().map(|e|format!("{}@{}",csv(&e.sites),csv(&e.triangles))).collect::<Vec<_>>().join(";");
   let v=voronoi_edges.iter().map(|v|match v{Dual::Segment{sites,vertices}=>format!("{}@s:{}",csv(sites),csv(vertices)),Dual::Ray{sites,vertex,direction}=>format!("{}@r:{},{},{}",csv(sites),vertex,direction.0,direction.1)}).collect::<Vec<_>>().join(";");
   format!("{}|{}|{}|{}",t,e,csv(&hull),v)
  }}}
 #[test] fn fixtures(){for l in include_str!("../tests/fixtures/delaunay-voronoi.tsv").lines(){let mut a=l.split('\t');let p:Vec<_>=a.next().unwrap().split(';').map(|s|{let mut z=s.split(',');(z.next().unwrap().parse().unwrap(),z.next().unwrap().parse().unwrap())}).collect();assert_eq!(enc(delaunay_voronoi(&p).unwrap()),a.next().unwrap());}}
 #[test] fn guards(){assert!(delaunay_voronoi(&[]).is_err());assert!(delaunay_voronoi(&[(0,0),(1,1),(i64::MIN,2)]).is_err());assert!(delaunay_voronoi(&[(0,0),(1,1),(100001,2)]).is_err());}
}
