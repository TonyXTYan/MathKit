// Bounded exact nonnegative directed shortest paths; zero-based edge IDs.
const MAX_N:usize=32;
const MAX_E:usize=256;
const MAX_W:i64=1_000_000;
const MAX_D:i64=31*MAX_W;
#[derive(Debug,PartialEq,Eq)]
pub struct Path{pub vertices:Vec<usize>,pub edge_ids:Vec<usize>}
#[derive(Debug,PartialEq,Eq)]
pub struct Certificate{pub distances:Vec<Option<i64>>,pub parents:Vec<Option<usize>>,pub settled_order:Vec<usize>,pub paths:Vec<Option<Path>>}
type Edge=(usize,usize,i64);
fn check_graph(n:usize,edges:&[Edge],source:usize)->bool{
 n>=1&&n<=MAX_N&&source<n&&edges.len()<=MAX_E&&edges.iter().all(|&(u,v,w)|u<n&&v<n&&w>=0&&w<=MAX_W)
}
fn verified(n:usize,edges:&[Edge],s:usize,d:&[Option<i64>],p:&[Option<usize>])->bool{
 if d.len()!=n||p.len()!=n||d.iter().any(|x|x.map_or(false,|v|v<0||v>MAX_D))||p.iter().any(|x|x.map_or(false,|v|v>=edges.len())){return false}
 if d[s]!=Some(0)||p[s].is_some(){return false}
 for &(u,v,w) in edges{if let Some(x)=d[u]{if d[v].map_or(true,|y|y>x+w){return false}}}
 for v in 0..n{
  if d[v].is_none(){if p[v].is_some(){return false}continue}
  let mut cur=v;
  for _ in 0..n{
   if cur==s{break}
   let i=match p[cur]{Some(x)=>x,None=>return false};
   let (u,to,w)=edges[i];
   if to!=cur||d[u].map_or(true,|x|d[cur]!=Some(x+w)){return false}
   cur=u;
  }
  if cur!=s{return false}
 }
 true
}
pub fn verify_shortest_path_certificate(n:usize,edges:&[Edge],s:usize,d:&[Option<i64>],p:&[Option<usize>])->bool{
 check_graph(n,edges,s)&&verified(n,edges,s,d,p)
}
pub fn shortest_path_certificate(n:usize,edges:&[Edge],s:usize)->Result<Certificate,&'static str>{
 if !check_graph(n,edges,s){return Err("bounded graph")}
 let mut d=vec![None;n];let mut p=vec![None;n];let mut settled=vec![false;n];let mut order=Vec::new();d[s]=Some(0);
 for _ in 0..n{
  let u=match (0..n).filter(|&i|!settled[i]&&d[i].is_some()).min_by_key(|&i|(d[i].unwrap(),i)){Some(v)=>v,None=>break};
  settled[u]=true;order.push(u);
  for (i,&(a,v,w)) in edges.iter().enumerate(){
   if a!=u||settled[v]{continue}
   let c=d[u].unwrap()+w;
   if d[v].map_or(true,|x|c<x){d[v]=Some(c);p[v]=Some(i);}
  }
 }
 if !verified(n,edges,s,&d,&p){return Err("internal shortest-path certificate failure")}
 let mut paths=Vec::new();
 for mut v in 0..n{
  if d[v].is_none(){paths.push(None);continue}
  let mut vertices=vec![v];let mut edge_ids=Vec::new();
  while v!=s{let i=p[v].unwrap();edge_ids.push(i);v=edges[i].0;vertices.push(v);}
  vertices.reverse();edge_ids.reverse();paths.push(Some(Path{vertices,edge_ids}));
 }
 Ok(Certificate{distances:d,parents:p,settled_order:order,paths})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn nums(s:&str)->Vec<Option<i64>>{s.split(',').map(|x|if x=="-"{None}else{Some(x.parse().unwrap())}).collect()}
 #[test]fn fixtures(){
  for l in include_str!("../tests/fixtures/shortest-path.tsv").lines(){
   let parts:Vec<_>=l.split('\t').collect();let ns=nums(parts[0]);let n=ns[0].unwrap() as usize;let s=ns[1].unwrap() as usize;
   let e:Vec<Edge>=if parts[1]=="-"{vec![]}else{parts[1].split(';').map(|r|{let a=nums(r);(a[0].unwrap() as usize,a[1].unwrap() as usize,a[2].unwrap())}).collect()};
   let r=shortest_path_certificate(n,&e,s).unwrap();
   assert_eq!(r.distances,nums(parts[2]));assert_eq!(r.parents,nums(parts[3]).iter().map(|x|x.map(|v|v as usize)).collect::<Vec<_>>());assert_eq!(r.settled_order,nums(parts[4]).iter().map(|x|x.unwrap() as usize).collect::<Vec<_>>());
   assert!(verify_shortest_path_certificate(n,&e,s,&r.distances,&r.parents));
   for (v,path) in r.paths.iter().enumerate(){if let Some(p)=path{
    assert_eq!(p.vertices[0],s);assert_eq!(*p.vertices.last().unwrap(),v);
    assert_eq!(p.vertices.iter().collect::<std::collections::BTreeSet<_>>().len(),p.vertices.len());
    let mut w=0;for(j,i)in p.edge_ids.iter().enumerate(){let(a,b,c)=e[*i];assert_eq!((a,b),(p.vertices[j],p.vertices[j+1]));w+=c;}assert_eq!(Some(w),r.distances[v]);
   }else{assert_eq!(r.distances[v],None)}}
  }
 }
 #[test]fn guards(){
  let e=[(0,1,0),(0,2,0),(1,2,0),(2,1,0),(1,1,0)];let d=[Some(0),Some(0),Some(0),None];
  assert!(verify_shortest_path_certificate(4,&e,0,&d,&[None,Some(0),Some(2),None]));
  for p in [[None,Some(3),Some(2),None],[None,Some(4),Some(1),None],[None,Some(9),Some(1),None]]{assert!(!verify_shortest_path_certificate(4,&e,0,&d,&p))}
  assert!(!verify_shortest_path_certificate(4,&e,0,&[Some(0),None,Some(0),None],&[None,None,Some(1),None]));
  assert!(shortest_path_certificate(0,&[],0).is_err());assert!(shortest_path_certificate(2,&[(0,1,-1)],0).is_err());assert!(shortest_path_certificate(2,&[(0,1,1000001)],0).is_err());assert!(shortest_path_certificate(2,&[(0,1,i64::MIN)],0).is_err());assert!(shortest_path_certificate(2,&[(0,1,0)],2).is_err());
 }
}
