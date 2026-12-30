// Exact bounded directed max flow; Rust standalone 2015 and 2021.
type Edge=[i64;3];
fn integer(x:i64,lo:i64,hi:i64)->Result<i64,&'static str>{if x<lo||x>hi{Err("bounded integer")}else{Ok(x)}}
fn graph(n:i64,e:&[Edge],s:i64,t:i64)->Result<(usize,usize,usize),&'static str>{
 integer(n,2,10)?;integer(s,0,n-1)?;integer(t,0,n-1)?;if s==t||e.len()>32{return Err("shape or source/sink")}
 for &[u,v,c] in e{integer(u,0,n-1)?;integer(v,0,n-1)?;integer(c,0,16)?;if u==v{return Err("self loops not supported")}}
 Ok((n as usize,s as usize,t as usize))
}
fn checked(n:usize,e:&[Edge],s:usize,t:usize,f:&[i64],cut:&[i64],value:i64)->Result<bool,&'static str>{
 integer(value,0,512)?;if f.len()!=e.len()||cut.is_empty()||cut.len()>=n{return Ok(false)}
 for (i,&x) in f.iter().enumerate(){integer(x,0,e[i][2])?;}
 let mut side=vec![false;n];for &x in cut{let v=integer(x,0,n as i64-1)? as usize;if side[v]{return Ok(false)}side[v]=true;}
 if !side[s]||side[t]{return Ok(false)}
 let mut bal=vec![0;n];let mut cap=0;
 for(i,&[u,v,c])in e.iter().enumerate(){let(u,v)=(u as usize,v as usize);bal[u]+=f[i];bal[v]-=f[i];if side[u]&&!side[v]{cap+=c;}}
 Ok(cap==value&&bal.iter().enumerate().all(|(v,&b)|b==if v==s{value}else if v==t{-value}else{0}))
}
pub fn verify_max_flow_certificate(n:i64,e:&[Edge],s:i64,t:i64,f:&[i64],cut:&[i64],value:i64)->bool{
 graph(n,e,s,t).and_then(|(n,s,t)|checked(n,e,s,t,f,cut,value)).unwrap_or(false)
}
fn bfs(n:usize,e:&[Edge],s:usize,f:&[i64])->(Vec<bool>,Vec<Option<(usize,usize,i64)>>){
 let mut seen=vec![false;n];let mut parent=vec![None;n];let mut queue=vec![s];seen[s]=true;let mut h=0;
 while h<queue.len(){let u=queue[h];h+=1;for(i,&[a,b,c])in e.iter().enumerate(){
  let vdir=if a as usize==u&&f[i]<c{Some((b as usize,1))}else if b as usize==u&&f[i]>0{Some((a as usize,-1))}else{None};
  if let Some((v,dir))=vdir{if !seen[v]{seen[v]=true;parent[v]=Some((u,i,dir));queue.push(v);}}
 }}(seen,parent)
}
#[derive(Debug)]
pub struct Augmentation{pub path:Vec<i64>,pub edge_ids:Vec<usize>,pub directions:Vec<i64>,pub bottleneck:i64}
#[derive(Debug)]
pub struct MaxFlow{pub flows:Vec<i64>,pub value:i64,pub source_side:Vec<i64>,pub cut_edges:Vec<usize>,pub cut_capacity:i64,pub augmentations:Vec<Augmentation>}
pub fn max_flow_certificate(n:i64,e:&[Edge],s:i64,t:i64)->Result<MaxFlow,&'static str>{
 let(n,s,t)=graph(n,e,s,t)?;let mut f=vec![0;e.len()];let mut value=0;let mut aug=Vec::new();let bound:i64=e.iter().filter(|x|x[0] as usize==s).map(|x|x[2]).sum();
 loop{let(seen,parent)=bfs(n,e,s,&f);
  if !seen[t]{
   let side:Vec<i64>=seen.iter().enumerate().filter(|&(_,x)|*x).map(|(i,_)|i as i64).collect();
   let cut:Vec<usize>=e.iter().enumerate().filter(|&(_,x)|seen[x[0] as usize]&&!seen[x[1] as usize]).map(|(i,_)|i).collect();
   let cap:i64=cut.iter().map(|&i|e[i][2]).sum();
   if !checked(n,e,s,t,&f,&side,value)?||cap!=value{return Err("primal/dual certificate")}
   return Ok(MaxFlow{flows:f,value,source_side:side,cut_edges:cut,cut_capacity:cap,augmentations:aug})
  }
  let mut v=t;let mut delta=bound+1;let mut path=vec![v as i64];let mut ids=Vec::new();let mut directions=Vec::new();
  while v!=s{let(u,i,dir)=parent[v].ok_or("missing parent")?;delta=delta.min(if dir==1{e[i][2]-f[i]}else{f[i]});path.push(u as i64);ids.push(i);directions.push(dir);v=u;}
  path.reverse();ids.reverse();directions.reverse();
  if delta<=0||value+delta>bound||aug.len()>=bound as usize{return Err("augmentation bound")}
  for(&i,&dir)in ids.iter().zip(directions.iter()){f[i]+=dir*delta;}
  value+=delta;aug.push(Augmentation{path,edge_ids:ids,directions,bottleneck:delta});
 }
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<i64>{if s=="-"{vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
 fn edges(s:&str)->Vec<[i64;3]>{ints(s).chunks(3).map(|x|[x[0],x[1],x[2]]).collect()}
 fn encode(xs:&[i64])->String{if xs.is_empty(){"-".to_owned()}else{xs.iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",")}}
 fn augs(a:&[Augmentation])->String{if a.is_empty(){return "-".to_owned()}a.iter().map(|x|[encode(&x.path),encode(&x.edge_ids.iter().map(|&i|i as i64).collect::<Vec<_>>()),encode(&x.directions),x.bottleneck.to_string()].join("~")).collect::<Vec<_>>().join("/")}
 #[test]fn fixtures(){
  let lines=include_str!("../tests/fixtures/network-flow.txt").lines();assert_eq!(lines.clone().count(),130);
  for line in lines{let a:Vec<_>=line.split('|').collect();let p=ints(a[0]);let e=edges(a[1]);let r=max_flow_certificate(p[0],&e,p[1],p[2]).unwrap();
   assert_eq!(r.flows,ints(a[2]));assert_eq!(vec![r.value,r.cut_capacity],ints(a[3]));assert_eq!(r.source_side,ints(a[4]));assert_eq!(r.cut_edges.iter().map(|&x|x as i64).collect::<Vec<_>>(),ints(a[5]));assert_eq!(augs(&r.augmentations),a[6]);
   assert!(verify_max_flow_certificate(p[0],&e,p[1],p[2],&r.flows,&r.source_side,r.value));assert!(!verify_max_flow_certificate(p[0],&e,p[1],p[2],&r.flows,&r.source_side,r.value+1));
  }
 }
 #[test]fn guards(){
  let e=[[0,1,1],[0,2,1],[1,3,1],[1,4,1],[2,3,1],[3,5,1],[4,5,1]];let r=max_flow_certificate(6,&e,0,5).unwrap();assert_eq!(r.value,2);assert!(r.augmentations.iter().any(|x|x.directions.contains(&-1)));assert_eq!(r.flows[2],0);
  let p=[[0,1,3],[0,1,5],[1,0,16]];let r=max_flow_certificate(2,&p,0,1).unwrap();assert_eq!(r.flows,vec![3,5,0]);assert_eq!(r.value,8);
  assert!(max_flow_certificate(1,&[],0,0).is_err());assert!(max_flow_certificate(11,&[],0,1).is_err());assert!(max_flow_certificate(2,&[],0,0).is_err());assert!(max_flow_certificate(2,&[[0,0,1]],0,1).is_err());assert!(max_flow_certificate(2,&[[0,1,17]],0,1).is_err());assert!(max_flow_certificate(2,&[[0,1,i64::MIN]],0,1).is_err());assert!(max_flow_certificate(2,&[[0,i64::MAX,1]],0,1).is_err());assert!(max_flow_certificate(2,&[[0,1,1];33],0,1).is_err());
  assert!(!verify_max_flow_certificate(2,&p,0,1,&[4,4,0],&[0],8));assert!(!verify_max_flow_certificate(2,&p,0,1,&[3,5,0],&[1],8));assert!(!verify_max_flow_certificate(2,&p,0,1,&[3,5,0],&[0,0],8));assert!(!verify_max_flow_certificate(2,&p,0,1,&[3,5],&[0],8));assert!(!verify_max_flow_certificate(2,&p,0,1,&[3,5,0],&[0],7));assert!(!verify_max_flow_certificate(3,&[[0,1,3],[1,2,3]],0,2,&[3,2],&[0],3));
  assert_eq!(max_flow_certificate(2,&[[0,1,16];32],0,1).unwrap().value,512);
 }
}
