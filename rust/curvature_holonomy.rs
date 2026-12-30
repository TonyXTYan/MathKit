//! Exact bounded warped metrics and affine U(1) gauge phases.
use std::convert::TryInto;
type I=i64;
type R=Vec<Vec<String>>;
type Err=String;
fn check(x:I,lo:I,hi:I)->Result<I,Err>{if x<lo||x>hi{Err("bounded integer".into())}else{Ok(x)}}
fn vector<const N:usize>(a:&[I],bound:I)->Result<[I;N],Err>{if a.len()!=N||a.iter().any(|x|*x < -bound||*x>bound){Err("shape or bounded integer".into())}else{Ok(a.try_into().unwrap())}}
fn coordinates(path:&[[I;2]],s:I)->Result<(),Err>{if !(2..=33).contains(&path.len()){return Err("path length".into())}for p in path{vector::<2>(p,16*s)?;}Ok(())}
fn rat(mut n:I,mut d:I)->String{if d<0{n=-n;d=-d}let(mut a,mut b)=(n.abs(),d);while b!=0{(a,b)=(b,a%b)}n/=a;d/=a;if d==1{n.to_string()}else{format!("{n}/{d}")}}
fn warp(f:[I;3],x:I,s:I)->I{f[0]*s*s+f[1]*x*s+f[2]*x*x}
fn prime(f:[I;3],x:I,s:I)->I{f[1]*s+2*f[2]*x}
fn positive(f:[I;3],a:I,b:I,s:I)->Result<(),Err>{
 if warp(f,a,s)<=0||warp(f,b,s)<=0{return Err("warp not positive".into())}
 let [c0,c1,c2]=f;
 if c2>0&&2*c2*a<=-c1*s&&-c1*s<=2*c2*b&&4*c2*c0-c1*c1<=0{return Err("nonpositive warp inside path x interval".into())}Ok(())
}
fn scalar(x:&str)->Vec<String>{vec![x.to_owned()]}
fn opt(x:&Option<String>)->Vec<String>{scalar(x.as_deref().unwrap_or("null"))}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct WarpedMetric{
 pub warp:String,pub warp_prime:String,pub warp_second:String,pub metric:[String;4],pub inverse_metric:[String;4],
 pub christoffel:[String;8],pub riemann_xyxy:String,pub ricci:[String;4],pub gaussian:String,pub scalar:String,
 pub metric_yy_derivative:String,pub metric_yy_connection_term:String,
}
impl WarpedMetric{pub fn rows(&self)->R{vec![scalar(&self.warp),scalar(&self.warp_prime),scalar(&self.warp_second),self.metric.to_vec(),self.inverse_metric.to_vec(),self.christoffel.to_vec(),scalar(&self.riemann_xyxy),self.ricci.to_vec(),scalar(&self.gaussian),scalar(&self.scalar),scalar(&self.metric_yy_derivative),scalar(&self.metric_yy_connection_term)]}}
pub fn warped_metric(coefficients:&[I],numerator:I,scale:I)->Result<WarpedMetric,Err>{
 let s=check(scale,1,16)?;let x=check(numerator,-16*s,16*s)?;let f=vector(coefficients,16)?;positive(f,x,x,s)?;
 let w=warp(f,x,s);let d=prime(f,x,s);let e=2*f[2];let ss=s*s;let qq=ss*ss;let z=String::from("0");let o=String::from("1");
 let cross=rat(d*s,w);let yy=rat(-w*d,s*ss);let k=rat(-e*ss,w);let r=rat(-e*w,ss);
 Ok(WarpedMetric{warp:rat(w,ss),warp_prime:rat(d,s),warp_second:rat(e,1),metric:[o.clone(),z.clone(),z.clone(),rat(w*w,qq)],
 inverse_metric:[o,z.clone(),z.clone(),rat(qq,w*w)],christoffel:[z.clone(),z.clone(),z.clone(),yy,z.clone(),cross.clone(),cross,z.clone()],
 riemann_xyxy:r.clone(),ricci:[k.clone(),z.clone(),z,r],gaussian:k,scalar:rat(-2*e*ss,w),
 metric_yy_derivative:rat(2*w*d,s*ss),metric_yy_connection_term:rat(2*w*d,s*ss)})
}
fn details(p:&[[I;2]])->(bool,I){(p.first()==p.last(),p.windows(2).map(|v|v[0][0]*v[1][1]-v[0][1]*v[1][0]).sum())}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ParallelTransport{pub closed:bool,pub edge_angles:Vec<String>,pub angle:String,pub signed_area:Option<String>,pub curvature_flux:Option<String>}
impl ParallelTransport{pub fn rows(&self)->R{vec![scalar(if self.closed{"1"}else{"0"}),self.edge_angles.clone(),scalar(&self.angle),opt(&self.signed_area),opt(&self.curvature_flux)]}}
pub fn warped_parallel_transport(coefficients:&[I],path:&[[I;2]],scale:I)->Result<ParallelTransport,Err>{
 let s=check(scale,1,16)?;coordinates(path,s)?;let f=vector(coefficients,16)?;
 let a=path.iter().map(|p|p[0]).min().unwrap();let b=path.iter().map(|p|p[0]).max().unwrap();positive(f,a,b,s)?;
 let (closed,area)=details(path);let den=2*s*s;
 let phases:Vec<I>=path.windows(2).map(|e|-(prime(f,e[0][0],s)+prime(f,e[1][0],s))*(e[1][1]-e[0][1])).collect();
 Ok(ParallelTransport{closed,edge_angles:phases.iter().map(|n|rat(*n,den)).collect(),angle:rat(phases.iter().sum(),den),signed_area:closed.then(||rat(area,den)),curvature_flux:closed.then(||rat(-2*f[2]*area,den))})
}
fn edge_phase(a:[I;6],p:[I;2],q:[I;2],s:I)->I{
 let u=p[0]+q[0];let v=p[1]+q[1];
 (2*a[0]*s+a[1]*u+a[2]*v)*(q[0]-p[0])+(2*a[3]*s+a[4]*u+a[5]*v)*(q[1]-p[1])
}
fn chi(g:[I;6],p:[I;2],s:I)->I{let[x,y]=p;g[0]*s*s+g[1]*x*s+g[2]*y*s+g[3]*x*x+g[4]*x*y+g[5]*y*y}
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct GaugeHolonomy{
 pub closed:bool,pub connection_after:[String;6],pub edge_phases:Vec<String>,pub gauged_edge_phases:Vec<String>,pub phase:String,pub gauged_phase:String,
 pub gauge_endpoint_difference:String,pub curvature:String,pub gauged_curvature:String,pub signed_area:Option<String>,pub curvature_flux:Option<String>,
}
impl GaugeHolonomy{pub fn rows(&self)->R{vec![scalar(if self.closed{"1"}else{"0"}),self.connection_after.to_vec(),self.edge_phases.clone(),self.gauged_edge_phases.clone(),scalar(&self.phase),scalar(&self.gauged_phase),scalar(&self.gauge_endpoint_difference),scalar(&self.curvature),scalar(&self.gauged_curvature),opt(&self.signed_area),opt(&self.curvature_flux)]}}
pub fn gauge_holonomy(connection:&[I],gauge:&[I],path:&[[I;2]],scale:I)->Result<GaugeHolonomy,Err>{
 let s=check(scale,1,16)?;coordinates(path,s)?;let a=vector(connection,16)?;let g=vector::<6>(gauge,16)?;
 let gr=[g[1],2*g[3],g[4],g[2],g[4],2*g[5]];let b=std::array::from_fn(|i|a[i]+gr[i]);let den=2*s*s;
 let (closed,area)=details(path);let p:Vec<I>=path.windows(2).map(|e|edge_phase(a,e[0],e[1],s)).collect();let q:Vec<I>=path.windows(2).map(|e|edge_phase(b,e[0],e[1],s)).collect();
 let c=a[4]-a[2];let d=b[4]-b[2];
 Ok(GaugeHolonomy{closed,connection_after:b.map(|v|rat(v,1)),edge_phases:p.iter().map(|n|rat(*n,den)).collect(),gauged_edge_phases:q.iter().map(|n|rat(*n,den)).collect(),phase:rat(p.iter().sum(),den),gauged_phase:rat(q.iter().sum(),den),
 gauge_endpoint_difference:rat(chi(g,*path.last().unwrap(),s)-chi(g,path[0],s),s*s),curvature:rat(c,1),gauged_curvature:rat(d,1),signed_area:closed.then(||rat(area,den)),curvature_flux:closed.then(||rat(c*area,den))})
}
#[cfg(test)]
mod tests{
 use super::*;
 fn ints(s:&str)->Vec<I>{s.split(',').map(|t|t.parse().unwrap()).collect()}
 fn points(s:&str)->Vec<[I;2]>{ints(s).chunks(2).map(|a|a.try_into().unwrap()).collect()}
 #[test]fn fixtures(){let mut count=0;for line in include_str!("../tests/fixtures/curvature-holonomy.txt").lines(){
 let f:Vec<_>=line.split('|').collect();let a=ints(f[1]);
 let (rows,n)=match f[0]{"M"=>(warped_metric(&a,f[2].parse().unwrap(),f[3].parse().unwrap()).unwrap().rows(),4),"P"=>(warped_parallel_transport(&a,&points(f[2]),f[3].parse().unwrap()).unwrap().rows(),4),"G"=>(gauge_holonomy(&a,&ints(f[2]),&points(f[3]),f[4].parse().unwrap()).unwrap().rows(),5),_=>panic!()};
 assert_eq!(rows.iter().map(|v|v.join(",")).collect::<Vec<_>>(),f[n..],"{line}");count+=1;
 }assert_eq!(count,150)}
 #[test]fn guards(){
 assert!(warped_metric(&[1,0,0],i64::MIN,1).is_err());assert!(warped_metric(&[1,0,0],0,i64::MIN).is_err());assert!(warped_metric(&[0,1,0],0,1).is_err());
 assert!(warped_parallel_transport(&[0,0,1],&[[-1,0],[1,0]],1).is_err());assert!(warped_parallel_transport(&[-1,0,1],&[[-2,0],[2,0]],1).is_err());
 assert!(gauge_holonomy(&[0;6],&[0;6],&[[0,0]],1).is_err());assert!(gauge_holonomy(&[0;6],&[0;6],&[[i64::MIN,0],[0,0]],1).is_err());
 }
}
