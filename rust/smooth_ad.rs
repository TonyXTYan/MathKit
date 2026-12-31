// Bounded numeric smooth graph, no arbitrary execution. See docs/smooth-ad-graph.md.
type Checked<T>=Result<T,&'static str>;
const MAX:f64=1e100;const MIN:f64=1e-250;
fn scalar(x:f64)->Checked<f64>{if !x.is_finite()||x.abs()>MAX||(x!=0.&&x.abs()<MIN){Err("Unresolved numeric range")}else{Ok(if x==0.{0.}else{x})}}
fn idx(x:f64,l:i32,h:i32)->Checked<i32>{if x.is_finite()&&x.fract()==0.&&x>=l as f64&&x<=h as f64{Ok(x as i32)}else{Err("Invalid graph integer")}}
fn vec(x:&[f64],l:usize,h:usize)->Checked<Vec<f64>>{if x.len()<l||x.len()>h{return Err("Invalid vector shape");}x.iter().map(|&x|scalar(x)).collect()}
fn total(a:&[f64])->Checked<f64>{let(mut s,mut c)=(0_f64,0_f64);for &v in a{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}scalar(s+c)}
fn mul(a:&[f64])->Checked<f64>{if a.iter().any(|&x|x==0.){return Ok(0.);}let mut v=1.;for &x in a{v*=x;if v==0.{return Err("Underflow");}v=scalar(v)?;}Ok(v)}
fn div(a:f64,b:f64)->Checked<f64>{if b==0.{return Err("Division by zero");}let x=a/b;if a!=0.&&x==0.{return Err("Underflow");}scalar(x)}
fn power(a:f64,n:i32)->Checked<f64>{if n==0{return Ok(1.);}if a==0.&&n<0{return Err("Power singularity");}let v=a.powi(n);if a!=0.&&v==0.{return Err("Underflow");}scalar(v)}
fn binary(op:i32)->bool{matches!(op,2|3|4|6)}
#[derive(Clone,Copy)]struct Row {op:i32,a:f64,b:i32}
fn graph(nodes:&[[f64;3]],n:usize)->Checked<Vec<Row>>{if nodes.is_empty()||nodes.len()>128{return Err("Invalid graph size");}
 nodes.iter().enumerate().map(|(i,&[o,a,b])|{let op=idx(o,0,12)?;let(a,b)=match op{0=>(scalar(a)?,idx(b,0,0)?),1=>(idx(a,0,n as i32-1)? as f64,idx(b,0,0)?),_=>(idx(a,0,i as i32-1)? as f64,if binary(op){idx(b,0,i as i32-1)?}else if op==12{idx(b,-8,8)?}else{idx(b,0,0)?})};Ok(Row{op,a,b})}).collect()}
fn local(op:i32,a:f64,b:f64,k:i32)->Checked<[f64;6]>{Ok(match op{
 2=>[total(&[a,b])?,1.,1.,0.,0.,0.],3=>[total(&[a,-b])?,1.,-1.,0.,0.,0.],4=>[mul(&[a,b])?,b,a,0.,1.,0.],5=>[-a,-1.,0.,0.,0.,0.],
 6=>{let y=div(a,b)?;let p=div(1.,b)?;let q=-div(y,b)?;let h=-div(p,b)?;[y,p,q,0.,h,-div(mul(&[2.,q])?,b)?]},
 7|8=>{if a.abs()>1048576.{return Err("Trig argument outside range");}let s=scalar(a.sin())?;let c=scalar(a.cos())?;if op==7{[s,c,0.,-s,0.,0.]}else{[c,-s,0.,-c,0.,0.]}},
 9=>{if a.abs()>230.{return Err("Exp argument outside range");}let e=scalar(a.exp())?;[e,e,0.,e,0.,0.]},
 10=>{if a<=0.{return Err("Log domain");}let p=div(1.,a)?;[scalar(a.ln())?,p,0.,-mul(&[p,p])?,0.,0.]},
 11=>{if a<=0.{return Err("Sqrt derivative domain");}let y=scalar(a.sqrt())?;let p=div(0.5,y)?;[y,p,0.,-div(mul(&[0.5,p])?,a)?,0.,0.]},
 12=>{let y=power(a,k)?;let p=if k==0{0.}else{mul(&[k as f64,power(a,k-1)?])?};let h=if k==0||k==1{0.}else{mul(&[(k*(k-1)) as f64,power(a,k-2)?])?};[y,p,0.,h,0.,0.]},
 _=>return Err("Invalid operator")})}
#[derive(Debug)]pub struct SmoothGraph{pub values:Vec<f64>,pub tangent:Vec<f64>,pub second:Vec<f64>,pub adjoints:Vec<f64>,pub tangent_adjoints:Vec<f64>,
 pub output_values:Vec<f64>,pub jvp:Vec<f64>,pub directional_second:Vec<f64>,pub vjp:Vec<f64>,pub hvp:Vec<f64>,pub weighted_value:f64,pub weighted_directional_second:f64}
pub fn smooth_graph(nodes:&[[f64;3]],inputs:&[f64],outputs:&[usize],direction:&[f64],weights:&[f64])->Checked<SmoothGraph>{
 let x=vec(inputs,1,16)?;let v=vec(direction,x.len(),x.len())?;let g=graph(nodes,x.len())?;
 if outputs.is_empty()||outputs.len()>16||outputs.iter().any(|&j|j>=g.len()){return Err("Invalid output list");}let w=vec(weights,outputs.len(),outputs.len())?;
 let mut values=Vec::new();let mut tangent=Vec::new();let mut second=Vec::new();let mut locals=Vec::new();
 for Row{op,a,b} in g.iter().copied(){let ai=a as usize;if op<2{values.push(if op==0{a}else{x[ai]});tangent.push(if op==0{0.}else{v[ai]});second.push(0.);locals.push([0.;6]);continue;}
 let j=if binary(op){b as usize}else{ai};let z=local(op,values[ai],values[j],b)?;let[y,p,q,h,k,l]=z;let(u,r)=(tangent[ai],tangent[j]);
 values.push(y);tangent.push(total(&[mul(&[p,u])?,mul(&[q,r])?])?);second.push(total(&[mul(&[p,second[ai]])?,mul(&[q,second[j]])?,mul(&[h,u,u])?,mul(&[2.,k,u,r])?,mul(&[l,r,r])?])?);locals.push(z);}
 let mut pending=vec![Vec::new();g.len()];let mut dpending=pending.clone();let mut ip=vec![Vec::new();x.len()];let mut dip=ip.clone();let mut adjoints=vec![0.;g.len()];let mut tangent_adjoints=adjoints.clone();
 for (&j,&t) in outputs.iter().zip(&w){pending[j].push(t);}
 for i in (0..g.len()).rev(){let d=total(&pending[i])?;let dd=total(&dpending[i])?;adjoints[i]=d;tangent_adjoints[i]=dd;let Row{op,a,b}=g[i];let ai=a as usize;if op==0{continue;}if op==1{ip[ai].push(d);dip[ai].push(dd);continue;}
 let[_,p,q,h,k,l]=locals[i];let j=if binary(op){b as usize}else{ai};let(u,r)=(tangent[ai],tangent[j]);
 pending[ai].push(mul(&[d,p])?);dpending[ai].extend_from_slice(&[mul(&[dd,p])?,mul(&[d,h,u])?,mul(&[d,k,r])?]);
 if binary(op){pending[j].push(mul(&[d,q])?);dpending[j].extend_from_slice(&[mul(&[dd,q])?,mul(&[d,k,u])?,mul(&[d,l,r])?]);}}
 let output_values:Vec<_>=outputs.iter().map(|&j|values[j]).collect();let jvp=outputs.iter().map(|&j|tangent[j]).collect();let directional_second:Vec<_>=outputs.iter().map(|&j|second[j]).collect();
 let vjp=ip.iter().map(|a|total(a)).collect::<Checked<_>>()?;let hvp=dip.iter().map(|a|total(a)).collect::<Checked<_>>()?;
 let weighted_value=total(&output_values.iter().zip(&w).map(|(&a,&b)|mul(&[a,b])).collect::<Checked<Vec<_>>>()?)?;
 let weighted_directional_second=total(&directional_second.iter().zip(&w).map(|(&a,&b)|mul(&[a,b])).collect::<Checked<Vec<_>>>()?)?;
 Ok(SmoothGraph{values,tangent,second,adjoints,tangent_adjoints,output_values,jvp,directional_second,vjp,hvp,weighted_value,weighted_directional_second})
}
#[cfg(test)]mod tests{use super::*;
fn vecstr(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
#[test]fn fixture(){for row in include_str!("../tests/fixtures-smooth-ad.txt").lines(){let f:Vec<_>=row.split('|').collect();let ns:Vec<_>=f[0].split(';').map(|x|{let r=vecstr(x);[r[0],r[1],r[2]]}).collect();let o:Vec<usize>=f[2].split(',').map(|x|x.parse().unwrap()).collect();
let r=smooth_graph(&ns,&vecstr(f[1]),&o,&vecstr(f[3]),&vecstr(f[4])).unwrap();let got=[r.values,r.tangent,r.second,r.output_values,r.jvp,r.directional_second,r.vjp,r.hvp,vec![r.weighted_value,r.weighted_directional_second]].concat();let want=vecstr(f[5]);assert_eq!(got.len(),want.len());for(a,b)in got.iter().zip(want){assert!((a-b).abs()<=2e-10*b.abs().max(1.),"{} != {}",a,b);}}}
#[test]fn adverse(){let r=smooth_graph(&[[1.,0.,0.],[9.,0.,0.]],&[-230.],&[1],&[1.],&[1.]).unwrap();for a in [r.output_values[0],r.jvp[0],r.vjp[0],r.hvp[0],r.directional_second[0]]{assert!((a/(-230_f64).exp()-1.).abs()<1e-13);}
let r=smooth_graph(&[[1.,0.,0.]],&[1.],&[0,0,0],&[1.],&[1e100,1.,-1e100]).unwrap();assert_eq!(r.vjp,[1.]);assert_eq!(r.weighted_value,1.);
let r=smooth_graph(&[[1.,0.,0.],[12.,0.,0.],[12.,0.,2.]],&[0.],&[1,2],&[2.],&[1.,1.]).unwrap();assert_eq!(r.directional_second,[0.,8.]);
for(op,b,x)in [(6.,0.,0.),(10.,0.,0.),(11.,0.,0.),(12.,-1.,0.),(7.,0.,1048577.),(9.,0.,231.),(12.,9.,1.),(13.,0.,1.)]{assert!(smooth_graph(&[[1.,0.,0.],[op,0.,b]],&[x],&[1],&[1.],&[1.]).is_err());}
for(a,b)in [(1e-200,1e-100),(1e100,2.)]{assert!(smooth_graph(&[[0.,a,0.],[0.,b,0.],[4.,0.,1.]],&[1.],&[2],&[1.],&[1.]).is_err());}
assert!(smooth_graph(&[[2.,0.,0.]],&[1.],&[0],&[1.],&[1.]).is_err());assert!(smooth_graph(&[[1.,0.,0.]],&[1.],&[1],&[1.],&[1.]).is_err());}}
