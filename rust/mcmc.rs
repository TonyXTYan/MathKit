// Bounded real finite MCMC using inherited finite normalization, topology and open midpoint.
#[path="probability.rs"] mod probability;
#[path="continuous_probability.rs"] mod continuous_probability;
type R<T>=Result<T,&'static str>;
const M:u64=1u64<<32;
fn count(n:usize,lo:usize,hi:usize)->R<usize>{if lo<=n&&n<=hi{Ok(n)}else{Err("integer domain")}}
fn real(x:f64,lo:f64,hi:f64)->R<f64>{if x.is_finite()&&lo<=x&&x<=hi{Ok(x)}else{Err("real domain")}}
fn weights(a:&[f64],n:Option<usize>)->R<()>{count(a.len(),1,32)?;if let Some(n)=n{if a.len()!=n{return Err("weight shape")}}for &x in a{real(x,0.,f64::MAX)?;}Ok(())}
fn sum(xs:&[f64])->f64{let mut e=Vec::<f64>::new();for &x in xs{let mut q=x;let mut out=vec![];for v in e{let t=q+v;let b=t-q;let l=(q-(t-b))+(v-b);if l!=0.{out.push(l)}q=t}if q!=0.{out.push(q)}e=out}e.iter().fold(0.,|s,x|s+x)}
fn prod(a:f64,b:f64)->[f64;2]{let p=a*b;[p,a.mul_add(b,-p)]}
fn diff(a:[f64;2],b:[f64;2])->f64{sum(&[a[0],a[1],-b[0],-b[1]])}
fn threshold(p:f64)->u64{(p*M as f64-0.5).ceil().max(0.).min(M as f64)as u64}
fn near_grid(p:f64)->bool{let t=p*M as f64-0.5;(t-t.round()).abs()<=2e-6}
#[derive(Debug,Clone)]
struct Dist{p:Vec<f64>,edges:Vec<u64>,counts:Vec<u64>,near:usize}
fn dist(w:&[f64])->R<Dist>{let s:Vec<_>=(0..w.len()).map(|x|x as f64).collect();let p=probability::finite_pmf(&s,w)?;if p.iter().any(|v|*v>0.&&*v<2f64.powi(-400)){return Err("positive normalized mass below 2^-400")}
 let cdf=probability::finite_cdf(&s,w)?;let edges:Vec<_>=cdf.iter().map(|&v|threshold(v)).collect();let counts=edges.iter().enumerate().map(|(i,e)|e-if i==0{0}else{edges[i-1]}).collect();Ok(Dist{p,edges,counts,near:cdf.iter().filter(|&&v|near_grid(v)).count()})}
fn choose(edges:&[u64],seed:u32)->R<usize>{edges.iter().position(|&e|(seed as u64)<e).ok_or("grid partition unresolved")}
#[derive(Debug,Clone,PartialEq)]
pub struct Class{pub irreducible:bool,pub period:Option<usize>,pub aperiodic:Option<bool>}
fn classify(p:&[f64],k:&[Vec<f64>])->R<Class>{let s:Vec<_>=p.iter().enumerate().filter_map(|(i,&v)|if v>0.{Some(i)}else{None}).collect();let matrix:Vec<Vec<_>>=s.iter().map(|&i|s.iter().map(|&j|k[i][j]).collect()).collect();let(a,b,c)=probability::classify_markov(&matrix)?;Ok(Class{irreducible:a,period:b,aperiodic:c})}
#[derive(Debug,Clone)]
pub struct Residuals{pub detailed_balance:f64,pub stationarity:f64,pub row:f64}
fn residuals(p:&[f64],k:&[Vec<f64>])->Residuals{let(mut db,mut st,mut row)=(0f64,0f64,0f64);for i in 0..p.len(){row=row.max((sum(&k[i])-1.).abs());let mut terms=vec![];for j in 0..p.len(){db=db.max(diff(prod(p[i],k[i][j]),prod(p[j],k[j][i])).abs());terms.extend_from_slice(&prod(p[j],k[j][i]));}terms.push(-p[i]);st=st.max(sum(&terms).abs());}Residuals{detailed_balance:db,stationarity:st,row}}
#[derive(Debug,Clone)]
pub struct Kernel{pub target:Vec<f64>,pub support:Vec<usize>,pub kernel:Vec<Vec<f64>>,pub grid_kernel:Vec<Vec<f64>>,pub ideal_class:Class,pub grid_class:Class,pub ideal_residuals:Residuals,pub grid_residuals:Residuals,pub lost_edges:usize,pub lost_holds:usize}
fn inspect(p:&[f64],k:Vec<Vec<f64>>,g:Vec<Vec<f64>>)->R<Kernel>{let(mut lost_edges,mut lost_holds)=(0,0);for i in 0..p.len(){if p[i]>0.{for j in 0..p.len(){if k[i][j]>0.&&g[i][j]==0.{if i==j{lost_holds+=1}else{lost_edges+=1}}}}}
 let a=residuals(p,&k);let b=residuals(p,&g);if a.row>1e-12||a.stationarity>1e-12||a.detailed_balance>1e-12{return Err("kernel numeric residual unresolved")}
 Ok(Kernel{target:p.to_vec(),support:p.iter().enumerate().filter_map(|(i,&v)|if v>0.{Some(i)}else{None}).collect(),ideal_class:classify(p,&k)?,grid_class:classify(p,&g)?,kernel:k,grid_kernel:g,ideal_residuals:a,grid_residuals:b,lost_edges,lost_holds})}
#[derive(Debug,Clone)]
pub struct MhKernel{pub common:Kernel,pub proposal:Vec<Vec<f64>>,pub proposal_grid_counts:Vec<Vec<u64>>,pub acceptance:Vec<Vec<f64>>,pub accept_grid_counts:Vec<Vec<u64>>,pub near_balance_pairs:usize,pub lost_proposal_bins:usize,pub lost_acceptance_bins:usize,pub lost_rejection_bins:usize,pub near_proposal_grid_boundaries:usize,pub near_acceptance_grid_boundaries:usize}
fn mh(target:&[f64],proposal:&[Vec<f64>])->R<(Vec<Dist>,MhKernel)>{weights(target,None)?;let n=target.len();let p=dist(target)?.p;if proposal.len()!=n{return Err("proposal shape")}let rows=proposal.iter().map(|r|{weights(r,Some(n))?;dist(r)}).collect::<R<Vec<_>>>()?;let q:Vec<_>=rows.iter().map(|r|r.p.clone()).collect();let(mut a,mut k,mut g,mut ac)=(vec![vec![0.;n];n],vec![vec![0.;n];n],vec![vec![0.;n];n],vec![vec![0u64;n];n]);let(mut nb,mut lp,mut la,mut lr,mut ng)=(0,0,0,0,0);
 for i in 0..n{a[i][i]=1.;ac[i][i]=M;if p[i]==0.{k[i][i]=1.;g[i][i]=1.;continue;}let mut rej=vec![q[i][i]];let mut gr=vec![rows[i].counts[i]as f64/M as f64];if q[i][i]>0.&&rows[i].counts[i]==0{lp+=1}
 for j in 0..n{if i==j||q[i][j]==0.{continue}if rows[i].counts[j]==0{lp+=1}let f=prod(p[i],q[i][j]);let rev=prod(p[j],q[j][i]);let delta=diff(f,rev);if rev[0]>0.&&delta.abs()<=2e-14*f[0].max(rev[0])&&i<j{nb+=1}let rejected=if delta<=0.{a[i][j]=1.;k[i][j]=q[i][j];0.}else{a[i][j]=(rev[0]/f[0]).min(1.);k[i][j]=(rev[0]/p[i]).min(q[i][j]);delta/p[i]};rej.push(rejected);ac[i][j]=threshold(a[i][j]);if near_grid(a[i][j]){ng+=1}let qp=rows[i].counts[j]as f64/M as f64;let ap=ac[i][j]as f64/M as f64;g[i][j]=qp*ap;gr.push(qp*(1.-ap));if a[i][j]>0.&&ac[i][j]==0{la+=1}if rejected>0.&&ac[i][j]==M{lr+=1}}
 k[i][i]=sum(&rej).min(1.);g[i][i]=sum(&gr);}
 let public=MhKernel{common:inspect(&p,k,g)?,proposal:q,proposal_grid_counts:rows.iter().map(|r|r.counts.clone()).collect(),acceptance:a,accept_grid_counts:ac,near_balance_pairs:nb,lost_proposal_bins:lp,lost_acceptance_bins:la,lost_rejection_bins:lr,near_proposal_grid_boundaries:rows.iter().map(|r|r.near).sum(),near_acceptance_grid_boundaries:ng};Ok((rows,public))}
pub fn mh_kernel(t:&[f64],q:&[Vec<f64>])->R<MhKernel>{Ok(mh(t,q)?.1)}
fn visits(p:&[f64],states:&[usize])->(Vec<usize>,Vec<usize>){let mut v=vec![0;p.len()];for &x in states{v[x]+=1}let u=v.iter().enumerate().filter_map(|(i,&x)|if p[i]>0.&&x==0{Some(i)}else{None}).collect();(v,u)}
#[derive(Debug,Clone)]
pub struct MhPath{pub states:Vec<usize>,pub proposals:Vec<usize>,pub accepted:Vec<bool>,pub accept_count:usize,pub move_count:usize,pub seed:u32,pub visits:Vec<usize>,pub unvisited_positive_states:Vec<usize>}
pub fn mh_sample(target:&[f64],proposal:&[Vec<f64>],mut start:usize,mut seed:u32,steps:usize)->R<MhPath>{let(rows,r)=mh(target,proposal)?;let p=&r.common.target;count(start,0,p.len()-1)?;if p[start]==0.{return Err("start outside target support")}count(steps,0,8192)?;let(mut states,mut proposals,mut accepted,mut accept_count,mut move_count)=(vec![start],vec![],vec![],0,0);
 for _ in 0..steps{let(_,u)=continuous_probability::open_uniform(seed);let j=choose(&rows[start].edges,u)?;let(_,v)=continuous_probability::open_uniform(u);seed=v;let ok=(v as u64)<r.accept_grid_counts[start][j];proposals.push(j);accepted.push(ok);if ok{accept_count+=1;if j!=start{move_count+=1}start=j}states.push(start);}
 let(v,u)=visits(p,&states);Ok(MhPath{states,proposals,accepted,accept_count,move_count,seed,visits:v,unvisited_positive_states:u})}
#[derive(Debug,Clone)]
pub struct GibbsKernel{pub common:Kernel,pub shape:[usize;2],pub conditional_y:Vec<Option<Vec<f64>>>,pub conditional_x:Vec<Option<Vec<f64>>>,pub conditional_y_grid_counts:Vec<Option<Vec<u64>>>,pub conditional_x_grid_counts:Vec<Option<Vec<u64>>>,pub lost_conditional_bins:usize,pub near_conditional_grid_boundaries:usize}
fn conditional(w:&[f64])->R<Option<Dist>>{if w.iter().any(|&v|v>0.){Ok(Some(dist(w)?))}else{Ok(None)}}
fn gibbs(joint:&[Vec<f64>])->R<(Vec<Option<Dist>>,Vec<Option<Dist>>,GibbsKernel)>{let m=count(joint.len(),1,8)?;let n=count(joint[0].len(),1,8)?;if m*n>32{return Err("joint state count")}for r in joint{weights(r,Some(n))?;}
 let w:Vec<_>=joint.iter().flatten().copied().collect();let p=dist(&w)?.p;let rows=joint.iter().map(|r|conditional(r)).collect::<R<Vec<_>>>()?;let cols=(0..n).map(|j|conditional(&joint.iter().map(|r|r[j]).collect::<Vec<_>>())).collect::<R<Vec<_>>>()?;
 let(mut k,mut g)=(vec![vec![0.;m*n];m*n],vec![vec![0.;m*n];m*n]);let mut lost=0;let mut near=0;for r in rows.iter().chain(&cols).flatten(){near+=r.near;lost+=r.p.iter().zip(&r.counts).filter(|(v,c)|**v>0.&&**c==0).count();}
 for i in 0..m{for j in 0..n{let a=i*n+j;if p[a]==0.{k[a][a]=1.;g[a][a]=1.;continue}let row=rows[i].as_ref().ok_or("zero conditional")?;let col=cols[j].as_ref().ok_or("zero conditional")?;for u in 0..m{k[a][u*n+j]+=0.5*col.p[u];g[a][u*n+j]+=0.5*col.counts[u]as f64/M as f64;}for v in 0..n{k[a][i*n+v]+=0.5*row.p[v];g[a][i*n+v]+=0.5*row.counts[v]as f64/M as f64;}}}
 let public=GibbsKernel{common:inspect(&p,k,g)?,shape:[m,n],conditional_y:rows.iter().map(|r|r.as_ref().map(|d|d.p.clone())).collect(),conditional_x:cols.iter().map(|r|r.as_ref().map(|d|d.p.clone())).collect(),conditional_y_grid_counts:rows.iter().map(|r|r.as_ref().map(|d|d.counts.clone())).collect(),conditional_x_grid_counts:cols.iter().map(|r|r.as_ref().map(|d|d.counts.clone())).collect(),lost_conditional_bins:lost,near_conditional_grid_boundaries:near};Ok((rows,cols,public))}
pub fn gibbs_kernel(joint:&[Vec<f64>])->R<GibbsKernel>{Ok(gibbs(joint)?.2)}
#[derive(Debug,Clone)]
pub struct GibbsPath{pub states:Vec<usize>,pub coordinates:Vec<[usize;2]>,pub updates:Vec<usize>,pub move_count:usize,pub seed:u32,pub visits:Vec<usize>,pub unvisited_positive_states:Vec<usize>}
pub fn gibbs_sample(joint:&[Vec<f64>],mut start:usize,mut seed:u32,steps:usize)->R<GibbsPath>{let(rows,cols,r)=gibbs(joint)?;let p=&r.common.target;let n=r.shape[1];count(start,0,p.len()-1)?;if p[start]==0.{return Err("start outside target support")}count(steps,0,8192)?;let(mut states,mut updates,mut move_count)=(vec![start],vec![],0);
 for _ in 0..steps{let(mut i,mut j)=(start/n,start%n);let(_,u)=continuous_probability::open_uniform(seed);let(_,v)=continuous_probability::open_uniform(u);seed=v;if(u as u64)<M/2{updates.push(0);i=choose(&cols[j].as_ref().ok_or("zero conditional")?.edges,seed)?;}else{updates.push(1);j=choose(&rows[i].as_ref().ok_or("zero conditional")?.edges,seed)?;}let next=i*n+j;if next!=start{move_count+=1}start=next;states.push(start);}
 let(v,u)=visits(p,&states);let coordinates=states.iter().map(|&a|[a/n,a%n]).collect();Ok(GibbsPath{states,coordinates,updates,move_count,seed,visits:v,unvisited_positive_states:u})}
#[derive(Debug,Clone)]
pub struct RejectionReference{pub target:Vec<f64>,pub proposal:Vec<f64>,pub proposal_grid_counts:Vec<u64>,pub envelope:f64,pub ideal_acceptance:f64,pub acceptance:Vec<f64>,pub accept_grid_counts:Vec<u64>,pub grid_acceptance:f64,pub lost_target_bins:usize,pub near_proposal_grid_boundaries:usize,pub near_acceptance_grid_boundaries:usize}
fn rejection(target:&[f64],proposal:&[f64])->R<(Dist,RejectionReference)>{weights(target,None)?;weights(proposal,Some(target.len()))?;let p=dist(target)?.p;let q=dist(proposal)?;if p.iter().zip(&q.p).any(|(&v,&w)|v>0.&&w==0.){return Err("proposal lacks target support")}
 let ratios:Vec<_>=p.iter().zip(&q.p).map(|(&v,&w)|if v==0.{0.}else{v/w}).collect();let envelope=ratios.iter().copied().fold(0.,f64::max);let a:Vec<_>=ratios.iter().map(|v|v/envelope).collect();let ac:Vec<_>=a.iter().map(|&v|threshold(v)).collect();let grid=sum(&q.counts.iter().zip(&ac).map(|(&c,&v)|c as f64/M as f64*(v as f64/M as f64)).collect::<Vec<_>>());let lost=p.iter().enumerate().filter(|(i,v)|**v>0.&&(q.counts[*i]==0||ac[*i]==0)).count();let near=a.iter().filter(|&&v|near_grid(v)).count();let r=RejectionReference{target:p,proposal:q.p.clone(),proposal_grid_counts:q.counts.clone(),envelope,ideal_acceptance:1./envelope,acceptance:a,accept_grid_counts:ac,grid_acceptance:grid,lost_target_bins:lost,near_proposal_grid_boundaries:q.near,near_acceptance_grid_boundaries:near};Ok((q,r))}
pub fn rejection_reference(t:&[f64],q:&[f64])->R<RejectionReference>{Ok(rejection(t,q)?.1)}
#[derive(Debug,Clone)]
pub struct RejectionPath{pub complete:bool,pub values:Vec<usize>,pub seed:u32,pub attempts:usize,pub accepted_before_exhaustion:usize}
pub fn rejection_samples(t:&[f64],q:&[f64],mut seed:u32,n:usize,budget:usize)->R<RejectionPath>{let(q,r)=rejection(t,q)?;let initial=seed;count(n,0,8192)?;count(budget,0,8192)?;let mut attempts=0;let mut values=vec![];while values.len()<n&&attempts<budget{let(_,u)=continuous_probability::open_uniform(seed);let j=choose(&q.edges,u)?;let(_,v)=continuous_probability::open_uniform(u);seed=v;attempts+=1;if(seed as u64)<r.accept_grid_counts[j]{values.push(j)}}
 let complete=values.len()==n;let accepted_before_exhaustion=values.len();if !complete{values.clear();seed=initial;}Ok(RejectionPath{complete,values,seed,attempts,accepted_before_exhaustion})}
#[derive(Debug,Clone)]
pub struct ExactCertificate{pub detailed_balance:bool,pub invariant:bool,pub max_balance_numerator:u64,pub max_invariance_numerator:u64}
pub fn exact_kernel_certificate(target:&[u32],kernel:&[Vec<u32>],den:u32)->R<ExactCertificate>{let n=count(target.len(),1,32)?;if den==0||den>1<<24||target.iter().any(|&v|v>1<<20)||target.iter().all(|&v|v==0)||kernel.len()!=n{return Err("certificate shape")}for row in kernel{if row.len()!=n||row.iter().any(|&v|v>den)||row.iter().map(|&v|v as u64).sum::<u64>()!=den as u64{return Err("exact row sum")}}
 let(mut b,mut s)=(0u64,0u64);for i in 0..n{let mut v=0u64;for j in 0..n{let p=target[i]as u64*kernel[i][j]as u64;let q=target[j]as u64*kernel[j][i]as u64;b=b.max(p.abs_diff(q));v+=q;}s=s.max(v.abs_diff(target[i]as u64*den as u64));}Ok(ExactCertificate{detailed_balance:b==0,invariant:s==0,max_balance_numerator:b,max_invariance_numerator:s})}
fn gcd(mut a:u64,mut b:u64)->u64{while b!=0{let r=a%b;a=b;b=r}a}
pub fn exact_mh_acceptance(target:&[u32],proposal:&[Vec<u32>],i:usize,j:usize)->R<[u64;2]>{let n=count(target.len(),1,32)?;if target.iter().any(|&v|v>4096)||proposal.len()!=n{return Err("shape or integer bound")}let mut rows=vec![];for r in proposal{if r.len()!=n||r.iter().any(|&v|v>4096){return Err("proposal shape or bound")}let s=r.iter().map(|&v|v as u64).sum::<u64>();if s==0{return Err("zero proposal row")}rows.push(s)}
 count(i,0,n-1)?;count(j,0,n-1)?;if target[i]==0{return Err("start outside target support")}if proposal[i][j]==0||target[j]==0{return Ok([0,1])}let num=target[j]as u64*proposal[j][i]as u64*rows[i];let den=target[i]as u64*proposal[i][j]as u64*rows[j];if num>=den{return Ok([1,1])}let g=gcd(num,den);Ok([num/g,den/g])}
#[derive(Debug,Clone)]
pub struct Diagnostics{pub burn_in:usize,pub thin:usize,pub count:usize,pub mean:f64,pub variance:f64,pub autocorrelation:Vec<Option<f64>>,pub tau:Option<f64>,pub ess:Option<f64>,pub used_lags:usize,pub window_exhausted:bool,pub negative_correlation:bool,pub constant:bool}
pub fn mcmc_diagnostics(values:&[f64],burn_in:usize,max_lag:usize,thin:usize)->R<Diagnostics>{let N=count(values.len(),2,8193)?;for &x in values{real(x,-1e6,1e6)?;if x!=0.&&x.abs()<2f64.powi(-200){return Err("observable magnitude below resolution domain")}}count(burn_in,0,N-2)?;count(thin,1,N)?;let x:Vec<_>=values[burn_in..].iter().step_by(thin).copied().collect();let n=count(x.len(),2,8193)?;count(max_lag,0,256.min(n-1))?;let off:Vec<_>=x.iter().map(|v|v-x[0]).collect();let scale=off.iter().map(|v|v.abs()).fold(0.,f64::max);
 if scale==0.{return Ok(Diagnostics{burn_in,thin,count:n,mean:x[0],variance:0.,autocorrelation:vec![None;max_lag+1],tau:None,ess:None,used_lags:0,window_exhausted:false,negative_correlation:false,constant:true})}
 let u:Vec<_>=off.iter().map(|v|v/scale).collect();let mu=sum(&u)/n as f64;let c:Vec<_>=u.iter().map(|v|v-mu).collect();let den=sum(&c.iter().map(|v|v*v).collect::<Vec<_>>());let mut rho=vec![1.];for lag in 1..=max_lag{rho.push(sum(&c[..n-lag].iter().zip(&c[lag..]).map(|(a,b)|a*b).collect::<Vec<_>>())/den)}
 let(mut tau,mut used_lags,mut window_exhausted)=(1.,0,true);for lag in (1..max_lag).step_by(2){let pair=rho[lag]+rho[lag+1];if pair<=0.{window_exhausted=false;break}tau+=2.*pair;used_lags=lag+1}
 let negative_correlation=rho.iter().any(|&v|v<0.);Ok(Diagnostics{burn_in,thin,count:n,mean:if scale<=x[0].abs()/2.{x[0]+sum(&off)/n as f64}else{sum(&x)/n as f64},variance:scale*scale*den/(n-1)as f64,autocorrelation:rho.into_iter().map(Some).collect(),tau:if max_lag<2{None}else{Some(tau)},ess:if max_lag<2{None}else{Some(n as f64/tau)},used_lags,window_exhausted,negative_correlation,constant:false})}

#[cfg(test)]
mod mcmc_tests {
 use super::*;
 fn ns(s:&str)->Vec<f64>{if s=="-"{vec![]}else{s.split(',').map(|x|if x=="null"{f64::NAN}else{x.parse().unwrap()}).collect()}}
 fn ints<T:std::str::FromStr>(s:&str)->Vec<T> where T::Err:std::fmt::Debug {if s=="-"{vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
 fn mat(s:&str)->Vec<Vec<f64>>{s.split(';').map(ns).collect()}
 fn imat<T:std::str::FromStr>(s:&str)->Vec<Vec<T>> where T::Err:std::fmt::Debug {s.split(';').map(ints).collect()}
 fn at<T:std::str::FromStr>(s:&str)->T where T::Err:std::fmt::Debug{s.parse().unwrap()}
 fn near(x:f64,y:f64,rel:bool){if y.is_nan(){assert!(x.is_nan());}else{assert!((x-y).abs()<=2e-11*if rel{y.abs().max(1e-300)}else{y.abs().max(1.)},"{} != {}",x,y);}}
 fn cmp(a:&[f64],b:&[f64]){assert_eq!(a.len(),b.len());for(&x,&y)in a.iter().zip(b){near(x,y,false)}}
 fn matrix(a:&[Vec<f64>],b:&[Vec<f64>]){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){cmp(x,y)}}
 fn grid(a:&[u64],b:&[u64],n:usize){assert_eq!(a.len(),b.len());for(&x,&y)in a.iter().zip(b){assert!(x==y||(n>0&&x.abs_diff(y)<=1));}}
 fn grids(a:&[Vec<u64>],b:&[Vec<u64>],n:usize){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){grid(x,y,n)}}
 fn cls(c:&Class,b:&[i64],n:usize){let a=[c.irreducible as i64,c.period.map(|x|x as i64).unwrap_or(-1),c.aperiodic.map(|x|x as i64).unwrap_or(-1)];assert!(a==b||n>0);}
 fn flag(x:&str)->bool{x=="1"}
 #[test]
 fn independent_fixtures(){
 let files=[include_str!("../tests/mcmc-fixtures-1.tsv"),include_str!("../tests/mcmc-fixtures-2.tsv"),include_str!("../tests/mcmc-fixtures-3.tsv"),include_str!("../tests/mcmc-fixtures-4.tsv"),include_str!("../tests/mcmc-fixtures-5.tsv")];let mut count=0;
 for l in files.iter().flat_map(|x|x.lines()).filter(|l|!l.starts_with('#')){let z:Vec<_>=l.split('\t').collect();let a=&z[1..];count+=1;match z[0]{
 "M"=>{let r=mh_kernel(&ns(a[0]),&mat(a[1])).unwrap();cmp(&r.common.target,&ns(a[2]));matrix(&r.proposal,&mat(a[3]));matrix(&r.common.kernel,&mat(a[4]));matrix(&r.acceptance,&mat(a[5]));grids(&r.proposal_grid_counts,&imat(a[6]),r.near_proposal_grid_boundaries);grids(&r.accept_grid_counts,&imat(a[7]),r.near_acceptance_grid_boundaries);matrix(&r.common.grid_kernel,&mat(a[8]));cls(&r.common.ideal_class,&ints(a[9]),r.near_balance_pairs);cls(&r.common.grid_class,&ints(a[10]),r.near_proposal_grid_boundaries+r.near_acceptance_grid_boundaries);}
 "H"=>{let r=mh_sample(&ns(a[0]),&mat(a[1]),at(a[2]),at(a[3]),at(a[4])).unwrap();assert_eq!(r.states,ints::<usize>(a[5]));assert_eq!(r.proposals,ints::<usize>(a[6]));assert_eq!(r.accepted.iter().map(|&v|v as usize).collect::<Vec<_>>(),ints::<usize>(a[7]));assert_eq!([r.accept_count,r.move_count,r.seed as usize],[at(a[8]),at(a[9]),at(a[10])]);}
 "G"=>{let r=gibbs_kernel(&mat(a[0])).unwrap();cmp(&r.common.target,&ns(a[1]));matrix(&r.common.kernel,&mat(a[2]));matrix(&r.common.grid_kernel,&mat(a[3]));cls(&r.common.ideal_class,&ints(a[4]),0);cls(&r.common.grid_class,&ints(a[5]),r.near_conditional_grid_boundaries);for (v,s) in [(&r.conditional_y_grid_counts,a[6]),(&r.conditional_x_grid_counts,a[7])].iter(){let rows:Vec<_>=s.split(';').collect();assert_eq!(v.len(),rows.len());for (x,y) in v.iter().zip(rows){if y=="-"{assert!(x.is_none())}else{grid(x.as_ref().unwrap(),&ints(y),r.near_conditional_grid_boundaries)}}}}
 "T"=>{let r=gibbs_sample(&mat(a[0]),at(a[1]),at(a[2]),at(a[3])).unwrap();assert_eq!(r.states,ints::<usize>(a[4]));assert_eq!(r.updates,ints::<usize>(a[5]));assert_eq!(r.move_count,at(a[6]));assert_eq!(r.seed,at(a[7]));}
 "R"=>{let r=rejection_reference(&ns(a[0]),&ns(a[1])).unwrap();cmp(&r.target,&ns(a[5]));cmp(&r.proposal,&ns(a[6]));near(r.envelope,at(a[7]),true);cmp(&r.acceptance,&ns(a[8]));grid(&r.proposal_grid_counts,&ints(a[9]),r.near_proposal_grid_boundaries);grid(&r.accept_grid_counts,&ints(a[10]),r.near_acceptance_grid_boundaries);near(r.grid_acceptance,at(a[11]),false);let s=rejection_samples(&ns(a[0]),&ns(a[1]),at(a[2]),at(a[3]),at(a[4])).unwrap();assert_eq!(s.complete,flag(a[12]));assert_eq!(s.values,ints::<usize>(a[13]));assert_eq!([s.seed as usize,s.attempts,s.accepted_before_exhaustion],[at(a[14]),at(a[15]),at(a[16])]);}
 "X"=>{let r=exact_kernel_certificate(&ints(a[0]),&imat(a[1]),at(a[2])).unwrap();assert_eq!(r.detailed_balance,flag(a[3]));assert_eq!(r.invariant,flag(a[4]));assert_eq!(r.max_balance_numerator,at(a[5]));assert_eq!(r.max_invariance_numerator,at(a[6]));}
 "A"=>{assert_eq!(exact_mh_acceptance(&ints(a[0]),&imat(a[1]),at(a[2]),at(a[3])).unwrap(),[at(a[4]),at(a[5])]);}
 "D"=>{let r=mcmc_diagnostics(&ns(a[0]),at(a[1]),at(a[2]),at(a[3])).unwrap();assert_eq!(r.count,at(a[4]));near(r.mean,at(a[5]),true);near(r.variance,at(a[6]),true);cmp(&r.autocorrelation.iter().map(|x|x.unwrap_or(f64::NAN)).collect::<Vec<_>>(),&ns(a[7]));cmp(&[r.tau.unwrap_or(f64::NAN),r.ess.unwrap_or(f64::NAN)],&ns(a[8]));assert_eq!([r.used_lags,r.window_exhausted as usize,r.negative_correlation as usize,r.constant as usize],[at(a[9]),at(a[10]),at(a[11]),at(a[12])]);}
 _=>panic!("fixture type")
 }}
 assert_eq!(count,285);
 }
 #[test]
 fn guard_replay_and_edge_cases(){
 let q=vec![vec![0.,1.],vec![1.,0.]];let r=mh_kernel(&[1.,2f64.powi(-399)],&q).unwrap();assert!(r.common.kernel[0][1]>0.&&r.common.grid_kernel[0][1]==0.&&r.common.ideal_class.irreducible&&!r.common.grid_class.irreducible);assert!(mh_kernel(&[1.,2f64.powi(-401)],&q).is_err());
 let h=mh_kernel(&[1.,f64::from_bits(1f64.to_bits()+1)],&q).unwrap();assert!(h.common.kernel[1][1]>0.&&h.common.grid_kernel[1][1]==0.&&h.common.ideal_class.period==Some(1)&&h.common.grid_class.period==Some(2)&&h.common.lost_holds>0&&h.near_balance_pairs>0&&h.lost_rejection_bins>0);
 assert!(mh_sample(&[1.,0.],&q,1,42,1).is_err());assert_eq!(mh_kernel(&[4.,6.],&[vec![3.,2.],vec![0.,1.]]).unwrap().common.kernel,vec![vec![1.,0.],vec![0.,1.]]);
 let Q=vec![vec![1.,2.,3.],vec![3.,1.,2.],vec![1.,1.,1.]];let w=[1.,2.,3.];let r=mh_sample(&w,&Q,0,42,30).unwrap();let p=mh_sample(&w,&Q,0,42,10).unwrap();let t=mh_sample(&w,&Q,*p.states.last().unwrap(),p.seed,20).unwrap();assert_eq!([p.states,t.states[1..].to_vec()].concat(),r.states);assert_eq!([p.proposals,t.proposals].concat(),r.proposals);assert_eq!(t.seed,r.seed);
 let W=vec![vec![1.,2.],vec![3.,4.]];let r=gibbs_sample(&W,0,42,30).unwrap();let p=gibbs_sample(&W,0,42,10).unwrap();let t=gibbs_sample(&W,*p.states.last().unwrap(),p.seed,20).unwrap();assert_eq!([p.states,t.states[1..].to_vec()].concat(),r.states);assert_eq!([p.updates,t.updates].concat(),r.updates);assert_eq!(t.seed,r.seed);
 let f=rejection_samples(&[1.,1.],&[1.,1.],42,4,2).unwrap();assert!(!f.complete&&f.values.is_empty()&&f.seed==42&&f.attempts==2&&f.accepted_before_exhaustion==2);assert!(rejection_reference(&[1.,1.],&[1.,0.]).is_err());
 let c=exact_kernel_certificate(&[1,1,1],&[vec![0,4,0],vec![0,0,4],vec![4,0,0]],4).unwrap();assert!(c.invariant&&!c.detailed_balance);assert!(exact_kernel_certificate(&[1,1],&[vec![2,3],vec![2,2]],4).is_err());assert!(exact_mh_acceptance(&[0,1],&[vec![1,1],vec![1,1]],0,1).is_err());
 let d=mcmc_diagnostics(&[0.,1.,0.,1.,0.,1.],0,4,1).unwrap();assert_eq!(d.ess,Some(6.));assert!(d.negative_correlation&&!d.window_exhausted);assert_eq!(mcmc_diagnostics(&[0.1_f64,0.1,0.1],0,2,1).unwrap().ess,None);assert!(mcmc_diagnostics(&[1.,2.],0,2,1).is_err());
 }
}
