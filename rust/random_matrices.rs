//! Finite Gaussian matrices, bounded cyclic Jacobi and spectral diagnostics.
#[derive(Clone,Copy,Debug,PartialEq)] pub enum Ensemble { Goe,Gue,Wishart }
fn shape(kind:Ensemble,n:usize,m:usize)->Result<usize,&'static str>{
    if n==0||n>16||m==0||m>32||(kind!=Ensemble::Wishart&&m!=n){return Err("bad ensemble shape")}
    Ok(match kind{Ensemble::Goe=>n*(n+1)/2,Ensemble::Gue=>n*n,Ensemble::Wishart=>n*m})
}
pub fn ensemble_normals(kind:Ensemble,n:usize,m:usize,mut seed:u32)->Result<Vec<f64>,&'static str>{
    let count=shape(kind,n,m)?;let mut u=||{seed=seed.wrapping_mul(1664525).wrapping_add(1013904223);(seed as f64+0.5)/4294967296.};
    let mut a=vec![];while a.len()<count{let r=(-2.*u().ln()).sqrt();let p=2.*std::f64::consts::PI*u();a.push(r*p.cos());if a.len()<count{a.push(r*p.sin())}}Ok(a)
}
pub type Matrix=Vec<Vec<f64>>;
pub fn ensemble_matrix(kind:Ensemble,n:usize,m:usize,z:&[f64])->Result<(Matrix,Matrix),&'static str>{
    let count=shape(kind,n,m)?;if z.len()!=count||z.iter().any(|x|!x.is_finite()||x.abs()>1e6||(*x!=0.&&x.abs()<1e-70)){return Err("bad normal variates")}
    let mut re=vec![vec![0.;n];n];let mut im=re.clone();let mut p=0;
    if kind==Ensemble::Wishart{for i in 0..n{for j in i..n{let mut v=0.;for k in 0..m{v+=z[i*m+k]*z[j*m+k]/m as f64}re[i][j]=v;re[j][i]=v}}}
    else{for i in 0..n{for j in i..n{let scale=match(kind,i==j){(Ensemble::Goe,true)=>(2./n as f64).sqrt(),(Ensemble::Gue,false)=>1./(2.*n as f64).sqrt(),_=>1./(n as f64).sqrt()};let v=z[p]*scale;p+=1;re[i][j]=v;re[j][i]=v;if kind==Ensemble::Gue&&i!=j{let v=z[p]*scale;p+=1;im[i][j]=v;im[j][i]=-v}}}}
    Ok((re,im))
}
fn maxabs(a:&Matrix)->f64{a.iter().flatten().map(|x|x.abs()).fold(0.,f64::max)}
fn jacobi_core(mut a:Matrix,vectors:bool)->Result<(Vec<f64>,Matrix,usize),&'static str>{
    let n=a.len();let scale=maxabs(&a);let mut q=(0..n).map(|i|(0..n).map(|j|if i==j{1.}else{0.}).collect::<Vec<f64>>()).collect::<Matrix>();if scale==0.{return Ok((vec![0.;n],q,0))}
    for row in &mut a{for x in row{*x/=scale}}
    for sweep in 0..=80{
        let mut off: f64=0.;for i in 0..n{for j in i+1..n{off=off.max(a[i][j].abs())}}
        if off<=2e-15{let mut ids=(0..n).collect::<Vec<_>>();ids.sort_by(|&i,&j|a[i][i].partial_cmp(&a[j][j]).unwrap());let v=ids.iter().map(|&i|a[i][i]*scale).collect();let q=q.iter().map(|r|ids.iter().map(|&i|r[i]).collect()).collect();return Ok((v,q,sweep))}
        if sweep==80{break}
        for i in 0..n{for j in i+1..n{let b=a[i][j];if b.abs()<=2e-15{continue}let d=a[j][j]-a[i][i];let t=2.*b/(d+if d<0.{-d.hypot(2.*b)}else{d.hypot(2.*b)});let c=1./(1.+t*t).sqrt();let s=t*c;
            if vectors{for row in &mut q{let (u,v)=(row[i],row[j]);row[i]=c*u-s*v;row[j]=s*u+c*v;}}
            a[i][i]-=t*b;a[j][j]+=t*b;a[i][j]=0.;a[j][i]=0.;
            for k in 0..n{if k!=i&&k!=j{let(u,v)=(a[k][i],a[k][j]);let x=c*u-s*v;let y=s*u+c*v;a[k][i]=x;a[i][k]=x;a[k][j]=y;a[j][k]=y;}}
        }}
    }Err("Jacobi failed to converge")
}
fn jacobi(a:Matrix)->Result<Vec<f64>,&'static str>{Ok(jacobi_core(a,false)?.0)}
#[derive(Debug,PartialEq)]pub struct Histogram{pub counts:Vec<usize>,pub below:usize,pub above:usize}
pub fn spectral_histogram(values:&[f64],edges:&[f64])->Result<Histogram,&'static str>{
    if values.len()>16||values.iter().any(|x|!x.is_finite())||edges.len()<2||edges.len()>129||edges.iter().any(|x|!x.is_finite())||edges.windows(2).any(|w|w[0]>=w[1]){return Err("bad histogram")}
    let mut h=Histogram{counts:vec![0;edges.len()-1],below:0,above:0};for &x in values{if x<edges[0]{h.below+=1}else if x>edges[edges.len()-1]{h.above+=1}else{let mut i=0;while i<h.counts.len()-1&&x>=edges[i+1]{i+=1}h.counts[i]+=1}}Ok(h)
}
#[derive(Debug)]pub struct Spectrum{pub values:Vec<f64>,pub spacings:Vec<f64>,pub moment1:f64,pub moment2:f64,pub histogram:Histogram}
pub fn ensemble_spectrum(kind:Ensemble,n:usize,m:usize,z:&[f64],edges:&[f64])->Result<Spectrum,&'static str>{
    let(re,im)=ensemble_matrix(kind,n,m,z)?;
    let values=if kind==Ensemble::Gue{let block=(0..2*n).map(|i|(0..2*n).map(|j|if i<n&&j>=n{-im[i][j-n]}else if i>=n&&j<n{im[i-n][j]}else{re[i%n][j%n]}).collect()).collect();let scale=maxabs(&block);let v=jacobi(block)?;if v.chunks_exact(2).any(|w|(w[0]-w[1]).abs()>1e-11*scale){return Err("GUE pair mismatch")}v.chunks_exact(2).map(|w|(w[0]+w[1])/2.).collect()}else{jacobi(re.clone())?};
    let mut moment1=0.;let mut moment2=0.;for i in 0..n{moment1+=re[i][i]/n as f64;for j in 0..n{moment2+=(re[i][j]*re[i][j]+im[i][j]*im[i][j])/n as f64}}
    let spacings=values.windows(2).map(|w|w[1]-w[0]).collect();let histogram=spectral_histogram(&values,edges)?;Ok(Spectrum{values,spacings,moment1,moment2,histogram})
}
#[cfg(test)]mod tests{
    use super::*;
    fn arr(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    #[test]fn oracle(){
        let entries=std::fs::read_dir("tests/fixtures").unwrap();
        for f in entries{let p=f.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("random-matrices-"){continue}
            for line in std::fs::read_to_string(p).unwrap().lines(){
                let x=line.split('|').collect::<Vec<_>>();let k=match x[0]{"goe"=>Ensemble::Goe,"gue"=>Ensemble::Gue,_=>Ensemble::Wishart};
                let n=x[1].parse().unwrap();let m=x[2].parse().unwrap();let s=x[11].parse::<f64>().unwrap();let c=shape(k,n,m).unwrap();
                let z=match x[3]{"seed:123456789"=>ensemble_normals(k,n,m,123456789).unwrap(),"zero"=>vec![0.;c],"ones"=>vec![1.;c],"mod3"=>(0..c).map(|i|(i%3) as f64-1.).collect(),v=>arr(v)};
                let g=ensemble_spectrum(k,n,m,&z,&arr(x[4])).unwrap();
                for (a,b) in g.values.iter().zip(arr(x[5])){assert!((a-b).abs()<=2e-12*s+f64::from_bits(1),"{} {} {} {}",x[0],n,a,b)}
                assert!((g.moment1-x[6].parse::<f64>().unwrap()).abs()<=2e-12*s+f64::from_bits(1));
                assert!((g.moment2-x[7].parse::<f64>().unwrap()).abs()<=2e-12*(s*s).max(1e-300));
                assert_eq!(g.histogram.counts,arr(x[8]).iter().map(|v|*v as usize).collect::<Vec<_>>());assert_eq!(g.histogram.below,x[9].parse().unwrap());assert_eq!(g.histogram.above,x[10].parse().unwrap());assert!(g.spacings.iter().all(|x|*x>=0.));
            }
        }
    }
    #[test]fn guards(){
        assert_eq!(spectral_histogram(&[-2.,-1.,0.,1.,2.],&[-1.,0.,1.]).unwrap(),Histogram{counts:vec![1,2],below:1,above:1});
        let n=1i64<<53;
        assert!(spectral_histogram(&[n as f64],&[n as f64,(n+1) as f64]).is_err());
        assert_eq!(spectral_histogram(&[(n+1) as f64],&[(n-1) as f64,n as f64]).unwrap(),Histogram{counts:vec![1],below:0,above:0});
        assert_eq!(spectral_histogram(&[(-n-1) as f64],&[(-n) as f64,(-n+1) as f64]).unwrap(),Histogram{counts:vec![1],below:0,above:0});
        assert_eq!(ensemble_normals(Ensemble::Gue,3,3,42),ensemble_normals(Ensemble::Gue,3,3,42));
        assert!(ensemble_matrix(Ensemble::Goe,1,1,&[1e-71]).is_err());
        assert!(ensemble_matrix(Ensemble::Goe,1,1,&[f64::INFINITY]).is_err());
        assert!(ensemble_matrix(Ensemble::Goe,usize::MAX,1,&[]).is_err());
        assert!(spectral_histogram(&[],&[0.,0.]).is_err());
        assert!(ensemble_spectrum(Ensemble::Wishart,1,1,&[1e-70],&[-1.,1.]).unwrap().moment2>0.);
    }
}

const EPS:f64=f64::EPSILON;
fn spectral_scale(a:&Matrix,limit:usize)->Result<f64,&'static str>{
    let n=a.len();if n==0||n>limit||a.iter().any(|r|r.len()!=n||r.iter().any(|v|!v.is_finite()||v.abs()>1e100||(*v!=0.&&v.abs()<1e-200))){return Err("bad spectral matrix")}
    let sc=maxabs(a);let scale=if sc==0.{1.}else{sc};
    if a.iter().flatten().any(|v|*v!=0.&&(v/scale).abs()<1e-100){return Err("unresolved scale")}Ok(scale)
}
#[derive(Debug)]pub struct Eigen2{pub kind:&'static str,pub values:Option<[[f64;2];2]>,pub discriminant_scaled:f64}
pub fn real_eigen2(a:&Matrix)->Result<Eigen2,&'static str>{
    let scale=spectral_scale(a,2)?;if a.len()!=2{return Err("expected 2x2")}
    let (a,b,c,d)=(a[0][0],a[0][1],a[1][0],a[1][1]);let (x,y,z,w)=(a/scale,b/scale,c/scale,d/scale);
    let center=a/2.+d/2.;let h=(a/2.-d/2.)/scale;let m=center/scale;let exact=[a,b,c,d].iter().all(|v|v.fract()==0.&&v.abs()<=16777216.);
    let delta=if exact{((a-d)*(a-d)+4.*b*c)/4./scale/scale}else{h*h+y*z};
    let unresolved=||Eigen2{kind:"unresolved",values:None,discriminant_scaled:delta};
    let (roots,kind)=if b==0.||c==0.{([[a.min(d),0.],[a.max(d),0.]],if a!=d{"real"}else if b==0.&&c==0.{"scalar"}else{"defective"})}
    else if !exact&&delta.abs()<=64.*EPS*(h*h+(y*z).abs()){return Ok(unresolved())}
    else if delta==0.{([[center,0.];2],"defective")}
    else if delta<0.{([[center,-(-delta).sqrt()*scale],[center,(-delta).sqrt()*scale]],"complex")}
    else{let r=delta.sqrt();let large=m+if m<0.{-r}else{r};let det=if exact{(a*d-b*c)/scale/scale}else{x*w-y*z};
        if !exact&&det.abs()<=64.*EPS*((x*w).abs()+(y*z).abs()){return Ok(unresolved())}
        let u=large*scale;let v=det/large*scale;if u==v{return Ok(unresolved())}([[u.min(v),0.],[u.max(v),0.]],"real")};
    if roots.iter().flatten().any(|v|!v.is_finite()){return Ok(unresolved())}Ok(Eigen2{kind,values:Some(roots),discriminant_scaled:delta})
}
fn sp_dot(a:&[f64],b:&[f64])->f64{let(mut s,mut c)=(0f64,0f64);for (&u,&v) in a.iter().zip(b){let p=u*v;let t=s+p;c+=if s.abs()>=p.abs(){(s-t)+p}else{(p-t)+s};s=t;}s+c}
fn sp_norm(a:impl Iterator<Item=f64>)->f64{a.fold(0f64,|s,v|s.hypot(v))}
fn sp_columns(q:&Matrix)->Matrix{(0..q.len()).map(|j|q.iter().map(|r|r[j]).collect()).collect()}
#[derive(Debug)]pub struct EigenPairs{pub values:Vec<f64>,pub vectors:Matrix,pub scale:f64,pub sweeps:usize,pub residuals_scaled:Vec<f64>,pub orthogonality_residual:f64}
pub fn symmetric_eigen(a:&Matrix)->Result<EigenPairs,&'static str>{
    let scale=spectral_scale(a,32)?;let n=a.len();if (0..n).any(|i|(0..n).any(|j|a[i][j]!=a[j][i])){return Err("expected exact stored symmetry")}
    let s:Matrix=a.iter().map(|r|r.iter().map(|v|v/scale).collect()).collect();let(ls,q,sweeps)=jacobi_core(s.clone(),true)?;let cols=sp_columns(&q);
    let residuals:Vec<_>=cols.iter().enumerate().map(|(j,v)|sp_norm(s.iter().enumerate().map(|(i,r)|sp_dot(r,v)-ls[j]*v[i]))).collect();
    let orth=sp_norm(cols.iter().enumerate().flat_map(|(i,u)|cols.iter().enumerate().map(move |(j,v)|sp_dot(u,v)-if i==j{1.}else{0.})));
    if sp_norm(residuals.iter().copied())>64.*n as f64*EPS||orth>64.*n as f64*EPS{return Err("unresolved eigenpairs")}
    Ok(EigenPairs{values:ls.iter().map(|v|v*scale).collect(),vectors:q,scale,sweeps,residuals_scaled:residuals,orthogonality_residual:orth})
}
fn boundary(v:f64,scale:f64)->Result<f64,&'static str>{let z=v/scale;if !v.is_finite()||v.abs()>1e100||(v!=0.&&v.abs()<1e-200)||!z.is_finite()||(v!=0.&&z.abs()<1e-100){return Err("bad spectral boundary")}Ok(z)}
#[derive(Debug)]pub struct SpectralProjector{pub projector:Matrix,pub rank:usize,pub indices:Vec<usize>,pub margin_scaled:f64,pub gap_scaled:Option<f64>,pub sensitivity:f64}
pub fn spectral_projector(a:&Matrix,lo:f64,hi:f64)->Result<SpectralProjector,&'static str>{
    let e=symmetric_eigen(a)?;let n=a.len();let l=boundary(lo,e.scale)?;let h=boundary(hi,e.scale)?;let ls:Vec<_>=e.values.iter().map(|v|v/e.scale).collect();let margin=64.*n as f64*EPS;
    if l>=h||ls.iter().any(|v|(v-l).abs().min((v-h).abs())<=margin){return Err("unresolved spectral interval")}
    let ids:Vec<_>=(0..n).filter(|&i|l<ls[i]&&ls[i]<h).collect();let other:Vec<_>=(0..n).filter(|&i|!(l<ls[i]&&ls[i]<h)).collect();
    let gap=if ids.is_empty()||other.is_empty(){None}else{Some(ids.iter().flat_map(|&i|other.iter().map(|&j|(ls[i]-ls[j]).abs()).collect::<Vec<_>>()).fold(f64::INFINITY,f64::min))};
    let sensitivity=gap.map_or(0.,|g|(sp_norm(e.residuals_scaled.iter().copied())+8.*n as f64*EPS)/g);
    if !sensitivity.is_finite()||sensitivity>1e-6{return Err("unresolved spectral subspace")}
    let q=e.vectors;let p=q.iter().enumerate().map(|(i,r)|q.iter().enumerate().map(|(j,s)|if ids.len()==n{if i==j{1.}else{0.}}else{sp_dot(&ids.iter().map(|&k|r[k]).collect::<Vec<_>>(),&ids.iter().map(|&k|s[k]).collect::<Vec<_>>())}).collect()).collect();
    Ok(SpectralProjector{projector:p,rank:ids.len(),indices:ids,margin_scaled:margin,gap_scaled:gap,sensitivity})
}
#[derive(Debug)]pub struct SymmetricResolvent{pub matrix:Matrix,pub distance_scaled:f64,pub residual:f64}
pub fn symmetric_resolvent(a:&Matrix,shift:f64)->Result<SymmetricResolvent,&'static str>{
    let e=symmetric_eigen(a)?;let n=a.len();let z=boundary(shift,e.scale)?;let d:Vec<_>=e.values.iter().map(|v|v/e.scale-z).collect();let distance=d.iter().map(|v|v.abs()).fold(f64::INFINITY,f64::min);
    if distance<=64.*n as f64*EPS{return Err("unresolved spectral shift")}
    let q=&e.vectors;let r:Matrix=q.iter().map(|row|q.iter().map(|s|sp_dot(&row.iter().zip(&d).map(|(v,t)|v/t).collect::<Vec<_>>(),s)/e.scale).collect()).collect();
    if r.iter().flatten().any(|v|!v.is_finite()){return Err("unresolved resolvent")}
    let b:Matrix=a.iter().enumerate().map(|(i,row)|row.iter().enumerate().map(|(j,v)|v/e.scale-if i==j{z}else{0.}).collect()).collect();
    let c=sp_columns(&r.iter().map(|row|row.iter().map(|v|v*e.scale).collect()).collect());
    let residual=sp_norm(b.iter().enumerate().flat_map(|(i,row)|c.iter().enumerate().map(move |(j,col)|sp_dot(row,col)-if i==j{1.}else{0.})));
    if !residual.is_finite()||residual>1e-8{return Err("unresolved resolvent residual")}
    Ok(SymmetricResolvent{matrix:r,distance_scaled:distance,residual})
}

#[cfg(test)]mod spectral_depth_tests{
use super::*;
fn arr(s:&str)->Vec<f64>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
fn mat(a:Vec<f64>,n:usize)->Matrix{a.chunks(n).map(|r|r.to_vec()).collect()}
fn flat(a:&Matrix)->Vec<f64>{a.iter().flatten().copied().collect()}
fn close(a:&[f64],b:&[f64],s:f64){assert_eq!(a.len(),b.len());for (&u,&v) in a.iter().zip(b){assert!((u-v).abs()<=5e-12*s+f64::from_bits(1),"{} vs {} scale {}",u,v,s);}}
#[test]fn fixtures(){for f in std::fs::read_dir("tests/fixtures").unwrap(){let p=f.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("symmetric-spectral-depth-"){continue}for l in std::fs::read_to_string(p).unwrap().lines(){
 let x=l.split('|').collect::<Vec<_>>();
 if x[0]=="E"{let a=mat(arr(x[1]),2);let sc=maxabs(&a);let g=real_eigen2(&a).unwrap();assert_eq!(g.kind,x[2]);if let Some(v)=g.values{close(&v.iter().flatten().copied().collect::<Vec<_>>(),&arr(x[3]),if sc==0.{1.}else{sc});}else{assert_eq!(x[2],"unresolved")}continue}
 let n=x[1].parse().unwrap();let a=mat(arr(x[2]),n);let sc=maxabs(&a);let s=if sc==0.{1.}else{sc};
 match x[0]{"S"=>{let g=symmetric_eigen(&a).unwrap();close(&g.values,&arr(x[3]),s);assert!(sp_norm(g.residuals_scaled.iter().copied())<5e-13);assert!(g.orthogonality_residual<5e-13)},
 "P"=>{let v=arr(x[3]);let g=spectral_projector(&a,v[0],v[1]).unwrap();assert_eq!(g.rank,x[4].parse::<usize>().unwrap());close(&flat(&g.projector),&arr(x[5]),1.)},
 "R"=>{let g=symmetric_resolvent(&a,x[3].parse().unwrap()).unwrap();let v=arr(x[4]);let sc=v.iter().map(|v|v.abs()).fold(0.,f64::max);close(&flat(&g.matrix),&v,if sc==0.{1.}else{sc});assert!(g.residual<1e-10)},_=>panic!("unknown fixture")}
}}}
#[test]fn guards_and_cap(){
 let a:Matrix=(0..32).map(|i|(0..32).map(|j|if i==j{2.}else if (i^1)==j{1.}else{0.}).collect()).collect();
 let e=symmetric_eigen(&a).unwrap();close(&e.values,&[vec![1.;16],vec![3.;16]].concat(),1.);assert_eq!(spectral_projector(&a,0.,2.).unwrap().rank,16);assert!(symmetric_resolvent(&a,0.).unwrap().residual<1e-10);
 for a in [vec![],vec![vec![1.,2.]],vec![vec![f64::INFINITY]],vec![vec![1e101]],vec![vec![1e-201]],vec![vec![1.,0.],vec![0.,1e-101]],vec![vec![1.,2.],vec![3.,1.]],vec![vec![0.;33];33]].iter(){assert!(symmetric_eigen(a).is_err())}
 assert!(spectral_projector(&vec![vec![1.]],1.,2.).is_err());assert!(spectral_projector(&vec![vec![1.]],2.,0.).is_err());assert!(symmetric_resolvent(&vec![vec![1.]],1.).is_err());assert!(symmetric_resolvent(&vec![vec![1.]],f64::INFINITY).is_err());
 let t=1i64<<53;assert_eq!(real_eigen2(&vec![vec![t as f64,1.],vec![0.,(t+1) as f64]]).unwrap().kind,"defective");
 let a=5e99f64;let d=-f64::from_bits(a.to_bits()-1);let g=real_eigen2(&vec![vec![a,9e99],vec![-1e100,d]]).unwrap();assert_eq!(g.kind,"complex");assert_eq!(g.values.unwrap()[0][0],a/2.+d/2.);
 assert_eq!(real_eigen2(&vec![vec![1e100,1e100],vec![-1e100,-1e100]]).unwrap().kind,"unresolved");assert_eq!(real_eigen2(&vec![vec![1e100,1e100],vec![1e100,1e100]]).unwrap().kind,"unresolved");
 let a=vec![vec![1.,2e-15],vec![2e-15,1.+1e-13]];let mid=(a[0][0]+a[1][1])/2.;assert_eq!(spectral_projector(&a,0.5,mid).unwrap_err(),"unresolved spectral subspace");
 let c=spectral_projector(&vec![vec![1.,2e-15,0.],vec![2e-15,1.+1e-13,0.],vec![0.,0.,3.]],0.5,1.5).unwrap();assert_eq!(c.rank,2);close(&flat(&c.projector),&[1.,0.,0.,0.,1.,0.,0.,0.,0.],1.);assert!(c.sensitivity<1e-6);
 assert_eq!(spectral_projector(&a,0.5,1.5).unwrap().projector,vec![vec![1.,0.],vec![0.,1.]]);assert_eq!(spectral_projector(&a,-1.,0.).unwrap().projector,vec![vec![0.;2];2]);
}
}
