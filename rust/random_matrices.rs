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
    let count=shape(kind,n,m)?;if z.len()!=count||z.iter().any(|x|!x.is_finite()||x.abs()>1e6){return Err("bad normal variates")}
    let mut re=vec![vec![0.;n];n];let mut im=re.clone();let mut p=0;
    if kind==Ensemble::Wishart{for i in 0..n{for j in i..n{let mut v=0.;for k in 0..m{v+=z[i*m+k]*z[j*m+k]/m as f64}re[i][j]=v;re[j][i]=v}}}
    else{for i in 0..n{for j in i..n{let scale=match(kind,i==j){(Ensemble::Goe,true)=>(2./n as f64).sqrt(),(Ensemble::Gue,false)=>1./(2.*n as f64).sqrt(),_=>1./(n as f64).sqrt()};let v=z[p]*scale;p+=1;re[i][j]=v;re[j][i]=v;if kind==Ensemble::Gue&&i!=j{let v=z[p]*scale;p+=1;im[i][j]=v;im[j][i]=-v}}}}
    Ok((re,im))
}
fn maxabs(a:&Matrix)->f64{a.iter().flatten().map(|x|x.abs()).fold(0.,f64::max)}
fn jacobi(mut a:Matrix)->Result<Vec<f64>,&'static str>{
    let n=a.len();let scale=maxabs(&a);if scale==0.{return Ok(vec![0.;n])}
    for row in &mut a{for x in row{*x/=scale}}
    for sweep in 0..=80{
        let mut off: f64=0.;for i in 0..n{for j in i+1..n{off=off.max(a[i][j].abs())}}
        if off<=2e-15{let mut v=(0..n).map(|i|a[i][i]*scale).collect::<Vec<_>>();v.sort_by(|x,y|x.partial_cmp(y).unwrap());return Ok(v)}
        if sweep==80{break}
        for i in 0..n{for j in i+1..n{let b=a[i][j];if b.abs()<=2e-15{continue}let d=a[j][j]-a[i][i];let t=2.*b/(d+if d<0.{-d.hypot(2.*b)}else{d.hypot(2.*b)});let c=1./(1.+t*t).sqrt();let s=t*c;
            a[i][i]-=t*b;a[j][j]+=t*b;a[i][j]=0.;a[j][i]=0.;
            for k in 0..n{if k!=i&&k!=j{let(u,v)=(a[k][i],a[k][j]);let x=c*u-s*v;let y=s*u+c*v;a[k][i]=x;a[i][k]=x;a[k][j]=y;a[j][k]=y;}}
        }}
    }Err("Jacobi failed to converge")
}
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
