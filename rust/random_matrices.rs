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
