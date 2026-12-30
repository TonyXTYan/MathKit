type R<T>=Result<T,&'static str>;
pub type Rat=[i64;2];
const LIMIT:i128=9007199254740991;
fn integer(x:i64,l:i64,u:i64)->R<i64>{if x<l||x>u{Err("invalid bounded integer")}else{Ok(x)}}
fn vector(v:&[i64],n:usize,l:i64,u:i64)->R<()>{if v.len()!=n||v.iter().any(|&x|x<l||x>u){Err("invalid vector")}else{Ok(())}}
fn rows(a:&[Vec<i64>],max:usize,d:usize,l:i64,u:i64)->R<()>{if a.is_empty()||a.len()>max{return Err("invalid matrix")}for v in a{vector(v,d,l,u)?}Ok(())}
fn f(mut n:i128,mut d:i128)->R<Rat>{if d==0{return Err("zero denominator")}if d<0{n=-n;d=-d}let(mut a,mut b)=(n.abs(),d);while b!=0{(a,b)=(b,a%b)}n/=a;d/=a;if n.abs()>LIMIT||d>LIMIT{Err("reduced rational exceeds safe range")}else{Ok([n as i64,d as i64])}}
fn rat(n:i64)->Rat{[n,1]}
fn ra(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[1] as i128+y[0] as i128*x[1] as i128,x[1] as i128*y[1] as i128)}
fn rs(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[1] as i128-y[0] as i128*x[1] as i128,x[1] as i128*y[1] as i128)}
fn rm(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[0] as i128,x[1] as i128*y[1] as i128)}
fn rd(x:Rat,y:Rat)->R<Rat>{f(x[0] as i128*y[1] as i128,x[1] as i128*y[0] as i128)}
fn dot(x:&[Rat],y:&[Rat])->R<Rat>{let mut z=rat(0);for(&a,&b)in x.iter().zip(y){z=ra(z,rm(a,b)?)?}Ok(z)}
fn choose(n:i64,k:i64)->i128{let k=k.min(n-k);let mut z=1_i128;for i in 1..=k{z=z*(n-i+1) as i128/i as i128;}z}
fn beta_mass(a:i64,b:i64,n:i64,k:i64)->R<Rat>{f(choose(a+k-1,k)*choose(b+n-k-1,n-k),choose(a+b+n-1,n))}
#[derive(Debug,PartialEq)]pub struct FiniteBayes{pub evidence:Rat,pub prior:Vec<Rat>,pub posterior:Option<Vec<Rat>>}
pub fn finite_bayes_exact(p:&[i64],l:&[i64])->R<FiniteBayes>{
 let n=p.len();if n==0||n>128{return Err("invalid support size")}vector(p,n,0,10000)?;vector(l,n,0,10000)?;let mass=p.iter().sum::<i64>();if mass==0{return Err("zero prior mass")}
 let u:Vec<_>=p.iter().zip(l).map(|(a,b)|a*b).collect();let z=u.iter().sum::<i64>();
 Ok(FiniteBayes{evidence:f(z as i128,mass as i128*10000)?,prior:p.iter().map(|&v|f(v as i128,mass as i128)).collect::<R<Vec<_>>>()?,posterior:if z==0{None}else{Some(u.iter().map(|&v|f(v as i128,z as i128)).collect::<R<Vec<_>>>()?)}})
}
#[derive(Debug,PartialEq)]pub struct BetaBinomial{pub posterior:[i64;2],pub count_evidence:Rat,pub mean:Rat,pub variance:Rat,pub predictive:Vec<Rat>}
pub fn beta_binomial_exact(a:i64,b:i64,n:i64,k:i64,future:i64)->R<BetaBinomial>{
 integer(a,1,16)?;integer(b,1,16)?;integer(n,0,16)?;integer(k,0,n)?;integer(future,0,16)?;
 let ap=a+k;let bp=b+n-k;let t=ap+bp;
 Ok(BetaBinomial{posterior:[ap,bp],count_evidence:beta_mass(a,b,n,k)?,mean:f(ap as i128,t as i128)?,variance:f((ap*bp) as i128,(t*t*(t+1)) as i128)?,predictive:(0..=future).map(|j|beta_mass(ap,bp,future,j)).collect::<R<Vec<_>>>()?})
}
type Matrix=Vec<Vec<Rat>>;
fn factor(h:&Matrix)->R<(Matrix,Vec<Rat>)>{
 let n=h.len();let mut l=vec![vec![rat(0);n];n];let mut diag=vec![];
 for j in 0..n{let mut d=h[j][j];for k in 0..j{d=rs(d,rm(rm(l[j][k],l[j][k])?,diag[k])?)?}
   if d[0]<=0{return Err("matrix is not positive definite")}diag.push(d);l[j][j]=rat(1);
   for i in j+1..n{let mut v=h[i][j];for k in 0..j{v=rs(v,rm(rm(l[i][k],l[j][k])?,diag[k])?)?}l[i][j]=rd(v,d)?;}
 }
 for i in 0..n{for j in 0..n{let mut z=rat(0);for k in 0..n{z=ra(z,rm(rm(l[i][k],diag[k])?,l[j][k])?)?}if z!=h[i][j]{return Err("LDL reconstruction failure")}}}
 Ok((l,diag))
}
fn solve(h:&Matrix,l:&Matrix,d:&[Rat],b:&[Rat])->R<(Vec<Rat>,Vec<Rat>)>{
 let n=b.len();let(mut y,mut z,mut x)=(vec![],vec![],vec![rat(0);n]);
 for i in 0..n{let mut v=b[i];for k in 0..i{v=rs(v,rm(l[i][k],y[k])?)?}y.push(v);z.push(rd(v,d[i])?);}
 for i in (0..n).rev(){let mut v=z[i];for k in i+1..n{v=rs(v,rm(l[k][i],x[k])?)?}x[i]=v}
 let residual=h.iter().zip(b).map(|(r,&v)|rs(dot(r,&x)?,v)).collect::<R<Vec<_>>>()?;
 if residual.iter().any(|v|v[0]!=0){return Err("nonzero exact residual")}Ok((x,residual))
}
fn convert(m:&[Vec<i64>])->Matrix{m.iter().map(|r|r.iter().map(|&v|rat(v)).collect()).collect()}
#[derive(Debug,PartialEq)]pub struct SpdSolve{pub l:Matrix,pub diagonal:Vec<Rat>,pub solution:Vec<Rat>,pub residual:Vec<Rat>}
pub fn exact_spd_conditioning_solve(a:&[Vec<i64>],b:&[i64])->R<SpdSolve>{
 let n=a.len();rows(a,6,n,-4096,4096)?;vector(b,n,-4096,4096)?;
 for i in 0..n{for j in 0..i{if a[i][j]!=a[j][i]{return Err("matrix must be symmetric")}}}
 let h=convert(a);let(l,d)=factor(&h)?;let(x,r)=solve(&h,&l,&d,&b.iter().map(|&v|rat(v)).collect::<Vec<_>>())?;
 Ok(SpdSolve{l,diagonal:d,solution:x,residual:r})
}
fn gram(x:&[Vec<i64>],y:&[Vec<i64>])->Vec<Vec<i64>>{x.iter().map(|a|y.iter().map(|b|a.iter().zip(b).map(|(u,v)|u*v).sum()).collect()).collect()}
#[derive(Debug,PartialEq)]pub struct FeatureGaussian{
 pub kernel_train:Vec<Vec<i64>>,pub kernel_cross:Vec<Vec<i64>>,pub kernel_test:Vec<Vec<i64>>,pub system:Vec<Vec<i64>>,
 pub l:Matrix,pub diagonal:Vec<Rat>,pub alpha:Vec<Rat>,pub linear_weights:Vec<Rat>,pub posterior_mean:Vec<Rat>,pub posterior_covariance:Matrix,pub observation_variance:Vec<Rat>,pub residual:Vec<Rat>,pub cross_residuals:Matrix
}
pub fn exact_feature_gaussian(x:&[Vec<i64>],u:&[Vec<i64>],y:&[i64],noise:i64)->R<FeatureGaussian>{
 if x.is_empty()||x[0].is_empty()||x[0].len()>4{return Err("invalid feature dimension")}
 let p=x[0].len();rows(x,6,p,-8,8)?;rows(u,6,p,-8,8)?;vector(y,x.len(),-64,64)?;integer(noise,1,64)?;
 let k=gram(x,x);let c=gram(u,x);let t=gram(u,u);let system=k.iter().enumerate().map(|(i,r)|r.iter().enumerate().map(|(j,&v)|v+if i==j{noise}else{0}).collect()).collect::<Vec<Vec<i64>>>();
 let h=convert(&system);let(l,d)=factor(&h)?;let(alpha,residual)=solve(&h,&l,&d,&y.iter().map(|&v|rat(v)).collect::<Vec<_>>())?;
 let cross=convert(&c);let sol=cross.iter().map(|r|solve(&h,&l,&d,r)).collect::<R<Vec<_>>>()?;
 let mean=cross.iter().map(|r|dot(r,&alpha)).collect::<R<Vec<_>>>()?;
 let cov=t.iter().enumerate().map(|(i,r)|r.iter().enumerate().map(|(j,&v)|rs(rat(v),dot(&cross[i],&sol[j].0)?)).collect::<R<Vec<_>>>()).collect::<R<Matrix>>()?;
 for i in 0..u.len(){if cov[i][i][0]<0{return Err("negative posterior variance")}for j in 0..i{if cov[i][j]!=cov[j][i]{return Err("asymmetric posterior covariance")}}}
 let beta=(0..p).map(|j|dot(&x.iter().map(|r|rat(r[j])).collect::<Vec<_>>(),&alpha)).collect::<R<Vec<_>>>()?;
 let check=convert(u).iter().map(|r|dot(r,&beta)).collect::<R<Vec<_>>>()?;if check!=mean{return Err("feature inverse identity failure")}
 let observation_variance=cov.iter().enumerate().map(|(i,r)|ra(r[i],rat(noise))).collect::<R<Vec<_>>>()?;
 Ok(FeatureGaussian{kernel_train:k,kernel_cross:c,kernel_test:t,system,l,diagonal:d,alpha,linear_weights:beta,posterior_mean:mean,posterior_covariance:cov,observation_variance,residual,cross_residuals:sol.into_iter().map(|r|r.1).collect()})
}
#[cfg(test)]
mod tests{
use super::*;
fn seq(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
fn mat(s:&str)->Vec<Vec<i64>>{s.split(';').map(seq).collect()}
fn flat<I:IntoIterator<Item=i64>>(v:I)->String{v.into_iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",")}
fn fr(r:Rat)->String{flat(r.iter().copied())}
fn vecfr(r:&[Rat])->String{flat(r.iter().flat_map(|x|x.iter()).copied())}
fn matfr(r:&Matrix)->String{flat(r.iter().flat_map(|a|a.iter().flat_map(|x|x.iter())).copied())}
fn mati(r:&[Vec<i64>])->String{flat(r.iter().flat_map(|a|a.iter()).copied())}
#[test]fn bayes(){
 let a=include_str!("../tests/fixtures/finite-bayes.tsv");assert_eq!(a.lines().count(),66);
 for l in a.lines(){let s:Vec<_>=l.split('\t').collect();let g=finite_bayes_exact(&seq(s[0]),&seq(s[1])).unwrap();assert_eq!([fr(g.evidence),vecfr(&g.prior),g.posterior.as_ref().map(|v|vecfr(v)).unwrap_or("-".into())],s[2..]);}
 let b=include_str!("../tests/fixtures/beta-binomial.tsv");assert_eq!(b.lines().count(),72);
 for l in b.lines(){let s:Vec<_>=l.split('\t').collect();let p=seq(s[0]);let g=beta_binomial_exact(p[0],p[1],p[2],p[3],p[4]).unwrap();assert_eq!([fr(g.posterior),fr(g.count_evidence),fr(g.mean),fr(g.variance),vecfr(&g.predictive)],s[1..]);}
}
#[test]fn gp(){
 let a=include_str!("../tests/fixtures/spd-conditioning.tsv");assert_eq!(a.lines().count(),59);
 for l in a.lines(){let s:Vec<_>=l.split('\t').collect();let g=exact_spd_conditioning_solve(&mat(s[0]),&seq(s[1])).unwrap();assert_eq!([matfr(&g.l),vecfr(&g.diagonal),vecfr(&g.solution),vecfr(&g.residual)],s[2..]);}
 let b=include_str!("../tests/fixtures/feature-gp.tsv");assert_eq!(b.lines().count(),60);
 for l in b.lines(){let s:Vec<_>=l.split('\t').collect();let g=exact_feature_gaussian(&mat(s[0]),&mat(s[1]),&seq(s[2]),s[3].parse().unwrap()).unwrap();
 assert_eq!([mati(&g.kernel_train),mati(&g.kernel_cross),mati(&g.kernel_test),mati(&g.system),matfr(&g.l),vecfr(&g.diagonal),vecfr(&g.alpha),vecfr(&g.linear_weights),vecfr(&g.posterior_mean),matfr(&g.posterior_covariance),vecfr(&g.observation_variance),vecfr(&g.residual),matfr(&g.cross_residuals)],s[4..]);}
}
#[test]fn guards(){
 assert_eq!(finite_bayes_exact(&[1,0],&[0,10000]).unwrap().posterior,None);
 assert_eq!(beta_binomial_exact(1,1,1,1,2).unwrap().predictive,vec![[1,6],[1,3],[1,2]]);
 assert_eq!(exact_feature_gaussian(&[vec![1]],&[vec![1],vec![0],vec![-1]],&[2],1).unwrap().posterior_mean,vec![[1,1],[0,1],[-1,1]]);
 for (p,l) in [(vec![],vec![]),(vec![0],vec![1]),(vec![1],vec![1,2]),(vec![1],vec![10001]),(vec![1;129],vec![1;129])]{assert!(finite_bayes_exact(&p,&l).is_err());}
 for [a,b,n,k,f] in [[0,1,1,1,1],[1,17,1,1,1],[1,1,17,1,1],[1,1,1,2,1],[1,1,1,1,17]]{assert!(beta_binomial_exact(a,b,n,k,f).is_err());}
 for h in [vec![],vec![vec![0]],vec![vec![1,1],vec![1,1]],vec![vec![1,2],vec![2,1]],vec![vec![1,2],vec![3,1]],vec![vec![4097]],vec![vec![1,2],vec![3]]]{assert!(exact_spd_conditioning_solve(&h,&vec![1;h.len()]).is_err());}
 let large=vec![vec![4001,7,11,13,17,19],vec![7,4013,23,29,31,37],vec![11,23,4021,41,43,47],vec![13,29,41,4027,53,59],vec![17,31,43,53,4049,61],vec![19,37,47,59,61,4051]];
 assert_eq!(exact_spd_conditioning_solve(&large,&[1;6]).unwrap_err(),"reduced rational exceeds safe range");
 for (x,u,y,n) in [(vec![],vec![vec![1]],vec![1],1),(vec![vec![1]],vec![vec![]],vec![1],1),(vec![vec![1]],vec![vec![1]],vec![1],0),(vec![vec![1]],vec![vec![1]],vec![1],65),(vec![vec![9]],vec![vec![1]],vec![1],1),(vec![vec![1]],vec![vec![1]],vec![65],1),(vec![vec![1]],vec![vec![1]],vec![],1),(vec![vec![1,2,3,4,5]],vec![vec![1]],vec![1],1)]{assert!(exact_feature_gaussian(&x,&u,&y,n).is_err());}
}
}
