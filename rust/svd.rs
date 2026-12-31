//! Bounded small one-sided Jacobi SVD, PCA and retained-rank least squares.
type Checked<T>=Result<T,&'static str>;
pub type Matrix=Vec<Vec<f64>>;
const LIMIT:f64=1e100;
const MIN_SCALE:f64=1e-100;
const ORTH:f64=1e-14;
const MAX_SWEEPS:usize=64;
fn finite(x:f64)->Checked<f64>{if x.is_finite(){Ok(x)}else{Err("Non-finite numerical arithmetic")}}
fn vector(x:&[f64],n:usize)->Checked<()>{
    if x.len()!=n||x.iter().any(|v|!v.is_finite()||v.abs()>LIMIT){Err("Expected bounded matching vector")}else{Ok(())}
}
fn matrix(a:&Matrix)->Checked<()>{
    if !(1..=128).contains(&a.len())||!(1..=8).contains(&a[0].len())||a[0].len()>a.len(){return Err("Expected tall/square matrix, 1–128 rows and 1–8 columns")}
    for r in a{vector(r,a[0].len())?;}Ok(())
}
fn tol(t:f64)->Checked<f64>{if (1e-12..=1e-2).contains(&t){Ok(t)}else{Err("Rank tolerance in [1e-12,1e-2]")}}
fn count(k:usize,n:usize)->Checked<()>{if k<=n{Ok(())}else{Err("Invalid component count")}}
fn sum(v:impl Iterator<Item=f64>)->Checked<f64>{
    let(mut s,mut c)=(0.0f64,0.);for v in v{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}finite(s+c)
}
fn dot(a:&[f64],b:&[f64])->Checked<f64>{sum(a.iter().zip(b).map(|(u,v)|u*v))}
fn grow(e:Vec<f64>,mut q:f64)->Checked<Vec<f64>>{
    let mut out=Vec::new();for v in e{let t=finite(q+v)?;let b=t-q;let low=(q-(t-b))+(v-b);if low!=0.{out.push(low)}q=t;}
    if q!=0.{out.push(q)}Ok(out)
}
fn expansion(values:impl Iterator<Item=f64>)->Checked<Vec<f64>>{
    let mut e=Vec::new();for v in values{e=grow(e,v)?;}Ok(e)
}
fn add_product(e:Vec<f64>,a:f64,b:f64)->Checked<Vec<f64>>{
    if a==0.||b==0.{return Ok(e)}
    let p=finite(a*b)?;if p.abs()<2f64.powi(-968){return Err("Under-resolved cancellation-sensitive product")}
    grow(grow(e,finite(a.mul_add(b,-p))?)?,p)
}
fn precise_dot(a:&[f64],b:&[f64])->Checked<Vec<f64>>{
    let mut e=Vec::new();for (&u,&v) in a.iter().zip(b){e=add_product(e,u,v)?;}Ok(e)
}
fn expanded_dot(a:&[f64],b:&[Vec<f64>])->Checked<f64>{
    let mut e=Vec::new();for (&u,v) in a.iter().zip(b){for &q in v{e=add_product(e,u,q)?;}}sum(e.into_iter())
}
fn covariance_entry(u:&[f64],v:&[f64],su:&[f64],sv:&[f64],m:usize)->Checked<f64>{
    let mut e=Vec::new();for q in precise_dot(u,v)?{e=add_product(e,m as f64,q)?;}
    for &a in su{for &b in sv{e=add_product(e,-a,b)?;}}Ok(sum(e.into_iter())?/(m*(m-1)) as f64)
}
fn anchor(col:&[f64])->f64{
    let lo=col.iter().copied().fold(f64::INFINITY,f64::min);let hi=col.iter().copied().fold(f64::NEG_INFINITY,f64::max);
    if (lo>0.&&lo>=hi/2.)||(hi<0.&&-hi>=-lo/2.){col[0]}else{0.}
}

fn norm(v:impl Iterator<Item=f64>)->f64{v.fold(0.0f64,|s,v|s.hypot(v))}
fn columns(a:&Matrix)->Matrix{(0..a[0].len()).map(|j|a.iter().map(|r|r[j]).collect()).collect()}
fn maxabs(a:&Matrix)->f64{a.iter().flatten().map(|x|x.abs()).fold(0.,f64::max)}
fn rotate(a:&mut Matrix,i:usize,j:usize,c:f64,s:f64){
    let (left,right)=a.split_at_mut(j);let x=&mut left[i];let y=&mut right[0];
    for (u,v) in x.iter_mut().zip(y){let(a,b)=(*u,*v);*u=c*a-s*b;*v=s*a+c*b;}
}
fn orth(cols:&Matrix)->Checked<f64>{
    let mut e=0.0f64;for (i,a) in cols.iter().enumerate(){for(j,b)in cols[..=i].iter().enumerate(){
        e=e.max((dot(a,b)?-if i==j{1.}else{0.}).abs());
    }}Ok(e)
}
#[derive(Debug,PartialEq)]
pub struct Svd{pub singular_values:Vec<f64>,pub rank:usize,pub rank_threshold:f64,pub condition_estimate:Option<f64>,pub left:Matrix,pub right:Matrix,pub sweeps:usize,
 pub residual_norm:f64,pub relative_residual:f64,pub orthogonality_error:f64}
fn decompose(a:&Matrix,rt:f64)->Checked<Svd>{
    let(m,n)=(a.len(),a[0].len());let scale=maxabs(a);
    if scale>0.&&scale<MIN_SCALE{return Err("Nonzero matrix scale below 1e-100")}
    let mut b=columns(&a.iter().map(|r|r.iter().map(|v|if scale==0.{0.}else{v/scale}).collect()).collect());
    let mut v:Matrix=(0..n).map(|i|(0..n).map(|j|if i==j{1.}else{0.}).collect()).collect();
    let frob=norm(b.iter().flatten().copied());let tiny=ORTH*frob;
    let mut success=None;
    for sweep in 0..MAX_SWEEPS{
        let mut changed=false;
        for i in 0..n{for j in i+1..n{
            let alpha=dot(&b[i],&b[i])?;let beta=dot(&b[j],&b[j])?;let gamma=dot(&b[i],&b[j])?;
            if alpha.sqrt()<=tiny||beta.sqrt()<=tiny||gamma.abs()<=ORTH*alpha.sqrt()*beta.sqrt(){continue}
            let tau=(beta-alpha)/(2.*gamma);let t=(if tau<0.{-1.}else{1.})/(tau.abs()+1f64.hypot(tau));
            let c=1./1f64.hypot(t);let s=c*t;
            rotate(&mut b,i,j,c,s);rotate(&mut v,i,j,c,s);changed=true;
        }}
        if !changed{success=Some(sweep);break}
    }
    let sweeps=success.ok_or("Jacobi SVD sweep limit exceeded")?;
    let mut ordered:Vec<_>=b.iter().enumerate().map(|(i,col)|(i,norm(col.iter().copied()))).collect();
    ordered.sort_by(|a,b|b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    let singular_values=ordered.iter().map(|&(_,s)|finite(s*scale)).collect::<Checked<Vec<_>>>()?;
    let rank=ordered.iter().filter(|&&(_,s)|s>rt*ordered[0].1).count();
    let mut left=Vec::new();let mut right=Vec::new();
    for &(i,s) in &ordered{
        let mut k=0;for j in 1..n{if v[i][j].abs()>v[i][k].abs(){k=j;}}
        let sign=if v[i][k]<0.{-1.}else{1.};
        right.push(v[i].iter().map(|u|sign*u).collect::<Vec<_>>());
        if left.len()<rank{left.push(b[i].iter().map(|u|sign*u/s).collect::<Vec<_>>());}
    }
    let mut errors=Vec::new();
    for i in 0..m{for j in 0..n{
        errors.push(a[i][j]-sum(left.iter().enumerate().map(|(k,u)|u[i]*singular_values[k]*right[k][j]))?);
    }}
    let residual=norm(errors.into_iter());let full=norm(a.iter().flatten().copied());let orthogonality_error=orth(&left)?.max(orth(&right)?);
    let rank_threshold=rt*singular_values[0];let condition_estimate=if rank==0{None}else{Some(singular_values[0]/singular_values[rank-1])};
    Ok(Svd{singular_values,rank,rank_threshold,condition_estimate,left:(0..m).map(|i|left.iter().map(|c|c[i]).collect()).collect(),
        right:columns(&right),sweeps,residual_norm:finite(residual)?,relative_residual:if full==0.{0.}else{residual/full},
        orthogonality_error})
}
pub fn small_svd(a:&Matrix,rank_tolerance:f64)->Checked<Svd>{matrix(a)?;decompose(a,tol(rank_tolerance)?)}
fn reconstruct(s:&Svd,m:usize,n:usize,k:usize)->Checked<Matrix>{
    (0..m).map(|i|(0..n).map(|j|sum((0..k).map(|p|s.left[i][p]*s.singular_values[p]*s.right[j][p]))).collect()).collect()
}
#[derive(Debug,PartialEq)]
pub struct TruncatedSvd{pub matrix:Matrix,pub rank:usize,pub components_used:usize,pub singular_values:Vec<f64>,
 pub residual_norm:f64,pub relative_residual:f64,pub tail_energy:f64}
pub fn truncated_svd(a:&Matrix,k:usize,rank_tolerance:f64)->Checked<TruncatedSvd>{
    matrix(a)?;let(m,n)=(a.len(),a[0].len());count(k,n)?;
    let s=decompose(a,tol(rank_tolerance)?)?;let used=k.min(s.rank);let approx=reconstruct(&s,m,n,used)?;
    let residual_norm=norm(a.iter().zip(&approx).flat_map(|(x,y)|x.iter().zip(y).map(|(u,v)|u-v)));
    let full=norm(a.iter().flatten().copied());let tail_energy=sum(s.singular_values[used..].iter().map(|x|x*x))?;
    Ok(TruncatedSvd{matrix:approx,rank:s.rank,components_used:used,singular_values:s.singular_values,
        residual_norm,relative_residual:if full==0.{0.}else{residual_norm/full},tail_energy})
}
#[derive(Debug,PartialEq)]
pub struct Pca{pub mean:Vec<f64>,pub covariance:Matrix,pub explained_variance:Vec<f64>,pub explained_variance_ratio:Vec<f64>,
 pub components:Matrix,pub rank:usize,pub components_used:usize,pub scores:Matrix,pub reconstructed:Matrix,
 pub residual_norm:f64,pub zero_variance:bool,pub orthogonality_error:f64}
pub fn principal_components(samples:&Matrix,k:usize,rank_tolerance:f64)->Checked<Pca>{
    matrix(samples)?;let(m,n)=(samples.len(),samples[0].len());count(k,n)?;
    if m<2{return Err("PCA requires at least two samples")}
    let reference=columns(samples).iter().map(|c|anchor(c)).collect::<Vec<_>>();
    let offsets:Matrix=samples.iter().map(|r|r.iter().enumerate().map(|(j,v)|v-reference[j]).collect()).collect();
    let oc=columns(&offsets);
    let totals=oc.iter().map(|c|expansion(c.iter().copied())).collect::<Checked<Matrix>>()?;
    let delta=totals.iter().map(|e|Ok(sum(e.iter().copied())?/m as f64)).collect::<Checked<Vec<_>>>()?;
    let mean=reference.iter().zip(&delta).map(|(&a,&b)|sum([a,b].iter().copied())).collect::<Checked<Vec<_>>>()?;
    let centred:Matrix=offsets.iter().map(|r|r.iter().enumerate().map(|(j,v)|v-delta[j]).collect()).collect();
    let s=decompose(&centred,tol(rank_tolerance)?)?;let used=k.min(s.rank);
    let covariance=oc.iter().enumerate().map(|(i,u)|oc.iter().enumerate().map(|(j,v)|covariance_entry(u,v,&totals[i],&totals[j],m)).collect()).collect::<Checked<Matrix>>()?;
    let explained_variance=s.singular_values.iter().map(|v|finite(v*v/(m-1) as f64)).collect::<Checked<Vec<_>>>()?;
    let total=sum(explained_variance.iter().copied())?;
    let right_cols=columns(&s.right);
    let scores=centred.iter().map(|r|right_cols[..used].iter().map(|c|sum(precise_dot(r,c)?.into_iter())).collect()).collect::<Checked<Matrix>>()?;
    let projected=scores.iter().map(|r|s.right.iter().map(|c|sum(precise_dot(r,&c[..used])?.into_iter())).collect()).collect::<Checked<Matrix>>()?;
    let reconstructed=if used==n{samples.clone()}else{projected.iter().map(|r|r.iter().enumerate().map(|(j,&v)|sum(expansion([reference[j],delta[j],v].iter().copied())?.into_iter())).collect()).collect::<Checked<Matrix>>()?};
    let residual_norm=norm(centred.iter().zip(&projected).flat_map(|(x,y)|x.iter().zip(y).map(|(u,v)|u-v)));
    let explained_variance_ratio=explained_variance.iter().map(|v|if total==0.{0.}else{v/total}).collect();
    Ok(Pca{mean,covariance,explained_variance,explained_variance_ratio,components:s.right,rank:s.rank,components_used:used,
        scores,reconstructed,residual_norm,zero_variance:maxabs(&centred)==0.,orthogonality_error:s.orthogonality_error})
}
#[derive(Debug,PartialEq)]
pub struct LeastSquaresFit{pub coefficients:Vec<f64>,pub fitted:Vec<f64>,pub residual:Vec<f64>,pub residual_norm:f64,
 pub normal_residual:Vec<f64>,pub rank:usize,pub singular_values:Vec<f64>}
pub fn least_squares_fit(a:&Matrix,b:&[f64],rank_tolerance:f64)->Checked<LeastSquaresFit>{
    matrix(a)?;let m=a.len();vector(b,m)?;let s=decompose(a,tol(rank_tolerance)?)?;
    let weights=(0..s.rank).map(|k|finite(sum(precise_dot(&s.left.iter().map(|r|r[k]).collect::<Vec<_>>(),b)?.into_iter())?/s.singular_values[k])).collect::<Checked<Vec<_>>>()?;
    let coefficients=s.right.iter().map(|r|sum(precise_dot(&weights,&r[..s.rank])?.into_iter())).collect::<Checked<Vec<_>>>()?;
    let fits=a.iter().map(|r|precise_dot(r,&coefficients)).collect::<Checked<Matrix>>()?;
    let fitted=fits.iter().map(|e|sum(e.iter().copied())).collect::<Checked<Vec<_>>>()?;
    let residual_e=fits.into_iter().zip(b).map(|(e,&y)|grow(e.into_iter().map(|v|-v).collect(),y)).collect::<Checked<Matrix>>()?;
    let residual=residual_e.iter().map(|e|sum(e.iter().copied())).collect::<Checked<Vec<_>>>()?;
    let residual_norm=norm(residual.iter().copied());
    let normal_residual=columns(a).iter().map(|c|expanded_dot(c,&residual_e)).collect::<Checked<Vec<_>>>()?;
    Ok(LeastSquaresFit{coefficients,fitted,residual,residual_norm,normal_residual,rank:s.rank,singular_values:s.singular_values})
}
#[derive(Debug,PartialEq)]
pub struct GradientStep{pub gradient:Vec<f64>,pub next:Vec<f64>,pub loss:f64,pub next_loss:f64,pub safe_max_rate:Option<f64>,pub safe_step:bool}
pub fn least_squares_step(a:&Matrix,b:&[f64],beta:&[f64],learning_rate:f64)->Checked<GradientStep>{
    matrix(a)?;let(m,n)=(a.len(),a[0].len());vector(b,m)?;vector(beta,n)?;
    let scale=maxabs(a);if scale>0.&&scale<MIN_SCALE{return Err("Nonzero matrix scale below 1e-100")}
    if !learning_rate.is_finite()||learning_rate<0.{return Err("Expected nonnegative finite learning rate")}
    let residual_e=a.iter().zip(b).map(|(r,&y)|grow(precise_dot(r,beta)?,-y)).collect::<Checked<Matrix>>()?;
    let residual=residual_e.iter().map(|e|sum(e.iter().copied())).collect::<Checked<Vec<_>>>()?;
    let gradient=columns(a).iter().map(|c|Ok(expanded_dot(c,&residual_e)?/m as f64)).collect::<Checked<Vec<_>>>()?;
    let next=beta.iter().zip(&gradient).map(|(&w,&g)|sum(add_product(vec![w],-learning_rate,g)?.into_iter())).collect::<Checked<Vec<_>>>()?;
    let next_residual=a.iter().zip(b).map(|(r,&y)|sum(grow(precise_dot(r,&next)?,-y)?.into_iter())).collect::<Checked<Vec<_>>>()?;
    let curvature=sum(a.iter().flatten().map(|v|v*v))?/m as f64;
    let safe_max_rate=if curvature==0.{None}else{Some(finite(1./curvature)?)};
    Ok(GradientStep{gradient,next,loss:dot(&residual,&residual)?/(2.*m as f64),next_loss:dot(&next_residual,&next_residual)?/(2.*m as f64),
      safe_step:safe_max_rate.map(|r|learning_rate<=r).unwrap_or(true),safe_max_rate})
}

#[cfg(test)]
mod tests{
    use super::*;
    fn near(a:f64,b:f64,scale:f64,tol:f64){assert!(a.is_finite()&&(a-b).abs()<=tol*b.abs().max(scale).max(1e-300),"{} != {} (scale {})",a,b,scale);}
    fn mag(a:&[f64])->f64{a.iter().map(|x|x.abs()).fold(1e-300,f64::max)}
    fn matched(a:&[f64],b:&[f64],scale:f64){assert_eq!(a.len(),b.len());for(&u,&v)in a.iter().zip(b){near(u,v,scale,5e-9);}}
    fn col(a:&Matrix,j:usize)->Vec<f64>{a.iter().map(|r|r[j]).collect()}
    fn orthogonality(a:&Matrix,n:usize){for i in 0..n{for j in 0..n{near(dot(&col(a,i),&col(a,j)).unwrap(),if i==j{1.}else{0.},1.,1e-10);}}}
    struct Reader<'a>{a:&'a[f64],j:usize}
    impl Reader<'_>{fn take(&mut self,n:usize)->Vec<f64>{let v=self.a[self.j..self.j+n].to_vec();self.j+=n;v}fn scalar(&mut self)->f64{self.take(1)[0]}}
    fn run(k:&str,a:&[f64],e:&[f64]){
        let(m,n)=(a[0] as usize,a[1] as usize);let start=if k=="truncate"||k=="pca"{4}else{3};
        let x:Matrix=a[start..start+m*n].chunks_exact(n).map(|r|r.to_vec()).collect();let rest=&a[start+m*n..];
        let scale=norm(x.iter().flatten().copied());let mut e=Reader{a:e,j:0};
        match k{
            "svd"=>{
                let r=small_svd(&x,a[2]).unwrap();assert_eq!(r.rank,e.scalar() as usize);let want=e.take(n);let spec=mag(&want);
                matched(&r.singular_values,&want,spec);near(r.rank_threshold,a[2]*r.singular_values[0],spec,5e-9);
                if r.rank==0{assert!(r.condition_estimate.is_none());}else{near(r.condition_estimate.unwrap(),r.singular_values[0]/r.singular_values[r.rank-1],1.,5e-9);}
                orthogonality(&r.left,r.rank);orthogonality(&r.right,n);
                assert!(r.sweeps<64);near(r.orthogonality_error,0.,1.,1e-10);
                for p in 0..r.rank{for i in 0..m{near(dot(&x[i],&col(&r.right,p)).unwrap(),r.left[i][p]*r.singular_values[p],spec,1e-10);}}
                let approx=reconstruct(&r,m,n,r.rank).unwrap();let res=norm(x.iter().zip(&approx).flat_map(|(u,v)|u.iter().zip(v).map(|(a,b)|a-b)));
                near(r.residual_norm,res,spec,1e-10);near(res,norm(want[r.rank..].iter().copied()),spec,1e-10);
            },
            "truncate"=>{
                let r=truncated_svd(&x,a[2] as usize,a[3]).unwrap();assert_eq!(r.rank,e.scalar() as usize);assert_eq!(r.components_used,e.scalar() as usize);
                matched(&r.singular_values,&e.take(n),scale);near(r.residual_norm,e.scalar(),scale,5e-9);near(r.tail_energy,e.scalar(),scale*scale,5e-9);
                near(norm(x.iter().zip(&r.matrix).flat_map(|(u,v)|u.iter().zip(v).map(|(a,b)|a-b))),r.residual_norm,scale,5e-9);
            },
            "pca"=>{
                let r=principal_components(&x,a[2] as usize,a[3]).unwrap();assert_eq!(r.rank,e.scalar() as usize);assert_eq!(r.components_used,e.scalar() as usize);
                let mean=e.take(n);let cov=e.take(n*n);let variance=e.take(n);let ratio=e.take(n);let res=e.scalar();
                matched(&r.mean,&mean,mag(&mean));matched(&r.covariance.iter().flatten().copied().collect::<Vec<_>>(),&cov,mag(&cov));
                matched(&r.explained_variance,&variance,mag(&variance));matched(&r.explained_variance_ratio,&ratio,1.);
                near(r.residual_norm,res,(m as f64*variance.iter().copied().fold(0.,f64::max)).sqrt(),5e-9);
                assert_eq!(r.zero_variance,e.scalar()!=0.);orthogonality(&r.components,n);near(r.orthogonality_error,0.,1.,1e-10);
                for j in 0..n{for i in 0..n{near(dot(&r.covariance[i],&col(&r.components,j)).unwrap(),r.explained_variance[j]*r.components[i][j],mag(&cov),1e-9);}}
                near(r.explained_variance.iter().sum(),(0..n).map(|i|r.covariance[i][i]).sum(),mag(&variance),5e-9);
            },
            "fit"=>{
                let r=least_squares_fit(&x,rest,a[2]).unwrap();assert_eq!(r.rank,e.scalar() as usize);let c=e.take(n);let f=e.take(m);let res=e.take(m);let rn=e.scalar();
                matched(&r.coefficients,&c,mag(&c));matched(&r.fitted,&f,mag(rest));matched(&r.residual,&res,mag(rest));near(r.residual_norm,rn,norm(rest.iter().copied()),5e-9);
                let s=small_svd(&x,a[2]).unwrap();for j in s.rank..n{near(dot(&r.coefficients,&col(&s.right,j)).unwrap(),0.,mag(&c),1e-10);}
                near(norm(r.normal_residual.iter().copied()),0.,scale*norm(rest.iter().copied()),1e-9);
            },
            "step"=>{
                let r=least_squares_step(&x,&rest[..m],&rest[m..],a[2]).unwrap();
                matched(&r.gradient,&e.take(n),mag(&r.gradient).max(1.));matched(&r.next,&e.take(n),mag(&r.next).max(1.));
                near(r.loss,e.scalar(),1.,5e-9);near(r.next_loss,e.scalar(),1.,5e-9);
                let safe=e.scalar();if safe==-1.{assert!(r.safe_max_rate.is_none());}else{near(r.safe_max_rate.unwrap(),safe,safe,5e-9);}
                assert_eq!(r.safe_step,e.scalar()!=0.);if r.safe_step{assert!(r.next_loss<=r.loss+1e-12);}
            },
            _=>panic!("Unknown fixture")
        }
    }
    #[test]fn fixtures(){
        for line in include_str!("../tests/linear-algebra/svd-fixtures.txt").lines(){
            let f:Vec<_>=line.split('|').collect();let nums=|s:&str|s.split(',').map(|x|x.parse::<f64>().unwrap()).collect::<Vec<_>>();
            run(f[0],&nums(f[1]),&nums(f[2]));
        }
    }
    #[test]fn descent(){
        let s=small_svd(&vec![vec![1.,0.],vec![0.,1e-10]],1e-12).unwrap();
        assert_eq!(s.rank,2);near(s.singular_values[1],1e-10,1e-10,1e-12);
        assert_eq!(small_svd(&vec![vec![1.,0.],vec![0.,1e-13]],1e-12).unwrap().rank,1);
        let r=least_squares_fit(&vec![vec![1.,2.],vec![2.,4.],vec![3.,6.]],&[1.,2.,3.],1e-12).unwrap();
        matched(&r.coefficients,&[0.2,0.4],1.);
        let a=vec![vec![1.,1.],vec![1.,2.],vec![1.,3.]];let b=[3.,5.,7.];let mut w=vec![0.,0.];let mut prev=f64::INFINITY;
        for _ in 0..1000{let r=least_squares_step(&a,&b,&w,0.15).unwrap();assert!(r.next_loss<=r.loss+1e-12&&r.loss<=prev+1e-12);prev=r.loss;w=r.next;}
        matched(&w,&[1.,2.],1.);
        let r=least_squares_step(&a,&b,&[0.,0.],1.).unwrap();assert!(r.next_loss>r.loss);
    }
    #[test]fn domain(){
        for a in [vec![],vec![vec![1.,2.]],vec![vec![1.],vec![2.,3.]],vec![vec![f64::NAN]],vec![vec![1e101]],vec![vec![1e-101]]]{assert!(small_svd(&a,1e-12).is_err());}
        assert!(small_svd(&vec![vec![1.]],1e-13).is_err());assert!(truncated_svd(&vec![vec![1.]],2,1e-12).is_err());
        assert!(principal_components(&vec![vec![1.]],1,1e-12).is_err());assert!(least_squares_fit(&vec![vec![1.]],&[],1e-12).is_err());
        assert!(least_squares_step(&vec![vec![1.]],&[1.],&[0.],-1.).is_err());
        assert!(least_squares_step(&vec![vec![1e-101]],&[0.],&[0.],0.).is_err());
        assert!(least_squares_step(&vec![vec![1e100]],&[1.],&[1e100],1.).is_err());
        let p=principal_components(&vec![vec![1e16,0.],vec![1e16+2.,2.],vec![1e16+4.,4.]],1,1e-12).unwrap();
        matched(&p.covariance.iter().flatten().copied().collect::<Vec<_>>(),&[4.,4.,4.,4.],4.);assert_eq!(p.rank,1);
        let p=principal_components(&vec![vec![2.,3.],vec![2.,3.]],1,1e-12).unwrap();assert!(p.zero_variance);assert_eq!(p.rank,0);
    }
    #[test]
    fn cancellation(){
        let a=vec![vec![1.];3];let z=1e100;
        for b in [[z,1.,-z],[z,-z,1.],[1.,z,-z],[1.,-z,z],[-z,z,1.],[-z,1.,z]]{
            let f=least_squares_fit(&a,&b,1e-12).unwrap();let g=least_squares_step(&a,&b,&[0.],0.5).unwrap();
            near(f.coefficients[0],1./3.,1./3.,1e-14);near(f.normal_residual[0],0.,1.,1e-14);
            near(g.gradient[0],-1./3.,1./3.,1e-14);near(g.next[0],1./6.,1./6.,1e-14);
            let x=b.iter().map(|&v|vec![v]).collect::<Matrix>();let p=principal_components(&x,1,1e-12).unwrap();
            near(p.mean[0],1./3.,1./3.,1e-14);near(p.scores[b.iter().position(|&v|v==1.).unwrap()][0],2./3.,2./3.,1e-14);
            assert_eq!(p.reconstructed,x);assert_eq!(p.residual_norm,0.);
        }
        let g=least_squares_step(&a,&[z,0.,-z],&[1.],0.5).unwrap();assert_eq!(g.gradient,vec![1.]);assert_eq!(g.next,vec![0.5]);
        let d=2f64.powi(-27);let h=least_squares_step(&vec![vec![1.+d],vec![1.]],&[1.-d,-1.],&[0.],0.5).unwrap();
        near(h.gradient[0],2f64.powi(-55),2f64.powi(-55),1e-14);near(h.next[0],-2f64.powi(-56),2f64.powi(-56),1e-14);
        let p=principal_components(&vec![vec![z,0.],vec![1.,1.],vec![-z,0.]],2,1e-12).unwrap();
        near(p.covariance[0][1],1./3.,1./3.,1e-14);near(p.covariance[1][0],1./3.,1./3.,1e-14);assert_eq!(p.reconstructed[1][0],1.);
        let x=vec![vec![1e16],vec![1e16+2.]];assert_eq!(principal_components(&x,1,1e-12).unwrap().reconstructed,x);
        near(small_svd(&vec![vec![z,0.],vec![0.,1e-300]],1e-12).unwrap().residual_norm,1e-300,1e-300,1e-14);
        assert!(least_squares_step(&vec![vec![1.]],&[1e-300],&[0.],1.).is_err());
    }

}

// A3 depth: use existing Jacobi decompose on A or A^T; no duplicate solver.
fn economy_matrix(a:&Matrix)->Checked<()> {
    if !(1..=128).contains(&a.len())||!(1..=128).contains(&a[0].len())||a.len().min(a[0].len())>16{return Err("Expected smaller dimension at most 16")}
    for r in a{vector(r,a[0].len())?}
    let scale=maxabs(a);let scale=if scale==0.{1.}else{scale};
    if a.iter().flatten().any(|v|*v!=0.&&(v.abs()<1e-200||(v/scale).abs()<1e-100)){return Err("Under-resolved input scale")}Ok(())
}
fn complete_columns(mut cs:Matrix,dim:usize,p:usize)->Checked<Matrix>{
    while cs.len()<p{
        let mut best=vec![];let mut bn=-1.;
        for i in 0..dim{
            let mut u:Vec<f64>=(0..dim).map(|j|if i==j{1.}else{0.}).collect();
            for _ in 0..2{for c in &cs{let d=dot(&u,c)?;for (v,w) in u.iter_mut().zip(c){*v-=d*w;}}}
            let z=norm(u.iter().copied());if z>bn{bn=z;best=u;}
        }
        if bn<1e-8{return Err("Orthogonal completion unresolved")}
        cs.push(best.iter().map(|v|v/bn).collect());
    }Ok(cs)
}
#[derive(Debug)] pub struct EconomySvd {pub left:Matrix,pub right:Matrix,pub singular_values:Vec<f64>,pub effective_singular_values:Vec<f64>,pub rank:usize,pub rank_threshold:f64,pub rank_ambiguous:bool,pub basis_ambiguous:bool,pub sweeps:usize,pub residual_norm:f64,pub relative_residual:f64,pub orthogonality_error:f64,pub transposed:bool}
fn gap_ambiguous(v:&[f64],k:usize,m:usize,n:usize)->bool{0<k&&k<v.len()&&v[k-1]-v[k]<=64.*m.max(n) as f64*f64::EPSILON*v[0]}
fn economy_core(x:&Matrix,rt:f64)->Checked<EconomySvd>{
    let(m,n)=(x.len(),x[0].len());let p=m.min(n);let wide=m<n;
    let s=if wide{decompose(&columns(x),rt)?}else{decompose(x,rt)?};
    let retained:Matrix=(0..s.rank).map(|j|s.left.iter().map(|r|r[j]).collect()).collect();
    let other=columns(&complete_columns(retained,m.max(n),p)?);
    let rank=s.rank;let threshold=s.rank_threshold;let (left,right)=if wide{(s.right,other)}else{(other,s.right)};
    let err=orth(&columns(&left))?.max(orth(&columns(&right))?);
    if !err.is_finite()||err>1e-10{return Err("Economy orthogonality unresolved")}
    let effective=s.singular_values.iter().enumerate().map(|(i,&v)|if i<rank{v}else{0.}).collect();
    let rank_ambiguous=threshold!=0.&&s.singular_values.iter().any(|&v|threshold/2.<=v&&v<=2.*threshold);
    let sv=&s.singular_values;let basis_ambiguous=rank<p||(0..p).any(|i|gap_ambiguous(sv,i,m,n));
    Ok(EconomySvd{left,right,singular_values:s.singular_values,effective_singular_values:effective,rank:s.rank,rank_threshold:s.rank_threshold,rank_ambiguous,basis_ambiguous,sweeps:s.sweeps,residual_norm:s.residual_norm,relative_residual:s.relative_residual,orthogonality_error:err,transposed:wide})
}
pub fn economy_svd(a:&Matrix,rank_tolerance:f64)->Checked<EconomySvd>{economy_matrix(a)?;economy_core(a,tol(rank_tolerance)?)}
#[derive(Debug)]pub struct TailDiagnostics {pub residual_norm:f64,pub relative_residual:f64,pub tail_energy:f64,pub tail_energy_scaled:f64,pub residual_energy_scaled:f64,pub energy_discrepancy:f64}
fn tail_diagnostics(x:&Matrix,approx:&Matrix,s:&EconomySvd,used:usize)->Checked<TailDiagnostics>{
    let sc=maxabs(x);let scale=if sc==0.{1.}else{sc};let residual=finite(norm(x.iter().zip(approx).flat_map(|(r,a)|r.iter().zip(a).map(|(v,w)|v-w))))?;
    let tail=sum(s.singular_values[used..].iter().map(|v|(v/scale).powi(2)))?;let energy=(residual/scale).powi(2);let total=norm(x.iter().flatten().map(|v|v/scale)).powi(2);
    let discrepancy=if total==0.{0.}else{(energy-tail).abs()/total};if !discrepancy.is_finite()||discrepancy>1e-10{return Err("Rank-k residual inconsistent with singular tail")}
    Ok(TailDiagnostics{residual_norm:residual,relative_residual:if total==0.{0.}else{residual/scale/total.sqrt()},tail_energy:tail*scale*scale,tail_energy_scaled:tail,residual_energy_scaled:energy,energy_discrepancy:discrepancy})
}
#[derive(Debug)]pub struct TruncatedEconomySvd {pub matrix:Matrix,pub rank:usize,pub rank_ambiguous:bool,pub selection_ambiguous:bool,pub components_used:usize,pub singular_values:Vec<f64>,pub diagnostics:TailDiagnostics}
pub fn truncated_economy_svd(a:&Matrix,k:usize,rank_tolerance:f64)->Checked<TruncatedEconomySvd>{
    economy_matrix(a)?;let(m,n)=(a.len(),a[0].len());count(k,m.min(n))?;let s=economy_core(a,tol(rank_tolerance)?)?;let used=k.min(s.rank);
    let approx=(0..m).map(|i|(0..n).map(|j|sum((0..used).map(|p|s.left[i][p]*s.singular_values[p]*s.right[j][p]))).collect()).collect::<Checked<Matrix>>()?;
    let diagnostics=tail_diagnostics(a,&approx,&s,used)?;
    Ok(TruncatedEconomySvd{matrix:approx,rank:s.rank,rank_ambiguous:s.rank_ambiguous,selection_ambiguous:gap_ambiguous(&s.singular_values,used,m,n),components_used:used,singular_values:s.singular_values,diagnostics})
}
#[derive(Debug)]pub struct EconomyPca {pub standardize:bool,pub mean:Vec<f64>,pub standard_deviation:Vec<f64>,pub constant_columns:Vec<bool>,pub covariance:Matrix,pub components:Matrix,pub rank:usize,pub rank_ambiguous:bool,pub selection_ambiguous:bool,pub components_used:usize,pub explained_variance:Vec<f64>,pub explained_variance_ratio:Vec<f64>,pub scores:Matrix,pub reconstructed:Matrix,pub original_residual_norm:f64,pub zero_variance:bool,pub orthogonality_error:f64,pub diagnostics:TailDiagnostics}
pub fn economy_pca(x:&Matrix,k:usize,standardize:bool,rank_tolerance:f64)->Checked<EconomyPca>{
    economy_matrix(x)?;let(m,n)=(x.len(),x[0].len());count(k,m.min(n))?;if m<2{return Err("PCA requires two samples")}
    let reference=columns(x).iter().map(|c|anchor(c)).collect::<Vec<_>>();
    let offsets:Matrix=x.iter().map(|r|r.iter().enumerate().map(|(j,v)|v-reference[j]).collect()).collect();let oc=columns(&offsets);
    let totals=oc.iter().map(|c|expansion(c.iter().copied())).collect::<Checked<Matrix>>()?;
    let delta=totals.iter().map(|e|Ok(sum(e.iter().copied())?/m as f64)).collect::<Checked<Vec<_>>>()?;
    let mean=reference.iter().zip(&delta).map(|(&a,&b)|sum([a,b].iter().copied())).collect::<Checked<Vec<_>>>()?;
    let centred:Matrix=offsets.iter().map(|r|r.iter().enumerate().map(|(j,v)|v-delta[j]).collect()).collect();let cc=columns(&centred);
    let constant=oc.iter().map(|c|c.iter().all(|v|*v==c[0])).collect::<Vec<_>>();
    let std=cc.iter().enumerate().map(|(j,c)|if constant[j]{Ok(0.)}else{finite(norm(c.iter().copied())/((m-1) as f64).sqrt())}).collect::<Checked<Vec<_>>>()?;
    if std.iter().zip(&constant).any(|(v,c)|!*c&&*v==0.){return Err("Unresolved standard deviation")}
    let divisor=std.iter().enumerate().map(|(j,&v)|if standardize&&!constant[j]{v}else{1.}).collect::<Vec<_>>();
    let y=centred.iter().map(|r|r.iter().enumerate().map(|(j,v)|if constant[j]{Ok(0.)}else{finite(v/divisor[j])}).collect()).collect::<Checked<Matrix>>()?;
    let s=economy_core(&y,tol(rank_tolerance)?)?;let used=k.min(s.rank);
    let covcols=if standardize{columns(&y)}else{oc};let covtotals=if standardize{covcols.iter().map(|c|expansion(c.iter().copied())).collect::<Checked<Matrix>>()?}else{totals};
    let covariance=covcols.iter().enumerate().map(|(i,u)|covcols.iter().enumerate().map(|(j,v)|if constant[i]||constant[j]{Ok(0.)}else{covariance_entry(u,v,&covtotals[i],&covtotals[j],m)}).collect()).collect::<Checked<Matrix>>()?;
    let sc=maxabs(&y);let scale=if sc==0.{1.}else{sc};let variance_scaled=s.singular_values.iter().map(|v|(v/scale).powi(2)/(m-1) as f64).collect::<Vec<_>>();let total=sum(variance_scaled.iter().copied())?;
    let explained_variance=variance_scaled.iter().map(|v|finite(v*scale*scale)).collect::<Checked<Vec<_>>>()?;
    let right_cols=columns(&s.right);
    let scores=y.iter().map(|r|right_cols[..used].iter().map(|c|sum(precise_dot(r,c)?.into_iter())).collect()).collect::<Checked<Matrix>>()?;
    let projected=scores.iter().map(|r|s.right.iter().map(|c|sum(precise_dot(r,&c[..used])?.into_iter())).collect()).collect::<Checked<Matrix>>()?;
    let reconstructed=projected.iter().map(|r|r.iter().enumerate().map(|(j,&v)|sum(expansion([reference[j],delta[j],v*divisor[j]].iter().copied())?.into_iter())).collect()).collect::<Checked<Matrix>>()?;
    let original_residual_norm=finite(norm(x.iter().zip(&reconstructed).flat_map(|(r,a)|r.iter().zip(a).map(|(v,w)|v-w))))?;
    let diagnostics=tail_diagnostics(&y,&projected,&s,used)?;
    let explained_variance_ratio=variance_scaled.iter().map(|v|if total==0.{0.}else{v/total}).collect();
    Ok(EconomyPca{standardize,mean,standard_deviation:std,constant_columns:constant,covariance,components:s.right,rank:s.rank,rank_ambiguous:s.rank_ambiguous,selection_ambiguous:gap_ambiguous(&s.singular_values,used,m,n),components_used:used,explained_variance,explained_variance_ratio,scores,reconstructed,original_residual_norm,zero_variance:total==0.,orthogonality_error:s.orthogonality_error,diagnostics})
}
#[cfg(test)]mod wide_depth_tests{
use super::*;
fn arr(s:&str)->Vec<f64>{if s.is_empty(){vec![]}else{s.split(',').map(|x|x.parse().unwrap()).collect()}}
fn mat(v:Vec<f64>,n:usize)->Matrix{v.chunks(n).map(|r|r.to_vec()).collect()}
fn flat(a:&Matrix)->Vec<f64>{a.iter().flatten().copied().collect()}
fn sc(v:&[f64])->f64{let s=v.iter().map(|x|x.abs()).fold(0.,f64::max);if s==0.{1.}else{s}}
fn close(a:&[f64],b:&[f64],s:f64){assert_eq!(a.len(),b.len());for (&u,&v) in a.iter().zip(b){assert!((u-v).abs()<=5e-11*s+f64::from_bits(1),"{} vs {}",u,v)}}
fn shape(a:&Matrix,m:usize,p:usize){assert_eq!(a.len(),m);assert!(a.iter().all(|r|r.len()==p));assert!(orth(&columns(a)).unwrap()<1e-10)}
#[test]fn fixtures(){for f in std::fs::read_dir("tests/fixtures").unwrap(){let path=f.unwrap().path();if !path.file_name().unwrap().to_string_lossy().starts_with("wide-svd-pca-depth-"){continue}for line in std::fs::read_to_string(path).unwrap().lines(){
 let x=line.split('|').collect::<Vec<_>>();let m=x[1].parse::<usize>().unwrap();let n=x[2].parse::<usize>().unwrap();let p=m.min(n);let a=mat(arr(x[3]),n);let s=sc(&flat(&a));
 if x[0]=="S"{let rt=x[4].parse().unwrap();let k=x[5].parse().unwrap();let g=economy_svd(&a,rt).unwrap();let t=truncated_economy_svd(&a,k,rt).unwrap();
 shape(&g.left,m,p);shape(&g.right,n,p);close(&g.singular_values,&arr(x[8]),s);assert_eq!(g.rank_ambiguous,x[7]=="1");if !g.rank_ambiguous{assert_eq!(g.rank,x[6].parse::<usize>().unwrap())}assert!(g.effective_singular_values[g.rank..].iter().all(|v|*v==0.));
 assert_eq!(t.components_used,k.min(g.rank));let residual=norm(a.iter().zip(&t.matrix).flat_map(|(r,u)|r.iter().zip(u).map(|(v,w)|v/s-w/s)));let target=x[9].parse::<f64>().unwrap();close(&[residual,t.diagnostics.residual_norm/s],&[target,target],1.);assert!(t.diagnostics.energy_discrepancy<1e-10);
 }else{let g=economy_pca(&a,x[5].parse().unwrap(),x[4]=="1",1e-12).unwrap();let std=arr(x[8]);let v=arr(x[10]);let cov=arr(x[11]);let s2=x[13].parse::<f64>().unwrap();assert_eq!(g.rank,x[6].parse::<usize>().unwrap());close(&g.mean,&arr(x[7]),s);close(&g.standard_deviation,&std,sc(&std));assert_eq!(g.constant_columns,arr(x[9]).iter().map(|v|*v!=0.).collect::<Vec<_>>());close(&g.explained_variance,&v,sc(&v));close(&flat(&g.covariance),&cov,sc(&cov));shape(&g.components,n,p);close(&[g.diagnostics.residual_norm/s2],&[x[12].parse().unwrap()],1.);assert!(g.diagnostics.energy_discrepancy<1e-10);}
}}}
#[test]fn guards_cap(){
 let a:Matrix=(0..16).map(|i|(0..128).map(|j|if j==i||j==i+16{(16-i) as f64}else{0.}).collect()).collect();let g=economy_svd(&a,1e-12).unwrap();let t=truncated_economy_svd(&a,3,1e-12).unwrap();assert_eq!(g.rank,16);assert!(g.transposed);shape(&g.left,16,16);shape(&g.right,128,16);close(&g.singular_values,&(0..16).map(|i|2f64.sqrt()*(16-i) as f64).collect::<Vec<_>>(),32.);assert!(t.diagnostics.energy_discrepancy<1e-10);
 let h=economy_svd(&columns(&a),1e-12).unwrap();assert!(!h.transposed);close(&h.singular_values,&g.singular_values,32.);
 let z=economy_svd(&vec![vec![0.;3];2],1e-12).unwrap();assert_eq!(z.rank,0);shape(&z.left,2,2);shape(&z.right,3,2);assert!(economy_svd(&vec![vec![1.,0.,0.],vec![0.,1e-12,0.]],1e-12).unwrap().rank_ambiguous);
 let x=economy_pca(&vec![vec![1.,2.,8.,0.],vec![2.,6.,8.,1.],vec![3.,10.,8.,2.]],1,true,1e-12).unwrap();assert_eq!(x.constant_columns,vec![false,false,true,false]);close(&(0..4).map(|i|x.covariance[i][i]).collect::<Vec<_>>(),&[1.,1.,0.,1.],1.);close(&x.standard_deviation,&[1.,4.,0.,1.],4.);
 let y=economy_pca(&vec![vec![1e-160,2e-160,4e-160],vec![2e-160,3e-160,4e-160],vec![3e-160,4e-160,4e-160]],1,true,1e-12).unwrap();close(&(0..3).map(|i|y.covariance[i][i]).collect::<Vec<_>>(),&[1.,1.,0.],1.);
 for a in [vec![],vec![vec![1.],vec![1.,2.]],vec![vec![f64::INFINITY]],vec![vec![1e101]],vec![vec![1e-201]],vec![vec![1.,1e-101]],vec![vec![0.;17];17],vec![vec![0.;129]]].iter(){assert!(economy_svd(a,1e-12).is_err())}
 assert!(economy_svd(&vec![vec![1.]],1e-13).is_err());assert!(truncated_economy_svd(&vec![vec![1.,2.]],2,1e-12).is_err());assert!(economy_pca(&vec![vec![1.,2.]],0,false,1e-12).is_err());assert!(economy_pca(&vec![vec![1e-160],vec![2e-160]],1,false,1e-12).is_err());
 let repeated=vec![vec![2.,0.,0.],vec![0.,2.,0.]];
 assert!(economy_svd(&repeated,1e-12).unwrap().basis_ambiguous);assert!(truncated_economy_svd(&repeated,1,1e-12).unwrap().selection_ambiguous);
 let image:Matrix=(0..16).map(|i|(0..64).map(|j|(1+i*j+i*i*(j%7)) as f64).collect()).collect();
 let low=truncated_economy_svd(&image,1,1e-12).unwrap();let full=truncated_economy_svd(&image,3,1e-12).unwrap();assert_eq!(full.rank,3);assert!(full.diagnostics.relative_residual<1e-10);assert!(low.diagnostics.relative_residual>full.diagnostics.relative_residual+1e-4);
}
}
