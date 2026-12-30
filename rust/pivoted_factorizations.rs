//! Scaled deterministic binary64 partial-pivot LU and column-pivoted economy QR.
pub type Matrix=Vec<Vec<f64>>;
type Res<T>=Result<T,&'static str>;
const EPS:f64=f64::EPSILON;
const MIN:f64=f64::MIN_POSITIVE;
fn checked(x:f64)->Res<f64>{if !x.is_finite()||(x!=0.&&x.abs()<MIN){Err("unresolved arithmetic")}else{Ok(x+0.)}}
fn prod(a:f64,b:f64)->Res<f64>{let v=checked(a*b)?;if a!=0.&&b!=0.&&v==0.{Err("underflow product")}else{Ok(v)}}
fn div(a:f64,b:f64)->Res<f64>{let v=checked(a/b)?;if a!=0.&&v==0.{Err("underflow division")}else{Ok(v)}}
fn input(x:f64)->bool{x.is_finite()&&x.abs()<=1e100&&(x==0.||x.abs()>=1e-200)}
fn norm(a:&[f64])->Res<f64>{checked(a.iter().fold(0f64,|n,x|n.hypot(*x)))}
fn dot(a:&[f64],b:&[f64])->Res<f64>{
    let(mut s,mut c)=(0f64,0f64);for(&x,&y)in a.iter().zip(b){let v=prod(x,y)?;let t=checked(s+v)?;c=checked(c+if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s})?;s=t}checked(s+c)
}
fn dot_mass(a:&[f64],b:&[f64])->Res<f64>{let mut s=0.;for(&x,&y)in a.iter().zip(b){s=checked(s+prod(x,y)?.abs())?;}Ok(s)}
fn near_cancel(value:f64,mass:f64,n:usize)->bool{mass>0.&&value.abs()<=8.*n.max(1) as f64*EPS*mass}
fn mat<F:Fn(usize,usize)->f64>(m:usize,n:usize,f:F)->Matrix{(0..m).map(|i|(0..n).map(|j|f(i,j)+0.).collect()).collect()}
fn col(a:&Matrix,j:usize,start:usize)->Vec<f64>{a[start..].iter().map(|r|r[j]).collect()}
fn flat(a:&Matrix)->Vec<f64>{a.iter().flatten().copied().collect()}
fn scale_array(a:&[f64])->Res<(Vec<f64>,f64)>{
    if a.iter().any(|x|!input(*x)){return Err("bad finite bounded input")}
    let mut scale=a.iter().map(|x|x.abs()).fold(0.,f64::max);if scale==0.{scale=1.}
    let mut v=vec![];for &x in a{let z=div(x,scale)?;if z!=0.&&z.abs()<1e-100{return Err("unresolved input dynamic range")}v.push(z)}Ok((v,scale))
}
struct Prep{ s:Matrix,m:usize,n:usize,scale:f64,rank_tol:f64,norm_scaled:f64,threshold:f64 }
fn prepare(a:&Matrix,tol:Option<f64>)->Res<Prep>{
    if a.is_empty()||a.len()>128||a[0].is_empty()||a[0].len()>128||a.iter().any(|r|r.len()!=a[0].len()){return Err("bad matrix shape")}
    let(m,n)=(a.len(),a[0].len());let(v,scale)=scale_array(&flat(a))?;let rank_tol=tol.unwrap_or(m.max(n) as f64*EPS);
    if !rank_tol.is_finite()||rank_tol<EPS||rank_tol>0.5{return Err("bad rank tolerance")}
    let norm_scaled=norm(&v)?;Ok(Prep{s:mat(m,n,|i,j|v[i*n+j]),m,n,scale,rank_tol,norm_scaled,threshold:prod(rank_tol,norm_scaled)?})
}
fn rank_info(diag:&[f64],threshold:f64)->(usize,bool){
    let(mut rank,mut ambiguous,mut stopped)=(0,false,false);
    for x in diag{let d=x.abs();if threshold>0.&&d>=threshold/2.&&d<=2.*threshold{ambiguous=true}if d>threshold{if stopped{ambiguous=true}else{rank+=1}}else{stopped=true}}
    (rank,ambiguous)
}
fn factor_residual(s:&Matrix,l:&Matrix,u:&Matrix,perm:&[usize],column:bool)->Res<f64>{
    let den=norm(&flat(s))?;let mut r=vec![];
    for i in 0..s.len(){for j in 0..s[0].len(){r.push(checked((if column{s[i][perm[j]]}else{s[perm[i]][j]})-dot(&l[i],&col(u,j,0))?)?);}}
    if den==0.{Ok(0.)}else{div(norm(&r)?,den)}
}
#[derive(Debug)]pub struct Lu{pub l:Matrix,pub u:Matrix,pub permutation:Vec<usize>,pub pivots:Vec<usize>,pub parity:i32,pub scale:f64,pub rank_tol:f64,pub norm_scaled:f64,pub threshold:f64,pub diagonal:Vec<f64>,pub ambiguous:bool,pub full_rank:bool,pub growth_factor:f64,pub solve_backward_tolerance:f64,pub factor_residual:f64}
pub fn pivoted_lu(a:&Matrix,tol:Option<f64>)->Res<Lu>{
    let Prep{s,m,n,scale,rank_tol,norm_scaled,threshold}=prepare(a,tol)?;if m!=n{return Err("LU requires square matrix")}
    let mut u=s.clone();let mut l=mat(n,n,|i,j|if i==j{1.}else{0.});let mut permutation=(0..n).collect::<Vec<_>>();let mut pivots=vec![];let mut parity=1;let max_initial=flat(&s).iter().map(|x|x.abs()).fold(0.,f64::max);let mut max_growth=max_initial;
    for k in 0..n{
        let mut p=k;for i in k+1..n{if u[i][k].abs()>u[p][k].abs(){p=i;}}
        pivots.push(p);if p!=k{u.swap(p,k);permutation.swap(p,k);for j in 0..k{let v=l[p][j];l[p][j]=l[k][j];l[k][j]=v;}parity=-parity;}
        if u[k][k]==0.{continue}
        for i in k+1..n{let f=div(u[i][k],u[k][k])?;l[i][k]=f;u[i][k]=0.;for j in k+1..n{u[i][j]=checked(u[i][j]-prod(f,u[k][j])?)?;max_growth=max_growth.max(u[i][j].abs());}}
    }
    let diagonal=(0..n).map(|i|u[i][i]).collect::<Vec<_>>();let(_,ambiguous)=rank_info(&diagonal,threshold);let full_rank=diagonal.iter().all(|d|d.abs()>threshold)&&!ambiguous;let residual=factor_residual(&s,&l,&u,&permutation,false)?;
    Ok(Lu{l,u,permutation,pivots,parity,scale,rank_tol,norm_scaled,threshold,diagonal,ambiguous,full_rank,growth_factor:if max_initial==0.{0.}else{div(max_growth,max_initial)?},solve_backward_tolerance:64.*n as f64*EPS,factor_residual:residual})
}
#[derive(Debug)]pub struct Qr{pub q:Matrix,pub r:Matrix,pub permutation:Vec<usize>,pub pivots:Vec<usize>,pub reflectors:Vec<Vec<f64>>,pub scale:f64,pub rank_tol:f64,pub norm_scaled:f64,pub threshold:f64,pub diagonal:Vec<f64>,pub rank:usize,pub ambiguous:bool,pub factor_residual:f64,pub orthogonality_residual:f64}
pub fn pivoted_qr(a:&Matrix,tol:Option<f64>)->Res<Qr>{
    let Prep{s,m,n,scale,rank_tol,norm_scaled,threshold}=prepare(a,tol)?;let kmax=m.min(n);let mut w=s.clone();let mut permutation=(0..n).collect::<Vec<_>>();let mut pivots=vec![];let mut reflectors=vec![];
    for k in 0..kmax{
        let mut p=k;let mut best=norm(&col(&w,k,k))?;for j in k+1..n{let v=norm(&col(&w,j,k))?;if v>best{best=v;p=j}}
        pivots.push(p);if p!=k{for row in &mut w{row.swap(p,k)}permutation.swap(p,k);}
        if best==0.{reflectors.push(vec![]);continue}
        let x=col(&w,k,k);let sign=if x[0]>=0.{1.}else{-1.};let mut v=x.iter().map(|z|div(*z,best)).collect::<Res<Vec<_>>>()?;v[0]=checked(v[0]+sign)?;let vn=norm(&v)?;let u=v.iter().map(|z|div(*z,vn)).collect::<Res<Vec<_>>>()?;
        for j in k+1..n{let t=prod(2.,dot(&u,&col(&w,j,k))?)?;for i in k..m{w[i][j]=checked(w[i][j]-prod(t,u[i-k])?)?;}}
        w[k][k]=checked(-sign*best)?;for i in k+1..m{w[i][k]=0.}reflectors.push(u);
    }
    let mut q=mat(m,kmax,|i,j|if i==j{1.}else{0.});
    for k in (0..kmax).rev(){let u=&reflectors[k];if u.is_empty(){continue}for j in 0..kmax{let t=prod(2.,dot(u,&col(&q,j,k))?)?;for i in k..m{q[i][j]=checked(q[i][j]-prod(t,u[i-k])?)?;}}}
    let r=w[..kmax].to_vec();let diagonal=(0..kmax).map(|i|r[i][i]).collect::<Vec<_>>();let(rank,ambiguous)=rank_info(&diagonal,threshold);let mut gram=vec![];
    for i in 0..kmax{for j in 0..kmax{gram.push(checked(dot(&col(&q,i,0),&col(&q,j,0))?-if i==j{1.}else{0.})?);}}
    let fr=factor_residual(&s,&q,&r,&permutation,true)?;let or=norm(&gram)?;
    Ok(Qr{q,r,permutation,pivots,reflectors,scale,rank_tol,norm_scaled,threshold,diagonal,rank,ambiguous,factor_residual:fr,orthogonality_residual:or})
}
fn rhs(b:&[f64],m:usize)->Res<(Vec<f64>,f64)>{if b.len()!=m{return Err("bad right-hand side")}scale_array(b)}
fn back(u:&Matrix,b:&[f64],n:usize)->Res<(Vec<f64>,bool)>{let mut x=vec![0.;n];let mut risk=false;for i in (0..n).rev(){let row=&u[i][i+1..n];let tail=&x[i+1..n];let v=checked(b[i]-dot(row,tail)?)?;risk=risk||near_cancel(v,checked(b[i].abs()+dot_mass(row,tail)?)?,n);x[i]=div(v,u[i][i])?;}Ok((x,risk))}
#[derive(Debug)]pub struct Diagnostics{pub coefficients:Vec<f64>,pub cancellation_risk:bool,pub projection:Vec<f64>,pub residual:Vec<f64>,pub residual_norm_scaled:f64,pub relative_residual:Option<f64>,pub normalized_residual:Option<f64>,pub backward_error:Option<f64>,pub orthogonality_residual:Option<f64>}
#[derive(Debug)]pub struct Solution<T>{pub diagnostics:Diagnostics,pub factor:T}
fn diagnostics(a:&Matrix,bs:&[f64],bscale:f64,ascale:f64,norm_scaled:f64,xs:&[f64],q:Option<&Matrix>,cancellation_risk:bool)->Res<Diagnostics>{
    let ratio=div(bscale,ascale)?;let coefficients=xs.iter().map(|z|prod(*z,ratio)).collect::<Res<Vec<_>>>()?;
    let actual=coefficients.iter().map(|z|div(*z,ratio)).collect::<Res<Vec<_>>>()?;
    let pred=a.iter().map(|r|{let s=r.iter().map(|v|div(*v,ascale)).collect::<Res<Vec<_>>>()?;dot(&s,&actual)}).collect::<Res<Vec<_>>>()?;
    let r=bs.iter().zip(&pred).map(|(v,p)|checked(v-p)).collect::<Res<Vec<_>>>()?;
    let(rn,bn,xn)=(norm(&r)?,norm(bs)?,norm(&actual)?);let den=checked(prod(norm_scaled,xn)?+bn)?;
    let relative_residual=if bn==0.{if rn==0.{Some(0.)}else{None}}else{Some(div(rn,bn)?)};
    let normalized_residual=if den==0.{if rn==0.{Some(0.)}else{None}}else{Some(div(rn,den)?)};
    let orthogonality_residual=if let Some(q)=q{if bn==0.{Some(0.)}else{let v=(0..q[0].len()).map(|j|dot(&col(q,j,0),&r)).collect::<Res<Vec<_>>>()?;Some(div(norm(&v)?,bn)? )}}else{None};
    Ok(Diagnostics{coefficients,cancellation_risk,projection:pred.iter().map(|v|prod(*v,bscale)).collect::<Res<Vec<_>>>()?,residual:r.iter().map(|v|prod(*v,bscale)).collect::<Res<Vec<_>>>()?,residual_norm_scaled:rn,relative_residual,normalized_residual,backward_error:if q.is_none(){normalized_residual}else{None},orthogonality_residual})
}
pub fn solve_pivoted_lu(a:&Matrix,b:&[f64],tol:Option<f64>)->Res<Solution<Lu>>{
    let f=pivoted_lu(a,tol)?;if !f.full_rank{return Err("LU rank unresolved")}
    let(bs,scale)=rhs(b,a.len())?;let mut v=vec![0.;a.len()];let mut risk=false;for i in 0..v.len(){let row=&f.l[i][..i];let head=&v[..i];let b0=bs[f.permutation[i]];let vi=checked(b0-dot(row,head)?)?;risk=risk||near_cancel(vi,checked(b0.abs()+dot_mass(row,head)?)?,a.len());v[i]=vi;}
    let(x,br)=back(&f.u,&v,v.len())?;let d=diagnostics(a,&bs,scale,f.scale,f.norm_scaled,&x,None,risk||br)?;if d.backward_error.map_or(true,|v|v>f.solve_backward_tolerance){return Err("LU solve unresolved backward error")}Ok(Solution{diagnostics:d,factor:f})
}
pub fn least_squares_qr(a:&Matrix,b:&[f64],tol:Option<f64>)->Res<Solution<Qr>>{
    let f=pivoted_qr(a,tol)?;let(m,n)=(a.len(),a[0].len());if m<n||f.rank!=n||f.ambiguous{return Err("QR requires unambiguous full column rank; use SVD for minimum norm")}
    let(bs,scale)=rhs(b,m)?;let y=(0..n).map(|j|dot(&col(&f.q,j,0),&bs)).collect::<Res<Vec<_>>>()?;let mass=(0..n).map(|j|dot_mass(&col(&f.q,j,0),&bs)).collect::<Res<Vec<_>>>()?;let risk=y.iter().zip(&mass).any(|(v,w)|near_cancel(*v,*w,m));if risk&&norm(&y)?<=8.*m as f64*EPS*norm(&bs)?{return Err("unresolved projected RHS cancellation")}let(v,br)=back(&f.r,&y,n)?;let mut x=vec![0.;n];for j in 0..n{x[f.permutation[j]]=v[j];}
    let d=diagnostics(a,&bs,scale,f.scale,f.norm_scaled,&x,Some(&f.q),risk||br)?;Ok(Solution{diagnostics:d,factor:f})
}
pub fn basis_projection(a:&Matrix,b:&[f64],tol:Option<f64>)->Res<Solution<Qr>>{least_squares_qr(a,b,tol)}
#[cfg(test)]mod tests{
    use super::*;
    fn arr(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn rows(v:&[f64],n:usize)->Matrix{v.chunks_exact(n).map(|r|r.to_vec()).collect()}
    fn near(a:&[f64],b:&[f64],t:f64)->bool{a.iter().zip(b).fold(0f64,|s,(x,y)|s.hypot(x-y))<=t*b.iter().fold(0f64,|s,x|s.hypot(*x)).max(1.)}
    fn verify(a:&Matrix,l:&Matrix,u:&Matrix,p:&[usize],scale:f64,qr:bool){
        let(m,n)=(a.len(),a[0].len());let s=mat(m,n,|i,j|a[i][j]/scale);let mut order=p.to_vec();order.sort();assert_eq!(order,(0..if qr{n}else{m}).collect::<Vec<_>>());
        let expected=mat(m,n,|i,j|if qr{s[i][p[j]]}else{s[p[i]][j]});let got=mat(m,n,|i,j|l[i].iter().enumerate().map(|(k,x)|x*u[k][j]).sum());assert!(near(&flat(&got),&flat(&expected),2e-12));
        if qr{let k=m.min(n);let gram=mat(k,k,|i,j|(0..m).map(|r|l[r][i]*l[r][j]).sum());assert!(near(&flat(&gram),&flat(&mat(k,k,|i,j|if i==j{1.}else{0.})),2e-12));}
    }
    #[test]fn fixtures(){let mut cases=0;
        for f in std::fs::read_dir("tests/fixtures").unwrap(){let p=f.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("pivoted-factorizations-"){continue}
            for line in std::fs::read_to_string(p).unwrap().lines(){cases+=1;let q=line.split('|').collect::<Vec<_>>();let n=q[2].parse::<usize>().unwrap();let tol=Some(q[3].parse().unwrap());let a=rows(&arr(q[4]),n);
                if q[0]=="q"{let f=pivoted_qr(&a,tol).unwrap();verify(&a,&f.q,&f.r,&f.permutation,f.scale,true);assert_eq!(f.ambiguous,q[6]=="1","{}",line);if !f.ambiguous{assert_eq!(f.rank,q[5].parse().unwrap())}}
                else if q[0]=="u"{let f=pivoted_lu(&a,tol).unwrap();verify(&a,&f.l,&f.u,&f.permutation,f.scale,false);assert_eq!(f.full_rank,q[5]=="1");assert_eq!(f.ambiguous,q[6]=="1")}
                else{let b=arr(q[5]);let(d,scale)=if q[6]=="ls"{let g=least_squares_qr(&a,&b,tol).unwrap();(g.diagnostics,g.factor.scale)}else{let g=solve_pivoted_lu(&a,&b,tol).unwrap();(g.diagnostics,g.factor.scale)};let bs=b.iter().map(|x|x.abs()).fold(0.,f64::max);let bs=if bs==0.{1.}else{bs};let ratio=bs/scale;
                    let xs=d.coefficients.iter().map(|v|v/ratio).collect::<Vec<_>>();let refx=arr(q[7]).iter().map(|v|v/ratio).collect::<Vec<_>>();assert!(near(&xs,&refx,q[8].parse().unwrap()),"{}",line);let s=mat(a.len(),n,|i,j|a[i][j]/scale);let rr=b.iter().enumerate().map(|(i,v)|v/bs-s[i].iter().zip(&xs).map(|(x,y)|x*y).sum::<f64>()).collect::<Vec<_>>();let den=norm(&flat(&s)).unwrap()*norm(&xs).unwrap()+norm(&b.iter().map(|v|v/bs).collect::<Vec<_>>()).unwrap();assert!((d.normalized_residual.unwrap()-if den==0.{0.}else{norm(&rr).unwrap()/den}).abs()<2e-12);}
            }
        }assert_eq!(cases,163);
    }
    #[test]fn guards(){
        let p=1i64<<53;
        for &sign in &[1i64,-1]{let a=vec![vec![(sign*p) as f64,0.],vec![0.,(sign*(p+1)) as f64]];let f=pivoted_qr(&a,None).unwrap();assert_eq!(f.permutation,vec![0,1]);assert_eq!(f.scale,p as f64);assert!(near(&least_squares_qr(&a,&[(p+1) as f64,-(p as f64)],None).unwrap().diagnostics.coefficients,&[sign as f64,-(sign as f64)],1e-12));}
        let ort=least_squares_qr(&vec![vec![1.],vec![0.]],&[0.,1.],None).unwrap().diagnostics;assert_eq!(ort.normalized_residual,Some(1.));assert_eq!(ort.backward_error,None);assert_eq!(ort.orthogonality_residual,Some(0.));
        for &n in &[16usize,32,64]{let a=mat(n,n,|i,j|if j==n-1||i==j{1.}else if i>j{-1.}else{0.});let b=a.iter().map(|r|r.iter().sum()).collect::<Vec<_>>();assert_eq!(pivoted_lu(&a,None).unwrap().growth_factor,2f64.powi(n as i32-1));if n==16{assert!(near(&solve_pivoted_lu(&a,&b,None).unwrap().diagnostics.coefficients,&vec![1.;n],1e-8))}else{assert_eq!(solve_pivoted_lu(&a,&b,None).unwrap_err(),"LU solve unresolved backward error")}}

        let i=vec![vec![1.,0.],vec![0.,1.]];assert_eq!(pivoted_qr(&i,None).unwrap().permutation,vec![0,1]);
        assert!(least_squares_qr(&vec![vec![1.,1.],vec![2.,2.],vec![3.,3.]],&[1.,2.,3.],None).is_err());
        assert!(least_squares_qr(&vec![vec![1.];4],&[1e100,1.,1.,-1e100],None).is_err());
        assert!(solve_pivoted_lu(&vec![vec![1.,1.],vec![0.,1.]],&[1.,1.],None).unwrap().diagnostics.cancellation_risk);
        assert_eq!(least_squares_qr(&i,&[0.,0.],None).unwrap().diagnostics.coefficients,vec![0.,0.]);
        for &(sa,sb) in &[(1e-100,1e100),(1e100,1e-100)]{let a=vec![vec![sa,0.],vec![0.,sa]];let b=[sb,-sb];let ratio=sb/sa;let x=solve_pivoted_lu(&a,&b,None).unwrap().diagnostics.coefficients;let y=least_squares_qr(&a,&b,None).unwrap().diagnostics.coefficients;assert!(near(&x.iter().map(|v|v/ratio).collect::<Vec<_>>(),&[1.,-1.],1e-12));assert!(near(&y.iter().map(|v|v/ratio).collect::<Vec<_>>(),&[1.,-1.],1e-12));}
        for a in [vec![],vec![vec![1.],vec![2.,3.]],vec![vec![f64::NAN]],vec![vec![f64::INFINITY]],vec![vec![f64::from_bits(1)]],vec![vec![1e100,1e-100]],vec![vec![1.];129]].iter(){assert!(pivoted_qr(a,None).is_err())}
        for t in [0.,-1.,f64::NAN,0.51].iter(){assert!(pivoted_qr(&i,Some(*t)).is_err())}
        let a=mat(128,128,|i,j|if i==j{1.}else if j==i+1{0.125}else if i==j+1{-0.125}else{0.});
        let q=pivoted_qr(&a,None).unwrap();verify(&a,&q.q,&q.r,&q.permutation,q.scale,true);let l=pivoted_lu(&a,None).unwrap();verify(&a,&l.l,&l.u,&l.permutation,l.scale,false);
    }
}
