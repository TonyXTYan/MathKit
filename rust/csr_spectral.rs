//! Canonical integer CSR and bounded symmetric spectral/Krylov reference.
type Res<T>=Result<T,&'static str>;
const CAP:i64=1000000;
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Csr{pub rows:usize,pub cols:usize,pub row_ptr:Vec<usize>,pub columns:Vec<usize>,pub values:Vec<i64>}
fn vector(x:&[i64],n:usize,lo:i64,hi:i64)->Res<()>{
    if x.len()!=n||x.iter().any(|v|!(lo..=hi).contains(v)){Err("Invalid integer vector")}else{Ok(())}
}
fn validate(m:&Csr)->Res<()>{
    if !(1..=256).contains(&m.rows)||!(1..=256).contains(&m.cols){return Err("Invalid dimensions");}
    let nnz=m.values.len();if nnz>4096||m.columns.len()!=nnz||m.row_ptr.len()!=m.rows+1{return Err("Invalid CSR shape");}
    vector(&m.values,nnz,-CAP,CAP)?;
    if m.columns.iter().any(|&c|c>=m.cols)||m.row_ptr.iter().any(|&p|p>nnz)||m.row_ptr[0]!=0||m.row_ptr[m.rows]!=nnz{return Err("Invalid CSR index/endpoints");}
    for i in 0..m.rows{
        if m.row_ptr[i]>m.row_ptr[i+1]{return Err("CSR pointers must be monotone");}
        let mut prev=None;
        for j in m.row_ptr[i]..m.row_ptr[i+1]{
            if prev.map_or(false,|p|m.columns[j]<=p)||m.values[j]==0{return Err("CSR requires unique sorted columns and nonzero values");}
            prev=Some(m.columns[j]);
        }
    }
    Ok(())
}
pub fn canonical_csr(m:&Csr)->Res<Csr>{validate(m)?;Ok(m.clone())}
fn transpose(m:&Csr)->Csr{
    let mut ptr=vec![0;m.cols+1];let mut cols=vec![0;m.values.len()];let mut v=vec![0;m.values.len()];
    for &c in &m.columns{ptr[c+1]+=1;}
    for i in 0..m.cols{ptr[i+1]+=ptr[i];}
    let mut next=ptr.clone();
    for i in 0..m.rows{for j in m.row_ptr[i]..m.row_ptr[i+1]{let c=m.columns[j];let p=next[c];next[c]+=1;cols[p]=i;v[p]=m.values[j];}}
    Csr{rows:m.cols,cols:m.rows,row_ptr:ptr,columns:cols,values:v}
}
pub fn csr_transpose_exact(m:&Csr)->Res<Csr>{validate(m)?;Ok(transpose(m))}
fn exact_matvec(m:&Csr,x:&[i64])->Vec<i64>{
    (0..m.rows).map(|i|(m.row_ptr[i]..m.row_ptr[i+1]).map(|j|m.values[j]*x[m.columns[j]]).sum()).collect()
}
pub fn csr_matvec_exact(m:&Csr,x:&[i64])->Res<Vec<i64>>{validate(m)?;vector(x,m.cols,-CAP,CAP)?;Ok(exact_matvec(m,x))}
fn spectral(m:&Csr)->Res<(i64,i64)>{
    validate(m)?;
    if m.rows!=m.cols||m.rows>32||m.values.iter().any(|v|v.abs()>1000){return Err("Spectral domain: square n<=32, |Aij|<=1000");}
    if *m!=transpose(m){return Err("Expected exactly symmetric CSR");}
    let(mut lower,mut upper)=(i64::MAX,i64::MIN);
    for i in 0..m.rows{let(mut diag,mut radius)=(0,0);
        for j in m.row_ptr[i]..m.row_ptr[i+1]{if m.columns[j]==i{diag=m.values[j]}else{radius+=m.values[j].abs()}}
        lower=lower.min(diag-radius);upper=upper.max(diag+radius);
    }
    Ok((lower,upper))
}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{(a,b)=(b,a%b);}a}
fn rat(a:i128,b:i128)->[i128;2]{let g=gcd(a,b);[a/g,b/g]}
fn dot_exact(a:&[i64],b:&[i64])->i128{a.iter().zip(b).map(|(&x,&y)|x as i128*y as i128).sum()}
#[derive(Debug,PartialEq,Eq)]
pub struct Rayleigh{pub rayleigh:[i128;2],pub residual_squared:[i128;2],pub norm_squared:i128,pub exact_eigenpair:bool,pub lower:i64,pub upper:i64,pub image:Vec<i64>}
pub fn csr_rayleigh_certificate(m:&Csr,x:&[i64])->Res<Rayleigh>{
    let(lower,upper)=spectral(m)?;vector(x,m.cols,-1000,1000)?;let av=exact_matvec(m,x);let xx=dot_exact(x,x);
    if xx==0{return Err("Zero vector");}
    let xv=dot_exact(x,&av);let yy=dot_exact(&av,&av);let r=yy*xx-xv*xv;
    if r<0{return Err("Internal Cauchy certificate failure");}
    Ok(Rayleigh{rayleigh:rat(xv,xx),residual_squared:rat(r,xx*xx),norm_squared:xx,exact_eigenpair:r==0,lower,upper,image:av})
}
fn sum(a:impl IntoIterator<Item=f64>)->f64{
    let(mut s,mut c)=(0_f64,0_f64);
    for v in a{let t=s+v;c+=if s.abs()>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}s+c
}
fn dot(a:&[f64],b:&[f64])->f64{sum(a.iter().zip(b).map(|(x,y)|x*y))}
fn norm(a:&[f64])->f64{a.iter().fold(0_f64,|s,v|s.hypot(*v))}
fn float_matvec(m:&Csr,x:&[f64])->Vec<f64>{
    (0..m.rows).map(|i|sum((m.row_ptr[i]..m.row_ptr[i+1]).map(|j|m.values[j] as f64*x[m.columns[j]]))).collect()
}
fn true_residual(m:&Csr,b:&[f64],x:&[f64])->f64{
    let mut out=vec![];
    for i in 0..m.rows{
        let mut partials:Vec<f64>=vec![];
        let mut add=|mut v:f64|{
            let mut j=0;
            for k in 0..partials.len(){
                let mut y=partials[k];
                if v.abs()<y.abs(){std::mem::swap(&mut v,&mut y);}
                let hi=v+y;let lo=y-(hi-v);
                if lo!=0.{partials[j]=lo;j+=1;}
                v=hi;
            }
            partials.truncate(j);partials.push(v);
        };
        add(b[i]);
        for k in m.row_ptr[i]..m.row_ptr[i+1]{
            let a=-(m.values[k] as f64);let v=x[m.columns[k]];
            if v.abs()>2_f64.powi(500){return f64::NAN;}
            let product=a*v;add(product);add(a.mul_add(v,-product));
        }
        out.push(sum(partials));
    }
    norm(&out)
}
#[derive(Debug)]
pub struct EigenTrace{pub rayleigh:f64,pub residual:f64}
#[derive(Debug)]
pub struct Power{pub status:&'static str,pub iterations:usize,pub vector:Vec<f64>,pub trace:Vec<EigenTrace>,pub lower:i64,pub upper:i64}
pub fn csr_power_sequence(m:&Csr,initial:&[i64],iterations:usize)->Res<Power>{
    let(lower,upper)=spectral(m)?;vector(initial,m.cols,-1000,1000)?;
    if iterations>128{return Err("Invalid iteration count");}
    let v0:Vec<_>=initial.iter().map(|&v|v as f64).collect();let vn=norm(&v0);
    if vn==0.{return Err("Zero initial direction");}
    let mut v:Vec<_>=v0.iter().map(|x|x/vn).collect();
    let image0=exact_matvec(m,initial);let xx=dot_exact(initial,initial);let xy=dot_exact(initial,&image0);let yy=dot_exact(&image0,&image0);
    let mut trace=vec![EigenTrace{rayleigh:xy as f64/xx as f64,residual:((yy*xx-xy*xy) as f64/(xx*xx) as f64).sqrt()}];
    let image0:Vec<_>=image0.iter().map(|&x|x as f64).collect();let w0=norm(&image0);
    if w0==0.||iterations==0{return Ok(Power{status:if w0==0.{"zero-image"}else{"iterations"},iterations:0,vector:v,trace,lower,upper});}
    v=image0.iter().map(|x|x/w0).collect();
    for k in 1..=iterations{
        let image=float_matvec(m,&v);let w=norm(&image);let rayleigh=dot(&v,&image)/dot(&v,&v);
        let r:Vec<_>=image.iter().zip(&v).map(|(u,x)|u-rayleigh*x).collect();let residual=norm(&r)/norm(&v);
        if !rayleigh.is_finite()||!residual.is_finite(){return Err("Nonfinite iteration");}
        trace.push(EigenTrace{rayleigh,residual});
        let ambiguous=w<=64.*f64::EPSILON*(lower.abs().max(upper.abs()) as f64);
        if ambiguous||k==iterations{return Ok(Power{status:if ambiguous{"unresolved-image"}else{"iterations"},iterations:k,vector:v,trace,lower,upper});}
        v=image.iter().map(|x|x/w).collect();
    }
    Err("Internal power failure")
}
#[derive(Debug)]
pub struct CgTrace{pub residual:f64,pub error_bound:f64}
#[derive(Debug)]
pub struct Cg{pub status:&'static str,pub iterations:usize,pub solution:Vec<f64>,pub trace:Vec<CgTrace>,pub lower:i64,pub upper:i64}
pub fn csr_conjugate_gradient(m:&Csr,rhs:&[i64],iterations:usize,tolerance:f64)->Res<Cg>{
    let(lower,upper)=spectral(m)?;vector(rhs,m.cols,-CAP,CAP)?;
    if iterations>128{return Err("Invalid iteration count");}
    if lower<=0{return Err("CG requires positive Gershgorin lower bound");}
    if !(1e-12..=1.).contains(&tolerance){return Err("Invalid relative tolerance");}
    let b:Vec<_>=rhs.iter().map(|&v|v as f64).collect();let mut x=vec![0.;m.cols];let mut r=b.clone();let mut p=r.clone();let mut rr=dot(&r,&r);
    let bnorm=norm(&b);let mut trace=vec![CgTrace{residual:bnorm,error_bound:bnorm/lower as f64}];
    let done=|status,solution,trace:Vec<CgTrace>|Ok(Cg{status,iterations:trace.len()-1,solution,trace,lower,upper});
    if bnorm==0.||tolerance==1.{return done("converged",x,trace);}
    for _ in 0..iterations{
        let ap=float_matvec(m,&p);let den=dot(&p,&ap);
        if !(den>0.&&rr>0.&&den.is_finite()&&rr.is_finite()){return done("breakdown",x,trace);}
        let alpha=rr/den;
        let next:Vec<_>=x.iter().zip(&p).map(|(v,d)|v+alpha*d).collect();
        let rn:Vec<_>=r.iter().zip(&ap).map(|(v,d)|v-alpha*d).collect();
        if !next.iter().chain(&rn).all(|v|v.is_finite()){return done("breakdown",x,trace);}
        let residual=true_residual(m,&b,&next);
        if !residual.is_finite(){return done("breakdown",x,trace);}
        x=next;trace.push(CgTrace{residual,error_bound:residual/lower as f64});
        if residual<=tolerance*bnorm*(1.-16.*f64::EPSILON){return done("converged",x,trace);}
        let rrn=dot(&rn,&rn);if !(rrn>0.&&rrn.is_finite()){return done("breakdown",x,trace);}
        let beta=rrn/rr;p=rn.iter().zip(&p).map(|(v,u)|v+beta*u).collect();r=rn;rr=rrn;
        if !p.iter().all(|v|v.is_finite()){return done("breakdown",x,trace);}
    }
    done("iterations",x,trace)
}
#[cfg(test)]
mod tests{
    use super::*;
    fn unpack(a:&[i64])->(Csr,&[i64]){
        let(n,m,k)=(a[0] as usize,a[1] as usize,a[2] as usize);let o=4+n;
        (Csr{rows:n,cols:m,row_ptr:a[3..o].iter().map(|&v|v as usize).collect(),columns:a[o..o+k].iter().map(|&v|v as usize).collect(),values:a[o+k..o+2*k].to_vec()},&a[o+2*k..])
    }
    fn pack(a:&Csr)->Vec<i128>{
        let mut p=vec![a.rows as i128,a.cols as i128,a.values.len() as i128];
        p.extend(a.row_ptr.iter().map(|&v|v as i128));p.extend(a.columns.iter().map(|&v|v as i128));p.extend(a.values.iter().map(|&v|v as i128));p
    }
    #[test]fn exact(){
        for line in include_str!("../tests/linear-algebra/csr-exact-fixtures.tsv").lines(){
            let f:Vec<_>=line.split('\t').collect();let args:Vec<i64>=f[1].split(',').map(|v|v.parse().unwrap()).collect();let(a,x)=unpack(&args);
            let want:Vec<i128>=f[2].split(',').map(|v|v.parse().unwrap()).collect();
            let got=match f[0]{
                "matvec"=>csr_matvec_exact(&a,x).unwrap().into_iter().map(|v|v as i128).collect(),
                "transpose"=>pack(&csr_transpose_exact(&a).unwrap()),
                _=>{let r=csr_rayleigh_certificate(&a,x).unwrap();let mut b=vec![];b.extend(r.rayleigh);b.extend(r.residual_squared);b.extend([r.norm_squared,r.exact_eigenpair as i128,r.lower as i128,r.upper as i128]);b.extend(r.image.into_iter().map(|v|v as i128));b}
            };
            assert_eq!(got,want,"{}",line.chars().take(200).collect::<String>());
        }
    }
    #[test]fn numeric(){
        for line in include_str!("../tests/linear-algebra/csr-numeric-fixtures.tsv").lines(){
            let f:Vec<_>=line.split('\t').collect();let args:Vec<f64>=f[1].split(',').map(|v|v.parse().unwrap()).collect();
            let ints:Vec<i64>=args.iter().map(|&v|v as i64).collect();let(a,rest)=unpack(&ints);let offset=ints.len()-rest.len();
            let meta:Vec<_>=f[2].split(',').collect();let (status,it,lo,hi)=(meta[0],meta[1].parse::<usize>().unwrap(),meta[2].parse::<i64>().unwrap(),meta[3].parse::<i64>().unwrap());
            let parse=|s:&str|s.split(',').map(|v|v.parse::<f64>().unwrap()).collect::<Vec<_>>();
            let(want,tol)=(parse(f[3]),parse(f[4]));
            let got=if f[0]=="power"{
                let r=csr_power_sequence(&a,&rest[1..],rest[0] as usize).unwrap();assert_eq!((r.status,r.iterations,r.lower,r.upper),(status,it,lo,hi));let mut v=r.vector;for row in r.trace{v.extend([row.rayleigh,row.residual]);}v
            }else{
                let r=csr_conjugate_gradient(&a,&rest[2..],rest[0] as usize,args[offset+1]).unwrap();assert_eq!((r.status,r.iterations,r.lower,r.upper),(status,it,lo,hi));let mut v=r.solution;for row in r.trace{v.extend([row.residual,row.error_bound]);}v
            };
            assert_eq!(got.len(),want.len());
            for i in 0..got.len(){assert!((got[i]-want[i]).abs()<=tol[i],"{} {} {} {}",line.chars().take(200).collect::<String>(),i,got[i],want[i]);}
        }
    }
    #[test]fn invalid(){
        let a=Csr{rows:2,cols:2,row_ptr:vec![0,2,4],columns:vec![0,1,0,1],values:vec![2,1,1,2]};
        let mut b=canonical_csr(&a).unwrap();b.values[0]=0;assert_eq!(a.values[0],2);assert!(canonical_csr(&b).is_err());
        b=a.clone();b.row_ptr=vec![0,3,2];assert!(canonical_csr(&b).is_err());
        b=a.clone();b.columns=vec![0,0,0,1];assert!(canonical_csr(&b).is_err());
        b=a.clone();b.columns=vec![1,0,0,1];assert!(canonical_csr(&b).is_err());
        b=a.clone();b.columns=vec![0,2,0,1];assert!(canonical_csr(&b).is_err());
        assert!(csr_rayleigh_certificate(&a,&[0,0]).is_err());
        b=a.clone();b.values=vec![2,1,2,2];assert!(csr_rayleigh_certificate(&b,&[1,1]).is_err());
        b=a.clone();b.values=vec![1001,1,1,2];assert!(csr_rayleigh_certificate(&b,&[1,1]).is_err());
        assert!(csr_power_sequence(&a,&[1,1],129).is_err());
        assert!(csr_power_sequence(&a,&[0,0],1).is_err());
        b=a.clone();b.values=vec![1,1,1,2];assert!(csr_conjugate_gradient(&b,&[1,2],3,1e-8).is_err());
        assert!(csr_conjugate_gradient(&a,&[1,2],3,0.).is_err());
        assert!(csr_conjugate_gradient(&a,&[1,2],3,f64::NAN).is_err());
        let z=Csr{rows:2,cols:3,row_ptr:vec![0,0,0],columns:vec![],values:vec![]};assert_eq!(csr_matvec_exact(&z,&[1,2,3]).unwrap(),vec![0,0]);
    }
    #[test]fn exact_nullspace_and_stored_residual(){
        let a=Csr{rows:3,cols:3,row_ptr:vec![0,3,6,9],columns:vec![0,1,2,0,1,2,0,1,2],values:vec![1,2,-3,2,4,-6,-3,-6,9]};
        for x in [[1,1,1],[-1,-1,-1],[2,2,2]]{
            let p=csr_power_sequence(&a,&x,128).unwrap();assert_eq!((p.status,p.iterations),("zero-image",0));assert_eq!((p.trace[0].rayleigh,p.trace[0].residual),(0.,0.));
        }
        let a=Csr{rows:2,cols:2,row_ptr:vec![0,2,4],columns:vec![0,1,0,1],values:vec![954,-953,-953,954]};
        assert_eq!(csr_conjugate_gradient(&a,&[1,2],0,1.-2_f64.powi(-53)).unwrap().status,"iterations");
        for b in [[709868,782892],[-709868,-782892],[782892,709868]]{
            let p=csr_conjugate_gradient(&a,&b,2,1e-12).unwrap();let r=p.trace.last().unwrap().residual;
            assert_eq!(p.status,"iterations");assert!((r-1.0701193052383245e-6).abs()<3e-21);
            assert!(r>(b[0] as f64).hypot(b[1] as f64)*1e-12);
            let p=csr_conjugate_gradient(&a,&b,128,1e-12).unwrap();assert_eq!(p.status,"converged");
        }
        let a=Csr{rows:1,cols:1,row_ptr:vec![0,1],columns:vec![0],values:vec![3]};
        for b in [1,-1]{
            let p=csr_conjugate_gradient(&a,&[b],4,1e-12).unwrap();
            assert_eq!(p.trace.last().unwrap().residual,2_f64.powi(-54));
            assert_eq!(p.trace.last().unwrap().error_bound,2_f64.powi(-54)/3.);
        }
    }

}
